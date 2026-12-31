export AffinePushfwd, AffineTransform
using LinearAlgebra
import Base

const AFFINEPARS = [
    (:μ, :σ)
    (:μ, :λ)
    (:σ,)
    (:λ,)
    (:μ,)
]

@inline _normalize_affine_par(nt::NamedTuple) = nt
@inline _normalize_affine_par(nt::Union{NamedTuple{(:σ,)},NamedTuple{(:μ, :σ)}}) =
    nt.σ isa Cholesky ? merge(nt, (σ = getL(nt.σ),)) : nt
@inline _normalize_affine_par(nt::Union{NamedTuple{(:λ,)},NamedTuple{(:μ, :λ)}}) =
    nt.λ isa Cholesky ? merge(nt, (λ = getU(nt.λ),)) : nt

"""
    AffineTransform(par::NamedTuple)

Invertible (or full-rank rectangular) affine map parameterized by a `NamedTuple`
with keys from `(:μ, :σ)`, `(:μ, :λ)`, `(:σ,)`, `(:λ,)`, or `(:μ,)`:

- `(μ, σ)`: forward map `z ↦ σ * z + μ`
- `(μ, λ)`: precision-parameterized forward map `z ↦ λ \\ z + μ`

Inverting an `AffineTransform` swaps `σ` and `λ` (`inverse(f)`) without forming
explicit matrix inverses.
"""
struct AffineTransform{N,T}
    par::NamedTuple{N,T}

    function AffineTransform(par::NamedTuple)
        nt = _normalize_affine_par(par)
        _check_shift_size(nt)
        new{keys(nt),typeof(values(nt))}(nt)
    end
    AffineTransform{N,T}(par::NamedTuple) where {N,T} = AffineTransform(par)
end

function Pretty.tile(f::AffineTransform)
    result = Pretty.literal("AffineTransform")
    result *= Pretty.literal(sprint(show, paramsof(f); context = :compact => true))
    result
end

Base.show(io::IO, f::AffineTransform) = Pretty.pprint(io, f)

Base.:(==)(a::AffineTransform, b::AffineTransform) = getfield(a, :par) == getfield(b, :par)
function Base.isequal(a::AffineTransform, b::AffineTransform)
    isequal(getfield(a, :par), getfield(b, :par))
end

MeasureBase.paramsof(f::AffineTransform) = getfield(f, :par)

@inline Base.getproperty(d::AffineTransform, s::Symbol) = getfield(getfield(d, :par), s)

Base.propertynames(d::AffineTransform{N}) where {N} = N

function MeasureBase.Adapt.adapt_structure(to, f::AffineTransform)
    AffineTransform(MeasureBase.Adapt.adapt(to, paramsof(f)))
end

# An affine map is a linear map, given by `σ` or by its inverse `λ`, and then a shift by `μ`.
# Each of the two can be missing.
const _WithScale{T} = Union{AffineTransform{(:σ,),T},AffineTransform{(:μ, :σ),T}}
const _WithInverseScale{T} = Union{AffineTransform{(:λ,),T},AffineTransform{(:μ, :λ),T}}
const _WithShift{T} = Union{AffineTransform{(:μ,),T},AffineTransform{(:μ, :σ),T},AffineTransform{(:μ, :λ),T}}

const _MatrixOrFactorization = Union{AbstractMatrix,Factorization}
const _StaticallySquareMat = Union{LinearAlgebra.AbstractTriangular,Diagonal,Symmetric,Hermitian}

@inline (f::AffineTransform)(z) = _shift(f, _scale(f, z))
@inline _affine_pullback(f::AffineTransform, y) = _unscale(f, _unshift(f, y))

# With a scalar scale, both steps fit in one broadcast
const _ScalarScale{N} = AffineTransform{N,<:Tuple{Any,Number}}
@inline (f::_ScalarScale{(:μ, :σ)})(z) = (_check_shift(z, f.μ); f.σ .* z .+ f.μ)
@inline (f::_ScalarScale{(:μ, :λ)})(z) = (_check_shift(z, f.μ); f.λ .\ z .+ f.μ)
@inline _affine_pullback(f::_ScalarScale{(:μ, :σ)}, y) = (_check_shift(y, f.μ); f.σ .\ (y .- f.μ))
@inline _affine_pullback(f::_ScalarScale{(:μ, :λ)}, y) = (_check_shift(y, f.μ); f.λ .* (y .- f.μ))

@inline _scale(::AffineTransform{(:μ,)}, z) = z
@inline _scale(f::_WithScale, z) = _mul(f.σ, z)
@inline _scale(f::_WithInverseScale, z) = _div(f.λ, z)

@inline _unscale(::AffineTransform{(:μ,)}, y) = y
@inline _unscale(f::_WithScale, y) = _div(f.σ, y)
@inline _unscale(f::_WithInverseScale, y) = _mul(f.λ, y)

@inline _shift(::AffineTransform, y) = y
@inline _shift(f::_WithShift, y) = _plus(y, f.μ)

@inline _unshift(::AffineTransform, y) = y
@inline _unshift(f::_WithShift, y) = _minus(y, f.μ)

# In all of these, the last dimensions of an array can be batch dimensions
@inline _mul(a::Number, z) = a .* z
@inline function _mul(A::_MatrixOrFactorization, Z::AbstractArray)
    _check_leading_dims(Z, (size(A, 2),))
    return _mv_from_columns(_lmul_mat_or_fac(A, _mv_as_columns(Z)), Z)
end

@inline _div(a::Number, y) = a .\ y
@inline function _div(A::_MatrixOrFactorization, Y::AbstractArray)
    _check_leading_dims(Y, (size(A, 1),))
    return _mv_from_columns(solve(A, _mv_as_columns(Y)), Y)
end

@inline _plus(y, μ) = (_check_shift(y, μ); y .+ μ)
@inline _minus(y, μ) = (_check_shift(y, μ); y .- μ)
# Lazy, because it's often only an intermediate result
@inline function _minus(y::AbstractArray{<:Any,N}, μ::AbstractArray{<:Any,N}) where {N}
    _check_leading_dims(y, size(μ))
    T = typeof(zero(eltype(y)) - zero(eltype(μ)))
    data = (y, μ)
    return MappedArrays.ReadonlyMultiMappedArray{T,N,typeof(data),typeof(-)}(-, data)
end

@inline _lmul_mat_or_fac(A::Factorization, x) = Matrix(A) * x
@inline _lmul_mat_or_fac(A, x) = A * x

@inline _check_shift(y, ::Number) = nothing
@inline _check_shift(Y, μ::AbstractArray) = _check_leading_dims(Y, size(μ))

@inline _check_leading_dims(_, ::Dims) = MeasureBase._throw_size_mismatch()
@inline function _check_leading_dims(A::AbstractArray, sz::Dims{K}) where {K}
    if ndims(A) < K || ntuple(i -> size(A, i), Val(K)) != sz
        MeasureBase._throw_size_mismatch()
    end
    return nothing
end

@inline InverseFunctions.inverse(f::AffineTransform{(:σ,)}) = AffineTransform((λ = f.σ,))
@inline InverseFunctions.inverse(f::AffineTransform{(:λ,)}) = AffineTransform((σ = f.λ,))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ,)}) = AffineTransform((μ = -f.μ,))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ, :σ)}) = AffineTransform((μ = _unscale(f, -f.μ), λ = f.σ))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ, :λ)}) = AffineTransform((μ = _unscale(f, -f.μ), σ = f.λ))

# `size(f) == (m, n)` means `f : ℝⁿ → ℝᵐ`, and scalar maps have size `()`
Base.size(f::AffineTransform{(:μ,)}) = _square_size(f.μ)
Base.size(f::AffineTransform{(:σ,)}) = size(f.σ)
Base.size(f::AffineTransform{(:λ,)}) = reverse(size(f.λ))
Base.size(f::AffineTransform{(:μ, :σ)}) = f.σ isa Number ? _square_size(f.μ) : size(f.σ)
Base.size(f::AffineTransform{(:μ, :λ)}) = f.λ isa Number ? _square_size(f.μ) : reverse(size(f.λ))
Base.size(f::AffineTransform, n::Int) = size(f)[n]

_square_size(::Number) = ()
_square_size(μ::AbstractArray) = (length(μ), length(μ))

@inline _check_shift_size(::NamedTuple) = nothing
@inline _check_shift_size(nt::NamedTuple{(:μ, :σ)}) = _check_shift_size(nt.μ, nt.σ, 1)
@inline _check_shift_size(nt::NamedTuple{(:μ, :λ)}) = _check_shift_size(nt.μ, nt.λ, 2)
@inline _check_shift_size(μ, A, dim) = nothing
@inline function _check_shift_size(μ::AbstractArray, A::_MatrixOrFactorization, dim)
    size(μ) == (size(A, dim),) ||
        throw(DimensionMismatch("a shift of size $(size(μ)) doesn't match an output of size $((size(A, dim),))"))
    return nothing
end

@inline _is_obviously_noninjective(f::AffineTransform) = _compare_dims(<, f)
@inline _needs_subspace_check(f::AffineTransform) = _compare_dims(!=, f)

# Compares the numbers of rows and columns, at compile time if the type shows that they're equal
@inline _compare_dims(op, ::AffineTransform{(:μ,)}) = false
@inline _compare_dims(op, f::_WithScale) = _compare_dims(op, f.σ, size(f))
@inline _compare_dims(op, f::_WithInverseScale) = _compare_dims(op, f.λ, size(f))
@inline _compare_dims(op, ::Union{Number,_StaticallySquareMat}, _) = false
@inline _compare_dims(op, _, (m, n)) = op(m, n)

LinearAlgebra.rank(f::AffineTransform{(:μ,)}) = length(f.μ)
LinearAlgebra.rank(f::_WithScale) = _linear_rank(f.σ, f)
LinearAlgebra.rank(f::_WithInverseScale) = _linear_rank(f.λ, f)
_linear_rank(a::Number, f) = iszero(a) ? 0 : size(f) === () ? 1 : size(f, 1)
_linear_rank(A::AbstractMatrix, f) = rank(A)
_linear_rank(A::Factorization, f) = rank(Matrix(A))

rowsize(::Number) = ()
rowsize(x::_MatrixOrFactorization) = (size(x, 1),)
colsize(::Number) = ()
colsize(x::_MatrixOrFactorization) = (size(x, 2),)

# The size of the parent's variates
supportdim(nt::NamedTuple{(:μ,)}) = size(nt.μ)
supportdim(nt::NamedTuple{(:σ,)}) = colsize(nt.σ)
supportdim(nt::NamedTuple{(:λ,)}) = rowsize(nt.λ)
supportdim(nt::NamedTuple{(:μ, :σ)}) = nt.σ isa Number ? size(nt.μ) : colsize(nt.σ)
supportdim(nt::NamedTuple{(:μ, :λ)}) = nt.λ isa Number ? size(nt.μ) : rowsize(nt.λ)

@inline function logjac(x::AbstractMatrix)
    (m, n) = size(x)
    m == n && return first(logabsdet(x))

    # Equivalent to sum(log, svdvals(x)), but much faster
    m > n && return first(logabsdet(x' * x)) / 2
    return first(logabsdet(x * x')) / 2
end

logjac(x::Factorization) = first(logabsdet(x))
logjac(x::Number) = log(abs(x))

logjac(::AffineTransform{(:μ,)}) = static(0.0)
logjac(f::_WithScale) = logjac(f.σ)
logjac(f::_WithInverseScale) = -logjac(f.λ)

function MeasureBase.batched_apply(
    f::AffineTransform,
    X::AbstractArray{<:AbstractVector{<:Number}},
)
    X_flat = MeasureBase._flat_storage(X)
    X_flat isa AbstractArray{<:Number} && return f(X_flat)
    return MeasureBase._stack_variates(map(f, X))
end

###############################################################################

export SubspaceLebesgue

"""
    SubspaceLebesgue(nt::NamedTuple)

`k`-dimensional Hausdorff / intrinsic volume root measure on an affine subspace
`{μ + σ * z : z ∈ ℝ^k} ⊂ ℝ^m` (`m > k`), returned as `rootmeasure(d)` for
tall full-column-rank [`AffinePushfwd`](@ref), [`MvNormal`](@ref), and
[`MvStudentT`](@ref) embeddings. Two measures sharing the same affine subspace
(even with different basis parameterizations) compare equal under `SubspaceLebesgue`
and admit finite relative Radon–Nikodym densities via `logdensity_rel`.
"""
struct SubspaceLebesgue{N,T} <: AbstractMeasure
    par::NamedTuple{N,T}

    function SubspaceLebesgue(nt::NamedTuple)
        nt_norm = _normalize_affine_par(nt)
        new{keys(nt_norm),typeof(values(nt_norm))}(nt_norm)
    end
end

Base.@deprecate_binding OrthoLebesgue SubspaceLebesgue false

function Pretty.tile(d::SubspaceLebesgue)
    result = Pretty.literal("SubspaceLebesgue")
    result *= Pretty.literal(sprint(show, paramsof(d); context = :compact => true))
    result
end

function MeasureBase.Adapt.adapt_structure(to, d::SubspaceLebesgue)
    SubspaceLebesgue(MeasureBase.Adapt.adapt(to, paramsof(d)))
end

Base.:(==)(a::SubspaceLebesgue, b::SubspaceLebesgue) = getfield(a, :par) == getfield(b, :par)
function Base.isequal(a::SubspaceLebesgue, b::SubspaceLebesgue)
    isequal(getfield(a, :par), getfield(b, :par))
end

MeasureBase.paramsof(d::SubspaceLebesgue) = getfield(d, :par)

Base.getproperty(d::SubspaceLebesgue, s::Symbol) = getproperty(paramsof(d), s)
Base.propertynames(d::SubspaceLebesgue) = propertynames(paramsof(d))

MeasureBase.mspace_ndims(::Type{<:SubspaceLebesgue}) = 1
MeasureBase.mspace_flatsize(d::SubspaceLebesgue) = size(testvalue(d))
MeasureBase.mspace_elsize(d::SubspaceLebesgue) = MeasureBase.mspace_flatsize(d)
MeasureBase.getdof(d::SubspaceLebesgue) = rank(AffineTransform(paramsof(d)))
MeasureBase.fast_dof(d::SubspaceLebesgue{(:μ,)}) = length(d.μ)
MeasureBase.massof(::SubspaceLebesgue) = static(Inf)
MeasureBase.basemeasure_depth(::SubspaceLebesgue) = static(0)

MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:μ, :σ)}) where {T} = MeasureBase.convert_realtype(T, d.μ)
MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:μ, :λ)}) where {T} = MeasureBase.convert_realtype(T, d.μ)
MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:μ,)}) where {T} = MeasureBase.convert_realtype(T, d.μ)

MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:σ,)}) where {T} = zeros(T, size(d.σ, 1))
MeasureBase.testvalue(::Type{T}, d::SubspaceLebesgue{(:λ,)}) where {T} = zeros(T, size(d.λ, 2))

_affine_par_eltype(f::AffineTransform) = promote_type(map(eltype, values(paramsof(f)))...)

_affine_shift_norm(::AffineTransform) = 0.0
_affine_shift_norm(f::_WithShift) = norm(f.μ)

function _in_affine_image(f::AffineTransform, z, x::AbstractArray)
    all(isfinite, x) || return false
    y = f(z)
    T = float(promote_type(eltype(x), eltype(y), _affine_par_eltype(f)))
    R = float(MeasureBase._logd_realtype(T))
    scale = max(one(R), R(norm(x)), R(_affine_shift_norm(f)))
    rtol = sqrt(eps(R))
    return isapprox(y, x; rtol = rtol, atol = rtol * scale)
end

@inline _batched_in_affine_image(f::AffineTransform, z::AbstractVector, x::AbstractVector) =
    _in_affine_image(f, z, x)
function _batched_in_affine_image(f::AffineTransform, Z::AbstractArray, Y::AbstractArray)
    Z2 = _mv_as_columns(Z)
    Y2 = _mv_as_columns(Y)
    Y_hat = f(Z2)
    T = float(promote_type(eltype(Y2), eltype(Y_hat), _affine_par_eltype(f)))
    R = float(MeasureBase._logd_realtype(T))
    rtol = sqrt(eps(R))
    shift_norm = R(_affine_shift_norm(f))
    y_norms = sqrt.(sum(abs2, Y2; dims = 1))
    yhat_norms = sqrt.(sum(abs2, Y_hat; dims = 1))
    err_norms = sqrt.(sum(abs2, Y_hat .- Y2; dims = 1))
    atol = rtol .* max.(one(R), y_norms, shift_norm)
    tol = max.(atol, rtol .* max.(yhat_norms, y_norms))
    ins2 = all(isfinite, Y2; dims = 1) .& (err_norms .<= tol)
    return reshape(ins2, Base.tail(size(Y)))
end

# The size of the image, or `nothing` if it's up to the parent
@inline function _affine_outsize(f::AffineTransform)
    size(f) === () && return nothing
    f isa _WithShift && f.μ isa AbstractArray && return size(f.μ)
    return (size(f, 1),)
end

@inline _has_size(x, sz::Dims) = x isa AbstractArray && size(x) == sz
@inline _has_size(x, ::Tuple{}) = x isa Number
@inline _has_size(x, sz) = x isa Union{Number,AbstractArray}

function MeasureBase.insupportof(d::SubspaceLebesgue, x)
    f = AffineTransform(paramsof(d))
    _has_size(x, _affine_outsize(f)) || return false
    z = _affine_pullback(f, x)
    return _in_affine_image(f, z, x)
end

MeasureBase.basemeasure(d::SubspaceLebesgue) = d

MeasureBase.logdensity_def(::SubspaceLebesgue, x) = static(0.0)

function MeasureBase.batched_logdensity_def(d::SubspaceLebesgue, X::AbstractArray)
    (m,) = MeasureBase.mspace_flatsize(d)
    ndims(X) >= 1 && size(X, 1) == m || MeasureBase._throw_size_mismatch()
    T = MeasureBase._logd_numtype(X)
    ndims(X) == 1 && return zero(T)
    return fill(zero(T), Base.tail(size(X)))
end

function MeasureBase.batched_logdensityof_impl(d::SubspaceLebesgue, X::AbstractArray)
    (m,) = MeasureBase.mspace_flatsize(d)
    ndims(X) >= 1 && size(X, 1) == m || MeasureBase._throw_size_mismatch()
    f = AffineTransform(paramsof(d))
    Z = _affine_pullback(f, X)
    ins = _batched_in_affine_image(f, Z, X)
    T = MeasureBase._logd_numtype(X)
    return ifelse.(ins, zero(T), T(-Inf))
end

function _same_affine_subspace(a::SubspaceLebesgue, b::SubspaceLebesgue)
    a == b && return true
    size(testvalue(a)) == size(testvalue(b)) || return false
    getdof(a) == getdof(b) || return false
    fa = AffineTransform(paramsof(a))
    fb = AffineTransform(paramsof(b))
    (na,) = supportdim(paramsof(a))
    T = float(promote_type(_affine_par_eltype(fa), _affine_par_eltype(fb)))
    z0 = zeros(T, na)
    insupportof(b, fa(z0)) || return false
    ej = zeros(T, na)
    for j in 1:na
        ej[j] = one(T)
        insupportof(b, fa(ej)) || return false
        ej[j] = zero(T)
    end
    return true
end

function MeasureBase.logdensity_rel_def(a::SubspaceLebesgue, b::SubspaceLebesgue, x)
    _same_affine_subspace(a, b) && return static(0.0)
    throw(
        ArgumentError(
            "SubspaceLebesgue measures live on distinct affine subspaces and are mutually singular",
        ),
    )
end

function MeasureBase.logdensity_rel_def(
    a::SubspaceLebesgue,
    b::MeasureBase.PowerMeasure{L},
    x,
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    if size(testvalue(a)) == size(b) && getdof(a) == length(b)
        return static(0.0)
    end
    throw(
        ArgumentError(
            "SubspaceLebesgue subspace of dimension $(getdof(a)) is mutually singular with $(length(b))-dimensional Lebesgue measure",
        ),
    )
end

function MeasureBase.logdensity_rel_def(
    a::MeasureBase.PowerMeasure{L},
    b::SubspaceLebesgue,
    x,
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    if size(a) == size(testvalue(b)) && length(a) == getdof(b)
        return static(0.0)
    end
    throw(
        ArgumentError(
            "$(length(a))-dimensional Lebesgue measure is mutually singular with SubspaceLebesgue subspace of dimension $(getdof(b))",
        ),
    )
end

"""
    AffinePushfwd(f::AffineTransform, parent::AbstractMeasure)
    AffinePushfwd(par::NamedTuple, parent::AbstractMeasure)

Pushforward of `parent` under an [`AffineTransform`](@ref) `f`.

Supports scalar and multivariate location-scale `(μ, σ)` and location-precision
`(μ, λ)` transforms, `Cholesky` and `LU` factorizations, batched evaluation and
`transport_to`, and full-column-rank tall embeddings onto lower-dimensional
affine subspaces (`SubspaceLebesgue`).
"""
struct AffinePushfwd{N,M,T} <: MeasureBase.AbstractPushforward
    f::AffineTransform{N,T}
    parent::M
end

function MeasureBase.Adapt.adapt_structure(to, d::AffinePushfwd)
    AffinePushfwd(
        MeasureBase.Adapt.adapt(to, getfield(d, :f)),
        MeasureBase.Adapt.adapt(to, parent(d)),
    )
end

MeasureBase.gettransform(d::AffinePushfwd) = getfield(d, :f)

const _ScalarPars = Union{Tuple{Number},Tuple{Number,Number}}
const _ScalarAffine{N,M,T<:_ScalarPars} = AffinePushfwd{N,M,T}

@inline function MeasureBase.getdof(d::AffinePushfwd)
    _is_obviously_noninjective(getfield(d, :f)) && return MeasureBase.NoDOF{typeof(d)}()
    return MeasureBase.getdof(parent(d))
end

@inline function MeasureBase.fast_dof(d::AffinePushfwd)
    _is_obviously_noninjective(getfield(d, :f)) && return MeasureBase.NoDOF{typeof(d)}()
    return MeasureBase.fast_dof(parent(d))
end

function Base.:(==)(a::AffinePushfwd, b::AffinePushfwd)
    getfield(a, :f) == getfield(b, :f) && getfield(a, :parent) == getfield(b, :parent)
end
function Base.isequal(a::AffinePushfwd, b::AffinePushfwd)
    isequal(getfield(a, :f), getfield(b, :f)) &&
        isequal(getfield(a, :parent), getfield(b, :parent))
end

function Pretty.tile(d::AffinePushfwd)
    pars = Pretty.literal(sprint(show, paramsof(d.f); context = :compact => true))

    Pretty.list_layout([pars, Pretty.tile(d.parent)]; prefix = :AffinePushfwd)
end

@inline function MeasureBase.preferred_stdmeasure(::Type{<:AffinePushfwd{N,M}}) where {N,M}
    MeasureBase.preferred_stdmeasure(M)
end
@inline function MeasureBase.transport_to_std(
    ::Type{S},
    d::AffinePushfwd,
    y,
) where {S<:MeasureBase.StdMeasure}
    f = getfield(d, :f)
    z = MeasureBase.transport_to_std(S, parent(d), _affine_pullback(f, y))
    if y isa AbstractArray && !insupportof(d, y)
        return map(_ -> convert(float(eltype(z)), NaN), z)
    end
    return z
end
@inline function MeasureBase.transport_from_std(
    ::Type{S},
    d::AffinePushfwd,
    z,
) where {S<:MeasureBase.StdMeasure}
    getfield(d, :f)(MeasureBase.transport_from_std(S, parent(d), z))
end

function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::AffinePushfwd,
    Y,
) where {S<:MeasureBase.StdMeasure}
    f = getfield(d, :f)
    Z = _affine_pullback(f, Y)
    U = MeasureBase.batched_transport_to_std(S, parent(d), Z)
    if Y isa AbstractArray && _needs_subspace_check(f)
        if Y isa AbstractVector
            _in_affine_image(f, Z, Y) ||
                return map(_ -> convert(float(eltype(U)), NaN), U)
        else
            ins = reshape(_batched_in_affine_image(f, Z, Y), (1, Base.tail(size(Y))...))
            T_nan = float(eltype(U))
            return ifelse.(ins, T_nan.(U), T_nan(NaN))
        end
    end
    return U
end

function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::AffinePushfwd,
    U::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    Z = MeasureBase.batched_transport_from_std(S, parent(d), U)
    return getfield(d, :f)(Z)
end

@inline MeasureBase.mspace_ndims(::Type{<:_ScalarAffine{N,M}}) where {N,M} = MeasureBase.mspace_ndims(M)
@inline MeasureBase.stream_ndims(::Type{<:_ScalarAffine{N,M}}) where {N,M} = MeasureBase.stream_ndims(M)
@inline MeasureBase.fixed_stream_size(::Type{<:_ScalarAffine{N,M}}) where {N,M} = MeasureBase.fixed_stream_size(M)
@inline MeasureBase.mspace_flatsize(::Type{<:_ScalarAffine{N,M}}) where {N,M} = MeasureBase.mspace_flatsize(M)
@inline MeasureBase.mspace_flatsize(d::_ScalarAffine) = MeasureBase.mspace_flatsize(parent(d))
@inline MeasureBase.mspace_elsize(d::_ScalarAffine) = MeasureBase.mspace_elsize(parent(d))

@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{(:μ,),M,<:Tuple{AbstractArray{<:Any,K}}}}) where {M,K} = K
@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{N,M,<:Tuple{AbstractArray{<:Any,K},Number}}}) where {N,M,K} = K
@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{N,M,<:Tuple{Any,_MatrixOrFactorization}}}) where {N,M} = 1
@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{(:σ,),M,<:Tuple{_MatrixOrFactorization}}}) where {M} = 1
@inline MeasureBase.mspace_ndims(::Type{<:AffinePushfwd{(:λ,),M,<:Tuple{_MatrixOrFactorization}}}) where {M} = 1
@inline MeasureBase.mspace_flatsize(d::AffinePushfwd) = _affine_outsize(getfield(d, :f))
@inline MeasureBase.mspace_elsize(d::AffinePushfwd) = _affine_outsize(getfield(d, :f))

Base.size(d::AffinePushfwd) = MeasureBase.mspace_elsize(d)

@inline function MeasureBase.testvalue(::Type{T}, d::AffinePushfwd) where {T}
    f = getfield(d, :f)
    z = testvalue(T, parent(d))
    return _convert_realtype(T, f(z))
end

AffinePushfwd(nt::NamedTuple, μ::AbstractMeasure) = affine(nt, μ)

AffinePushfwd(nt::NamedTuple) = affine(nt)

Base.parent(d::AffinePushfwd) = getfield(d, :parent)

function MeasureBase.paramsof(μ::AffinePushfwd)
    nt1 = getfield(getfield(μ, :f), :par)
    nt2 = paramsof(parent(μ))
    return merge(nt1, nt2)
end

function MeasureBase.paramnames(::Type{A}) where {N,M,A<:AffinePushfwd{N,M}}
    tuple(union(N, paramnames(M))...)
end

Base.propertynames(d::AffinePushfwd{N}) where {N} = N ∪ (:parent, :f)

@inline function Base.getproperty(d::AffinePushfwd, s::Symbol)
    if s === :parent
        return getfield(d, :parent)
    elseif s === :f
        return getfield(d, :f)
    else
        return getproperty(getfield(d, :f), s)
    end
end

MeasureBase.massof(d::AffinePushfwd) = massof(parent(d))

@inline MeasureBase.logdensity_def(d::AffinePushfwd, x::AbstractArray) =
    MeasureBase.logdensity_def(d.parent, _affine_pullback(d.f, x))

@inline function MeasureBase.logdensity_def(d::AffinePushfwd, x)
    size(d.f) === () || MeasureBase._throw_size_mismatch()
    if x isa Real && isfinite(x) && _is_counting_int_1d(d.parent)
        z = _affine_pullback(d.f, x)
        v = _primal_val(z)
        if isfinite(v) && abs(v) < Float64(typemax(Int) ÷ 2)
            k = round(Int, v)
            _primal_val(d.f(k)) == _primal_val(x) &&
                return logdensity_def(d.parent, _is_ad_dual(z) ? oftype(z, k) : k)
        end
    end
    z = x isa Real ? _affine_1d_preimage(d, x) : _affine_pullback(d.f, x)
    logdensity_def(d.parent, z)
end

const _LebesgueRoot = Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}

# The image of a Lebesgue measure on ℝⁿ
function _affine_power_lebesgue_base(f::AffineTransform, parent::MeasureBase.PowerMeasure{<:_LebesgueRoot})
    size(f) === () || size(parent) == supportdim(paramsof(f)) ||
        throw(DimensionMismatch("an affine transform of input size $(supportdim(paramsof(f))) doesn't match a parent of size $(size(parent))"))
    return _affine_lebesgue_image(f, parent)
end

_affine_lebesgue_image(f::AffineTransform{(:μ,)}, parent) = weightedmeasure(-logjac(f), parent)
_affine_lebesgue_image(f::AffineTransform{N,<:Union{_ScalarPars,Tuple{AbstractArray,Number}}}, parent) where {N} =
    weightedmeasure(-length(parent) * logjac(f), parent)
_affine_lebesgue_image(f::AffineTransform{N,<:Union{Tuple{S},Tuple{Any,S}}}, parent) where {N,S<:_StaticallySquareMat} =
    weightedmeasure(-_finite_logjac(f), parent)
function _affine_lebesgue_image(f::AffineTransform, parent)
    (m, n) = size(f)
    m < n &&
        throw(ArgumentError("AffinePushfwd basemeasure requires an injective transform (got input dimension $n > output dimension $m)"))
    lj = _finite_logjac(f)
    if m > n && !_is_ad_dual_type(_affine_par_eltype(f))
        r = rank(f)
        r == n || throw(ArgumentError("AffinePushfwd basemeasure requires full rank $n (got rank $r)"))
    end
    return weightedmeasure(-lj, SubspaceLebesgue(paramsof(f)))
end

function _finite_logjac(f::AffineTransform)
    lj = logjac(f)
    isfinite(lj) || throw(ArgumentError("AffinePushfwd basemeasure requires full rank (got logjac = $lj)"))
    return lj
end

@inline _affine_root_logweight(
    f::AffineTransform{N,<:_ScalarPars},
    ::_LebesgueRoot,
) where {N} = -Static.dynamic(logjac(f))

@inline function _affine_root_logweight(
    f::AffineTransform,
    r::MeasureBase.PowerMeasure{L},
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    w = _affine_power_lebesgue_base(f, r)
    return Static.dynamic(w.logweight)
end

@inline _affine_root_logweight(::AffineTransform, ::Any) = 0

function _affine_batched_lattice_preimage(f::AffineTransform, parent, Y::AbstractArray, Z::AbstractArray)
    if MeasureBase._integer_lattice(parent) && eltype(Z) <: AbstractFloat
        K = round.(Z)
        Y_img = f(K)
        if Y isa AbstractVector
            return all(Y_img .== Y) ? K : oftype.(Z, NaN)
        else
            k_nd = MeasureBase._stream_ndims(parent)
            if k_nd isa Static.StaticInteger{1}
                valid = all(Y_img .== Y; dims = 1)
                return ifelse.(valid, K, oftype.(Z, NaN))
            end
        end
    end
    return Z
end

function MeasureBase.batched_logdensity_def(d::AffinePushfwd, Y::AbstractArray)
    k = MeasureBase._stream_ndims(d)
    if k isa Static.StaticInteger{0} && _has_atoms(d.parent)
        return MeasureBase._default_batched_kernel(logdensity_def, d, Y, k)
    end
    if k isa Static.StaticInteger
        f = getfield(d, :f)
        Z = _affine_pullback(f, Y)
        return MeasureBase._batched_logdensity_def(d.parent, Z)
    end
    return MeasureBase._default_batched_kernel(logdensity_def, d, Y, k)
end

function MeasureBase.batched_logdensityof_impl(d::AffinePushfwd, Y::AbstractArray)
    k = MeasureBase._stream_ndims(d)
    if !(k isa Static.StaticInteger) ||
       !MeasureBase._has_basemeasure(typeof(d.parent)) ||
       (k isa Static.StaticInteger{0} && _has_atoms(d.parent))
        return MeasureBase._default_batched_kernel(MeasureBase.logdensityof_impl, d, Y, k)
    end
    f = getfield(d, :f)
    r = rootmeasure(d.parent)
    ladj = _affine_root_logweight(f, r)
    Z_raw = _affine_pullback(f, Y)
    Z = _affine_batched_lattice_preimage(f, d.parent, Y, Z_raw)
    ℓ_parent = MeasureBase.batched_logdensityof_impl(d.parent, Z)
    ℓ = iszero(ladj) && ladj isa Integer ? ℓ_parent : MeasureBase._lazy_combine_ladj(ℓ_parent, ladj)
    if _needs_subspace_check(f)
        ins = _batched_in_affine_image(f, Z_raw, Y)
        return ifelse.(ins, ℓ, oftype.(ℓ, -Inf))
    end
    return ℓ
end

@inline MeasureBase.basemeasure(d::AffinePushfwd) = affine(getfield(d, :f), basemeasure(d.parent))

# We can't do this until we know we're working with Lebesgue measure, since for
# example it wouldn't make sense to apply a log-Jacobian to a point measure
@inline MeasureBase.basemeasure(d::_ScalarAffine{N,<:_LebesgueRoot}) where {N} = weightedmeasure(-logjac(d), d.parent)
@inline MeasureBase.basemeasure(d::AffinePushfwd{N,<:MeasureBase.PowerMeasure{<:_LebesgueRoot}}) where {N} =
    _affine_power_lebesgue_base(getfield(d, :f), d.parent)

logjac(d::AffinePushfwd) = logjac(getfield(d, :f))

function Random.rand!(rng::Random.AbstractRNG, d::AffinePushfwd, x::AbstractArray{T}) where {T}
    f = getfield(d, :f)
    z = rand(MeasureBase.GenContext{T <: AbstractFloat ? T : Float64}(rng), parent(d))
    sz = size(f) === () ? size(z) : _affine_outsize(f)
    size(x) == sz || throw(DimensionMismatch("expected an array of size $sz, got $(size(x))"))
    _scale!(x, f, z)
    f isa _WithShift && (x .+= f.μ)
    return x
end
Random.rand!(d::AffinePushfwd, x::AbstractArray) = rand!(Random.default_rng(), d, x)

_scale!(x, ::AffineTransform{(:μ,)}, z) = copyto!(x, z)
_scale!(x, f::_WithScale, z) = _mul!(x, f.σ, z)
_scale!(x, f::_WithInverseScale, z) = _div!(x, f.λ, z)
_mul!(x, a::Number, z) = x .= a .* z
_mul!(x, A::AbstractMatrix, z) = mul!(x, A, z)
_mul!(x, A::Factorization, z) = mul!(x, Matrix(A), z)
_div!(x, a::Number, z) = x .= a .\ z
_div!(x, A::AbstractMatrix, z) = ldiv!(x, factorize(A), z)
_div!(x, A::Factorization, z) = ldiv!(x, A, z)

@inline _has_atomic_root(m) =
    MeasureBase._atomic_draw(m) ||
    (MeasureBase._has_basemeasure(typeof(m)) &&
     MeasureBase._root_kind(_root(m)) isa MeasureBase._AtomicRoot)

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::AffinePushfwd)
    T = MeasureBase.get_precision(ctx)
    z = MeasureBase.rand_impl(ctx, parent(d))
    y = getfield(d, :f)(z)
    _has_atomic_root(parent(d)) || return _convert_realtype(T, y)
    # An atom of the parent is rounded to `T`, and only the image in `T` still shows that it's one
    return z isa T ? _convert_realtype(T, y) : y
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::AffinePushfwd,
    sz::MeasureBase.SizeLike,
)
    Z = MeasureBase.batched_rand_impl(ctx, parent(d), sz)
    Y = getfield(d, :f)(Z)
    return _has_atomic_root(parent(d)) ? Y : _convert_realtype(MeasureBase.get_precision(ctx), Y)
end

@inline function MeasureBase.insupportof(d::AffinePushfwd, x)
    _has_size(x, MeasureBase.mspace_elsize(d)) || return false
    if x isa Real && isfinite(x) && _is_counting_int_1d(d.parent)
        z1 = _primal_val(_affine_pullback(d.f, x))
        isfinite(z1) && abs(z1) < Float64(typemax(Int) ÷ 2) || return false
        k = round(Int, z1)
        return _primal_val(d.f(k)) == _primal_val(x) && insupportof(d.parent, k)
    end
    x isa Real && return insupportof(d.parent, _affine_1d_preimage(d, x))
    z = _affine_pullback(d.f, x)
    insupportof(d.parent, z) || return false
    _needs_subspace_check(d.f) && return _in_affine_image(d.f, z, x)
    return true
end

MeasureBase._symmetric_about_zero(d::_ScalarAffine) = MeasureBase._symmetric_about_zero(parent(d))
MeasureBase._symmetric_about_zero(d::Union{_ScalarAffine{(:μ,)},_ScalarAffine{(:μ, :σ)},_ScalarAffine{(:μ, :λ)}}) =
    iszero(d.μ) ? MeasureBase._symmetric_about_zero(parent(d)) : False()

@inline function Statistics.mean(d::AffinePushfwd)
    f = getfield(d, :f)
    f(mean(parent(d)))
end

# With a scalar for the linear map, the coordinates are scaled one by one
const _Coordinatewise = Union{
    AffinePushfwd{(:μ,)},
    AffinePushfwd{N,M,<:Union{_ScalarPars,Tuple{AbstractArray,Number}}} where {N,M},
}
Statistics.std(d::_Coordinatewise) = abs.(_scale(getfield(d, :f), std(parent(d))))
Statistics.var(d::_Coordinatewise) = _scale(getfield(d, :f), _scale(getfield(d, :f), var(parent(d))))
Statistics.std(d::AffinePushfwd) = sqrt.(var(d))
Statistics.var(d::AffinePushfwd) = diag(cov(d))
Statistics.cov(d::_Coordinatewise) = _scale(getfield(d, :f), _scale(getfield(d, :f), cov(parent(d))))
function Statistics.cov(d::AffinePushfwd)
    f = getfield(d, :f)
    # `A * C * A'` for the linear map `A`, because `C` is symmetric
    return _scale(f, _scale(f, Matrix(cov(parent(d))))')
end

@inline _is_counting_int_root(::Union{CountingBase,Counting}) = true
@inline _is_counting_int_root(d::Union{
    AffinePushfwd{(:μ,),<:Any,<:Tuple{Integer}},
    AffinePushfwd{(:σ,),<:Any,<:Tuple{Integer}},
    AffinePushfwd{(:μ, :σ),<:Any,<:Tuple{Integer,Integer}},
}) = _is_counting_int_root(parent(d))
@inline _is_counting_int_root(::Any) = false
@inline _is_counting_int_1d(m) = _is_counting_int_root(_root(m))

###############################################################################
# Atoms
#
# `f` rounds, so `f \ f(c)` can miss `c`. That matters if `c` is an atom.

# An affine map moves atoms, but doesn't remove them
MeasureBase._atom_free(d::AffinePushfwd) = MeasureBase._atom_free(parent(d))

# The atom of `m` for which `hits` is true, or `z` if there's none
@inline _snap_to_atom(m, hits::F, z) where {F} = z
@inline _snap_to(c, hits::F, z) where {F} = c isa Real && hits(c) ? first(promote(c, z)) : last(promote(c, z))
@inline _snap_to_atom(m::Dirac{<:Real}, hits::F, z) where {F} = _snap_to(m.x, hits, z)
@inline _snap_to_atom(m::MeasureBase.AbstractWeightedMeasure, hits::F, z) where {F} =
    _snap_to_atom(MeasureBase.basemeasure(m), hits, z)
@inline _snap_to_atom(m::MeasureBase.RestrictedMeasure, hits::F, z) where {F} = _snap_to_atom(m.base, hits, z)
@inline _snap_to_atom(m::MeasureBase.SuperpositionMeasure, hits::F, z) where {F} =
    foldl((z, c) -> _snap_to_atom(c, hits, z), m.components; init = z)
@inline function _snap_to_atom(m::AffinePushfwd, hits::F, z) where {F}
    f = getfield(m, :f)
    c = _snap_to_atom(parent(m), hits ∘ f, _affine_pullback(f, z))
    return _snap_to(f(c), hits, z)
end

# Whether `f` maps `c` to `x`, in the precision of `x`
@inline function _maps_to(f::F, c, x::T) where {F,T}
    fc, v = _primal_val(f(c)), _primal_val(x)
    fc == v && return true
    T <: AbstractFloat && !_is_ad_dual(c) || return false
    return convert(T, fc) == v || convert(T, _primal_val(f(convert(T, c)))) == v
end

# `f \ x`, or the atom that `f` maps to `x`
@inline function _affine_1d_preimage(d::AffinePushfwd, x)
    f = getfield(d, :f)
    z = _affine_pullback(f, x)
    return _has_atoms(parent(d)) ? _snap_to_atom(parent(d), c -> _maps_to(f, c, x), z) : z
end

# The mass of `{z}`
@inline _atom_mass(m, z) = exp(_atom_logmass(m, z))
@inline _atom_mass(m::AffinePushfwd, z) = _atom_mass(parent(m), _affine_1d_preimage(m, z))

@inline _apply_or_noinv(f, z::MeasureBase.NoSMFInverse) = z
@inline _apply_or_noinv(f, z) = f(z)

@inline _flip_smf(parent_d, p::MeasureBase.NoSMF) = p
@inline function _flip_smf(parent_d, p)
    fp = float(p)
    m = massof(parent_d)
    if m === static(1.0) || m === static(1)
        return one(fp) - fp
    end
    md = dynamic(m)
    return md isa Real && isfinite(md) ? md - fp : one(fp) - fp
end

@inline _is_increasing(::AffineTransform{(:μ,)}) = true
@inline _is_increasing(f::_WithScale) = f.σ > 0
@inline _is_increasing(f::_WithInverseScale) = f.λ > 0

@inline function _tail_smf(parent_d, z)
    cs = MeasureBase.csmf(parent_d, z)
    cs isa Real && return cs
    return _flip_smf(parent_d, smf(parent_d, z))
end

# The end of `{z : f(z) ≤ x}` for a parent with atoms, ignoring derivatives
function _affine_1d_bound(d::AffinePushfwd, x)
    f, p_d, v = _primal_val ∘ getfield(d, :f), parent(d), _primal_val(x)
    z = _primal_val(_affine_1d_preimage(d, x))
    isfinite(z) && isfinite(v) || return z
    up = _is_increasing(getfield(d, :f))
    if _is_counting_int_1d(p_d)
        abs(z) < Float64(typemax(Int) ÷ 2) || return z
        k, s = up ? (floor(Int, z), 1) : (ceil(Int, z), -1)
        # Neighbors have the same image if `f` rounds that much
        f(k + s) == f(k) && return oftype(z, k)
        while f(k + s) ≤ v
            k += s
        end
        while f(k) > v
            k -= s
        end
        return oftype(z, k)
    end
    (f(z) ≤ v || _maps_to(f, z, v)) && return z
    return up ? prevfloat(z) : nextfloat(z)
end

function _affine_1d_smf(d::AffinePushfwd, x)
    p_d, up = parent(d), _is_increasing(getfield(d, :f))
    z = _affine_pullback(getfield(d, :f), x)
    _has_atoms(p_d) || return up ? smf(p_d, z) : _tail_smf(p_d, z)
    b = _affine_1d_bound(d, x)
    # `b`, with the derivatives of `z`
    zb = isfinite(b) ? z + (b - _primal_val(z)) : z
    up && return smf(p_d, zb)
    # P(X ≥ b)
    if _is_counting_int_1d(p_d)
        isfinite(b) && return _tail_smf(p_d, zb - 1)
        s0 = smf(p_d, 0)
        s0 isa MeasureBase.NoSMF && return s0
        T = float(typeof(s0))
        return isnan(b) ? T(NaN) : b < zero(b) ? T(_flip_smf(p_d, zero(T))) : zero(T)
    end
    tail = _tail_smf(p_d, zb)
    (tail isa MeasureBase.NoSMF || !isfinite(b)) && return tail
    return tail + _atom_mass(p_d, b)
end

function _neg_scale_invsmf(d::AffinePushfwd, p)
    f = getfield(d, :f)
    p_d = parent(d)
    q = _flip_smf(p_d, p)
    z = invsmf(p_d, q)
    z isa MeasureBase.NoSMFInverse && return z
    if _is_counting_int_1d(p_d) && !_is_ad_dual(p) && p isa Real
        isnan(p) && return f(z)
        isfinite(z) || return f(z)
        k = Int(z)
        fp = float(p)
        tol = 8 * eps(fp)
        thresh = p ≤ zero(p) ? fp : max(fp - tol, fp / 2, nextfloat(zero(fp)))
        while insupportof(p_d, k + 1) && smf(d, f(k + 1)) ≥ thresh
            k += 1
        end
        while insupportof(p_d, k - 1) && smf(d, f(k)) < thresh
            k -= 1
        end
        return f(k)
    end
    return f(z)
end

###############################################################################
# smf

@inline MeasureBase.smf(d::_ScalarAffine, x) = _affine_1d_smf(d, x)

###############################################################################
# csmf / logsmf / logcsmf / invcsmf / invlogsmf / invlogcsmf (atom-free 1D parents)

# A decreasing map swaps the tails
@inline function _affine_tail(F::Fn, G::Gn, d::AffinePushfwd, x) where {Fn,Gn}
    _has_atoms(parent(d)) && return MeasureBase.NoSMF()
    f = getfield(d, :f)
    z = _affine_pullback(f, x)
    return _is_increasing(f) ? F(parent(d), z) : G(parent(d), z)
end
@inline function _affine_tail_quantile(F::Fn, G::Gn, d::AffinePushfwd, p) where {Fn,Gn}
    _has_atoms(parent(d)) && return MeasureBase.NoSMFInverse()
    f = getfield(d, :f)
    return _apply_or_noinv(f, _is_increasing(f) ? F(parent(d), p) : G(parent(d), p))
end

@inline MeasureBase.csmf(d::_ScalarAffine, x) = _affine_tail(MeasureBase.csmf, smf, d, x)
@inline MeasureBase.logsmf(d::_ScalarAffine, x) = _affine_tail(MeasureBase.logsmf, MeasureBase.logcsmf, d, x)
@inline MeasureBase.logcsmf(d::_ScalarAffine, x) = _affine_tail(MeasureBase.logcsmf, MeasureBase.logsmf, d, x)
@inline MeasureBase.invcsmf(d::_ScalarAffine, q) = _affine_tail_quantile(MeasureBase.invcsmf, invsmf, d, q)
@inline MeasureBase.invlogsmf(d::_ScalarAffine, lp) =
    _affine_tail_quantile(MeasureBase.invlogsmf, MeasureBase.invlogcsmf, d, lp)
@inline MeasureBase.invlogcsmf(d::_ScalarAffine, lq) =
    _affine_tail_quantile(MeasureBase.invlogcsmf, MeasureBase.invlogsmf, d, lq)

###############################################################################
# invsmf

@inline function MeasureBase.invsmf(d::_ScalarAffine, p)
    f = getfield(d, :f)
    return _is_increasing(f) ? _apply_or_noinv(f, invsmf(parent(d), p)) : _neg_scale_invsmf(d, p)
end

function MeasureBase.invsmf(d::_ScalarAffine, a::Real, Δp::Real)
    p_d = parent(d)
    f = getfield(d, :f)
    if _is_increasing(f)
        return _apply_or_noinv(f, invsmf(p_d, _affine_1d_preimage(d, a), Δp))
    end
    if !_is_counting_int_1d(p_d)
        return _apply_or_noinv(f, invsmf(p_d, _affine_1d_preimage(d, a), -Δp))
    end
    (isnan(a) || isnan(Δp)) && return f(NaN)
    fa = smf(d, a)
    fa isa MeasureBase.NoSMF && return MeasureBase.NoSMFInverse()
    iszero(Δp) && return invsmf(d, fa)
    m = dynamic(massof(p_d))
    m_hi = m isa Real && isfinite(m) ? float(m) : one(float(fa))
    target = clamp(fa + Δp, zero(float(fa)), m_hi)
    q = _flip_smf(p_d, target)
    z = invsmf(p_d, q)
    z isa MeasureBase.NoSMFInverse && return z
    isfinite(z) || return f(z)
    k = Int(z)
    ft = float(target)
    tol = 8 * eps(float(max(abs(fa), abs(Δp), abs(target))))
    thresh = target ≤ zero(target) ? ft : max(ft - tol, ft / 2, nextfloat(zero(ft)))
    while insupportof(p_d, k + 1) && smf(d, f(k + 1)) ≥ thresh
        k += 1
    end
    while insupportof(p_d, k - 1) && smf(d, f(k)) < thresh
        k -= 1
    end
    return f(k)
end
