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

@inline _normalize_affine_par(nt::NamedTuple{(:σ,)}) =
    nt.σ isa Cholesky ? (σ = getL(nt.σ),) : nt
@inline _normalize_affine_par(nt::NamedTuple{(:λ,)}) =
    nt.λ isa Cholesky ? (λ = getU(nt.λ),) : nt
@inline _normalize_affine_par(nt::NamedTuple{(:μ, :σ)}) =
    nt.σ isa Cholesky ? (μ = nt.μ, σ = getL(nt.σ)) : nt
@inline _normalize_affine_par(nt::NamedTuple{(:μ, :λ)}) =
    nt.λ isa Cholesky ? (μ = nt.μ, λ = getU(nt.λ)) : nt
@inline _normalize_affine_par(nt::NamedTuple) = nt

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

@inline _lmul_mat_or_fac(A::Factorization, x) = Matrix(A) * x
@inline _lmul_mat_or_fac(A, x) = A * x

@inline _ldiv_mat_or_fac(A::Factorization, z::StridedVector) = A \ z
@inline _ldiv_mat_or_fac(A::Factorization, Z::StridedMatrix) = A \ Z
@inline _ldiv_mat_or_fac(A::Factorization, z::AbstractVector) = A \ collect(z)
@inline _ldiv_mat_or_fac(A::Factorization, Z::AbstractMatrix) = A \ Matrix(Z)
@inline _ldiv_mat_or_fac(A, Z) = A \ Z

function MeasureBase.Adapt.adapt_structure(to, f::AffineTransform)
    AffineTransform(MeasureBase.Adapt.adapt(to, paramsof(f)))
end

@inline InverseFunctions.inverse(f::AffineTransform{(:μ, :σ)}) = AffineTransform((μ = -(f.σ \ f.μ), λ = f.σ))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ, :λ)}) = AffineTransform((μ = -_lmul_mat_or_fac(f.λ, f.μ), σ = f.λ))
@inline InverseFunctions.inverse(f::AffineTransform{(:σ,)}) = AffineTransform((λ = f.σ,))
@inline InverseFunctions.inverse(f::AffineTransform{(:λ,)}) = AffineTransform((σ = f.λ,))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ,)}) = AffineTransform((μ = -f.μ,))

# `size(f) == (m,n)` means `f : ℝⁿ → ℝᵐ`  
Base.size(f::AffineTransform{(:μ, :σ)}) = size(f.σ)
Base.size(f::AffineTransform{(:μ, :λ)}) = size(f.λ)
Base.size(f::AffineTransform{(:σ,)}) = size(f.σ)
Base.size(f::AffineTransform{(:λ,)}) = size(f.λ)

_mat_for_rank(A::Factorization) = Matrix(A)
_mat_for_rank(A) = A

LinearAlgebra.rank(f::AffineTransform{(:μ,)}) = length(f.μ)
LinearAlgebra.rank(f::AffineTransform{(:σ,)}) = rank(_mat_for_rank(f.σ))
LinearAlgebra.rank(f::AffineTransform{(:λ,)}) = rank(_mat_for_rank(f.λ))
LinearAlgebra.rank(f::AffineTransform{(:μ, :σ)}) = rank(_mat_for_rank(f.σ))
LinearAlgebra.rank(f::AffineTransform{(:μ, :λ)}) = rank(_mat_for_rank(f.λ))

function Base.size(f::AffineTransform{(:μ,)})
    (n,) = size(f.μ)
    return (n, n)
end

Base.size(f::AffineTransform, n::Int) = @inbounds size(f)[n]

(f::AffineTransform{(:μ,)})(x) = x + f.μ
(f::AffineTransform{(:σ,)})(x) = _lmul_mat_or_fac(f.σ, x)
(f::AffineTransform{(:λ,)})(x) = f.λ \ x
(f::AffineTransform{(:μ, :σ)})(x) = _lmul_mat_or_fac(f.σ, x) + f.μ
(f::AffineTransform{(:μ, :λ)})(x) = f.λ \ x + f.μ

rowsize(x) = ()
rowsize(x::Union{AbstractArray,Factorization}) = (size(x, 1),)

function rowsize(f::AffineTransform)
    size_f = size(f)

    size_f isa Tuple{} && return 0
    return first(size_f)
end

colsize(x) = ()
colsize(x::Union{AbstractArray,Factorization}) = (size(x, 2),)

function colsize(f::AffineTransform)
    size_f = size(f)

    size_f isa NTuple{2} && return last(size_f)
    return 0
end

@inline function apply!(x, f::AffineTransform{(:μ,)}, z)
    x .= z .+ f.μ
    return x
end

@inline function apply!(x, f::AffineTransform{(:σ,),Tuple{F}}, z) where {F<:Factorization}
    mul!(x, Matrix(f.σ), z)
    return x
end

@inline function apply!(x, f::AffineTransform{(:σ,)}, z)
    mul!(x, f.σ, z)
    return x
end

@inline function apply!(x, f::AffineTransform{(:λ,),Tuple{F}}, z) where {F<:Factorization}
    ldiv!(x, f.λ, z)
    return x
end

@inline function apply!(x, f::AffineTransform{(:λ,)}, z)
    ldiv!(x, factorize(f.λ), z)
    return x
end

@inline function apply!(x, f::AffineTransform{(:μ, :σ)}, z)
    apply!(x, AffineTransform((σ = f.σ,)), z)
    apply!(x, AffineTransform((μ = f.μ,)), x)
    return x
end

@inline function apply!(x, f::AffineTransform{(:μ, :λ)}, z)
    apply!(x, AffineTransform((λ = f.λ,)), z)
    apply!(x, AffineTransform((μ = f.μ,)), x)
    return x
end

@inline function logjac(x::AbstractMatrix)
    (m, n) = size(x)
    m == n && return first(logabsdet(x))

    # Equivalent to sum(log, svdvals(x)), but much faster
    m > n && return first(logabsdet(x' * x)) / 2
    return first(logabsdet(x * x')) / 2
end

logjac(x::Factorization) = first(logabsdet(x))
logjac(x::Number) = log(abs(x))

# TODO: `log` doesn't work for the multivariate case, we need the log absolute determinant
logjac(f::AffineTransform{(:μ, :σ)}) = logjac(f.σ)
logjac(f::AffineTransform{(:μ, :λ)}) = -logjac(f.λ)
logjac(f::AffineTransform{(:σ,)}) = logjac(f.σ)
logjac(f::AffineTransform{(:λ,)}) = -logjac(f.λ)
logjac(f::AffineTransform{(:μ,)}) = static(0.0)

###############################################################################

@inline _as_columns(x::AbstractVector) = x
@inline _as_columns(X::AbstractArray) = reshape(X, (size(X, 1), :))
@inline _columns_back(y::AbstractVector, ::AbstractVector) = y
@inline _columns_back(Y::AbstractMatrix, X::AbstractArray) =
    reshape(Y, (size(Y, 1), Base.tail(size(X))...))

@inline function _check_leading_dims(A::AbstractArray, sz::Dims{K}) where {K}
    if ndims(A) < K || ntuple(i -> size(A, i), Val(K)) != sz
        MeasureBase._throw_size_mismatch()
    end
    return nothing
end

@inline _affine_batched_fwd(f::AffineTransform{(:μ,),<:Tuple{Number}}, Z) = Z .+ f.μ
@inline _affine_batched_fwd(f::AffineTransform{(:σ,),<:Tuple{Number}}, Z) = f.σ .* Z
@inline _affine_batched_fwd(f::AffineTransform{(:λ,),<:Tuple{Number}}, Z) = f.λ .\ Z
@inline _affine_batched_fwd(f::AffineTransform{(:μ, :σ),<:Tuple{Number,Number}}, Z) =
    f.σ .* Z .+ f.μ
@inline _affine_batched_fwd(f::AffineTransform{(:μ, :λ),<:Tuple{Number,Number}}, Z) =
    f.λ .\ Z .+ f.μ

@inline function _affine_batched_fwd(
    f::AffineTransform{(:μ,),<:Tuple{AbstractArray}},
    Z::AbstractArray,
)
    _check_leading_dims(Z, size(f.μ))
    return Z .+ f.μ
end
@inline function _affine_batched_fwd(
    f::AffineTransform{(:μ, :σ),<:Tuple{AbstractArray,Number}},
    Z::AbstractArray,
)
    _check_leading_dims(Z, size(f.μ))
    return f.σ .* Z .+ f.μ
end
@inline function _affine_batched_fwd(
    f::AffineTransform{(:μ, :λ),<:Tuple{AbstractArray,Number}},
    Z::AbstractArray,
)
    _check_leading_dims(Z, size(f.μ))
    return f.λ .\ Z .+ f.μ
end
@inline function _affine_batched_fwd(
    f::AffineTransform{(:σ,),<:Tuple{Union{AbstractMatrix,Factorization}}},
    Z::AbstractArray,
)
    (_, n_in) = _affine_inout_dims(f)
    ndims(Z) >= 1 && size(Z, 1) == n_in || MeasureBase._throw_size_mismatch()
    return _columns_back(_lmul_mat_or_fac(f.σ, _as_columns(Z)), Z)
end
@inline function _affine_batched_fwd(
    f::AffineTransform{(:μ, :σ),<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}},
    Z::AbstractArray,
)
    (m_out, n_in) = _affine_inout_dims(f)
    length(f.μ) == m_out || throw(
        DimensionMismatch(
            "AffineTransform shift length $(length(f.μ)) does not match output dimension $m_out",
        ),
    )
    ndims(Z) >= 1 && size(Z, 1) == n_in || MeasureBase._throw_size_mismatch()
    return _columns_back(_lmul_mat_or_fac(f.σ, _as_columns(Z)) .+ f.μ, Z)
end
@inline function _affine_batched_fwd(
    f::AffineTransform{(:λ,),<:Tuple{Union{AbstractMatrix,Factorization}}},
    Z::AbstractArray,
)
    (_, n_in) = _affine_inout_dims(f)
    ndims(Z) >= 1 && size(Z, 1) == n_in || MeasureBase._throw_size_mismatch()
    return _columns_back(_ldiv_mat_or_fac(f.λ, _as_columns(Z)), Z)
end
@inline function _affine_batched_fwd(
    f::AffineTransform{(:μ, :λ),<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}},
    Z::AbstractArray,
)
    (m_out, n_in) = _affine_inout_dims(f)
    length(f.μ) == m_out || throw(
        DimensionMismatch(
            "AffineTransform shift length $(length(f.μ)) does not match output dimension $m_out",
        ),
    )
    ndims(Z) >= 1 && size(Z, 1) == n_in || MeasureBase._throw_size_mismatch()
    return _columns_back(_ldiv_mat_or_fac(f.λ, _as_columns(Z)) .+ f.μ, Z)
end

function MeasureBase.batched_apply(
    f::AffineTransform,
    X::AbstractArray{<:AbstractVector{<:Number}},
)
    X_flat = MeasureBase._flat_storage(X)
    X_flat isa AbstractArray{<:Number} && return _affine_batched_fwd(f, X_flat)
    return MeasureBase._stack_variates(map(f, X))
end

@inline _affine_batched_inv(f::AffineTransform{(:μ,),<:Tuple{Number}}, Y) = Y .- f.μ
@inline _affine_batched_inv(f::AffineTransform{(:σ,),<:Tuple{Number}}, Y) = f.σ .\ Y
@inline _affine_batched_inv(f::AffineTransform{(:λ,),<:Tuple{Number}}, Y) = f.λ .* Y
@inline _affine_batched_inv(f::AffineTransform{(:μ, :σ),<:Tuple{Number,Number}}, Y) =
    f.σ .\ (Y .- f.μ)
@inline _affine_batched_inv(f::AffineTransform{(:μ, :λ),<:Tuple{Number,Number}}, Y) =
    f.λ .* (Y .- f.μ)

@inline function _affine_batched_inv(
    f::AffineTransform{(:μ,),<:Tuple{AbstractArray}},
    Y::AbstractArray,
)
    _check_leading_dims(Y, size(f.μ))
    return Y .- f.μ
end
@inline function _affine_batched_inv(
    f::AffineTransform{(:μ, :σ),<:Tuple{AbstractArray,Number}},
    Y::AbstractArray,
)
    _check_leading_dims(Y, size(f.μ))
    return f.σ .\ (Y .- f.μ)
end
@inline function _affine_batched_inv(
    f::AffineTransform{(:μ, :λ),<:Tuple{AbstractArray,Number}},
    Y::AbstractArray,
)
    _check_leading_dims(Y, size(f.μ))
    return f.λ .* (Y .- f.μ)
end
@inline function _affine_batched_inv(
    f::AffineTransform{(:σ,),<:Tuple{Union{AbstractMatrix,Factorization}}},
    Y::AbstractArray,
)
    (m_out, _) = _affine_inout_dims(f)
    ndims(Y) >= 1 && size(Y, 1) == m_out || MeasureBase._throw_size_mismatch()
    return _columns_back(solve(f.σ, _as_columns(Y)), Y)
end
@inline function _affine_batched_inv(
    f::AffineTransform{(:μ, :σ),<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}},
    Y::AbstractArray,
)
    (m_out, _) = _affine_inout_dims(f)
    length(f.μ) == m_out || throw(
        DimensionMismatch(
            "AffineTransform shift length $(length(f.μ)) does not match output dimension $m_out",
        ),
    )
    ndims(Y) >= 1 && size(Y, 1) == m_out || MeasureBase._throw_size_mismatch()
    Y2 = _as_columns(Y)
    Yc = Y2 isa AbstractVector ? _sub_mapped(Y2, f.μ) : Y2 .- f.μ
    return _columns_back(solve(f.σ, Yc), Y)
end
@inline function _affine_batched_inv(
    f::AffineTransform{(:λ,),<:Tuple{Union{AbstractMatrix,Factorization}}},
    Y::AbstractArray,
)
    (m_out, _) = _affine_inout_dims(f)
    ndims(Y) >= 1 && size(Y, 1) == m_out || MeasureBase._throw_size_mismatch()
    return _columns_back(_lmul_mat_or_fac(f.λ, _as_columns(Y)), Y)
end
@inline function _affine_batched_inv(
    f::AffineTransform{(:μ, :λ),<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}},
    Y::AbstractArray,
)
    (m_out, _) = _affine_inout_dims(f)
    length(f.μ) == m_out || throw(
        DimensionMismatch(
            "AffineTransform shift length $(length(f.μ)) does not match output dimension $m_out",
        ),
    )
    ndims(Y) >= 1 && size(Y, 1) == m_out || MeasureBase._throw_size_mismatch()
    Y2 = _as_columns(Y)
    Yc = Y2 isa AbstractVector ? _sub_mapped(Y2, f.μ) : Y2 .- f.μ
    return _columns_back(_lmul_mat_or_fac(f.λ, Yc), Y)
end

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

_affine_par_eltype(f::AffineTransform{(:μ,)}) = eltype(f.μ)
_affine_par_eltype(f::AffineTransform{(:σ,)}) = eltype(f.σ)
_affine_par_eltype(f::AffineTransform{(:λ,)}) = eltype(f.λ)
_affine_par_eltype(f::AffineTransform{(:μ, :σ)}) = promote_type(eltype(f.μ), eltype(f.σ))
_affine_par_eltype(f::AffineTransform{(:μ, :λ)}) = promote_type(eltype(f.μ), eltype(f.λ))

_affine_shift_norm(::AffineTransform{(:σ,)}) = 0.0
_affine_shift_norm(::AffineTransform{(:λ,)}) = 0.0
_affine_shift_norm(f::AffineTransform) = norm(f.μ)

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
    Z2 = _as_columns(Z)
    Y2 = _as_columns(Y)
    Y_hat = _affine_batched_fwd(f, Z2)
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

@inline _affine_pullback(f::AffineTransform{(:σ,),<:Tuple{Union{AbstractMatrix,Factorization}}}, x::AbstractArray) =
    solve(f.σ, x)
@inline _affine_pullback(f::AffineTransform{(:μ, :σ),<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}}, x::AbstractArray) =
    solve(f.σ, _sub_mapped(x, f.μ))
@inline _affine_pullback(f::AffineTransform{(:λ,)}, x::AbstractArray) = _lmul_mat_or_fac(f.λ, x)
@inline _affine_pullback(f::AffineTransform{(:μ, :λ),<:Tuple{AbstractArray,Any}}, x::AbstractArray) =
    _lmul_mat_or_fac(f.λ, _sub_mapped(x, f.μ))
@inline _affine_pullback(f::AffineTransform{(:μ,),<:Tuple{AbstractArray}}, x::AbstractArray) =
    _sub_mapped(x, f.μ)
@inline _affine_pullback(f::AffineTransform, x) = inverse(f)(x)

function MeasureBase.insupportof(d::SubspaceLebesgue, x)
    f = AffineTransform(paramsof(d))
    _affine_domain_compatible(f, x) || return false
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
    Z = _affine_batched_inv(f, X)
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

@inline _is_obviously_noninjective(::AffineTransform{N,<:Union{Tuple{Number},Tuple{Number,Number}}}) where {N} =
    false
@inline _is_obviously_noninjective(::AffineTransform{(:μ,)}) = false
@inline _is_obviously_noninjective(::AffineTransform{N,<:Tuple{AbstractArray,Number}}) where {N} =
    false
@inline function _is_obviously_noninjective(f::AffineTransform)
    (m_out, n_in) = _affine_inout_dims(f)
    return m_out < n_in
end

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
    Z = _affine_batched_inv(f, Y)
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
    return _affine_batched_fwd(getfield(d, :f), Z)
end

@inline function MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{N,M,T}},
) where {N,M,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    MeasureBase.mspace_ndims(M)
end

@inline function MeasureBase.stream_ndims(
    ::Type{<:AffinePushfwd{N,M,T}},
) where {N,M,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    MeasureBase.stream_ndims(M)
end

@inline function MeasureBase.fixed_stream_size(
    ::Type{<:AffinePushfwd{N,M,T}},
) where {N,M,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    MeasureBase.fixed_stream_size(M)
end

@inline function MeasureBase.mspace_flatsize(
    ::Type{<:AffinePushfwd{N,M,T}},
) where {N,M,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    MeasureBase.mspace_flatsize(M)
end

@inline function MeasureBase.mspace_flatsize(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    MeasureBase.mspace_flatsize(parent(d))
end

@inline function MeasureBase.mspace_elsize(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    MeasureBase.mspace_elsize(parent(d))
end

const _AffineArrayOrFac = Union{AbstractArray,Factorization}
const _AffineVecParTuple = Union{
    Tuple{_AffineArrayOrFac},
    Tuple{AbstractArray,_AffineArrayOrFac},
    Tuple{AbstractArray,Number},
}

@inline MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{(:μ,),M,<:Tuple{AbstractArray{<:Any,K}}}},
) where {M,K} = K
@inline MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{(:μ, :σ),M,<:Tuple{AbstractArray{<:Any,K},Number}}},
) where {M,K} = K
@inline MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{(:μ, :λ),M,<:Tuple{AbstractArray{<:Any,K},Number}}},
) where {M,K} = K
@inline MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{(:σ,),M,<:Tuple{Union{AbstractMatrix,Factorization}}}},
) where {M} = 1
@inline MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{(:λ,),M,<:Tuple{Union{AbstractMatrix,Factorization}}}},
) where {M} = 1
@inline MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{(:μ, :σ),M,<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}}},
) where {M} = 1
@inline MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{(:μ, :λ),M,<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}}},
) where {M} = 1

@inline function MeasureBase.mspace_flatsize(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:_AffineVecParTuple}
    size(d)
end

@inline function MeasureBase.mspace_elsize(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:_AffineVecParTuple}
    size(d)
end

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

Base.size(d::AffinePushfwd) = size(d.μ)
Base.size(d::AffinePushfwd{(:σ,)}) = (size(d.σ, 1),)
Base.size(d::AffinePushfwd{(:λ,)}) = (size(d.λ, 2),)

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:σ,),M,<:Tuple{Union{AbstractMatrix,Factorization}}},
    x::AbstractArray,
) where {M}
    z = solve(d.σ, x)
    MeasureBase.logdensity_def(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:σ,),M,<:Tuple{Number}},
    x::AbstractArray,
) where {M}
    z = d.σ \ x
    MeasureBase.logdensity_def(d.parent, z)
end

@inline function MeasureBase.logdensity_def(d::AffinePushfwd{(:λ,)}, x::AbstractArray)
    z = _lmul_mat_or_fac(d.λ, x)
    MeasureBase.logdensity_def(d.parent, z)
end

@inline function _sub_mapped(x::AbstractArray, μ::AbstractArray)
    T = typeof(zero(eltype(x)) - zero(eltype(μ)))
    data = (x, μ)
    MappedArrays.ReadonlyMultiMappedArray{T,ndims(x),typeof(data),typeof(-)}(-, data)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:μ,),M,<:Tuple{AbstractArray}},
    x::AbstractArray,
) where {M}
    z = _sub_mapped(x, d.μ)
    MeasureBase.logdensity_def(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:μ, :σ),M,<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}},
    x::AbstractArray,
) where {M}
    z = solve(d.σ, _sub_mapped(x, d.μ))
    MeasureBase.logdensity_def(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:μ, :σ),M,<:Tuple{AbstractArray,Number}},
    x::AbstractArray,
) where {M}
    z = d.σ \ _sub_mapped(x, d.μ)
    MeasureBase.logdensity_def(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:μ, :λ),M,<:Tuple{AbstractArray,Any}},
    x::AbstractArray,
) where {M}
    z = _lmul_mat_or_fac(d.λ, _sub_mapped(x, d.μ))
    MeasureBase.logdensity_def(d.parent, z)
end

@inline function MeasureBase.logdensity_def(d::AffinePushfwd, x)
    if x isa Real && isfinite(x) && _affine_domain_compatible(d.f, x) && _is_counting_int_1d(d.parent)
        z = _affine_1d_pullback(d.f, x)
        v = _primal_val(z)
        if isfinite(v) && abs(v) < Float64(typemax(Int) ÷ 2)
            k = round(Int, v)
            _primal_val(d.f(k)) == _primal_val(x) &&
                return logdensity_def(d.parent, _is_ad_dual(z) ? oftype(z, k) : k)
        end
    end
    z = _affine_scalar(d.f, x) ? _affine_1d_preimage(d, x) : inverse(d.f)(x)
    logdensity_def(d.parent, z)
end

# # # logdensity_def(d::AffinePushfwd{(:μ,:λ)}, x) = logdensity_def(d.parent, d.σ \ (x - d.μ))
# # @inline function logdensity_def(d::AffinePushfwd{(:μ,:σ), P, Tuple{V,M}}, x) where {P, V<:AbstractVector, M<:AbstractMatrix}
# #     z = x - d.μ
# #     σ = d.σ
# #     if σ isa Factorization
# #         ldiv!(σ, z)
# #     else
# #         ldiv!(factorize(σ), z)
# #     end
# #     sum(zⱼ -> logdensity_def(d.parent, zⱼ), z)
# # end

# # # logdensity_def(d::AffinePushfwd{(:μ,:λ)}, x) = logdensity_def(d.parent, d.λ * (x - d.μ))
# # @inline function logdensity_def(d::AffinePushfwd{(:μ,:λ), P,Tuple{V,M}}, x) where {P,V<:AbstractVector, M<:AbstractMatrix}
# #     z = x - d.μ
# #     lmul!(d.λ, z)
# #     logdensity_def(d.parent, z)
# # end

@inline _affine_inout_dims(f::AffineTransform{(:μ,),<:Tuple{AbstractArray}}) =
    (length(f.μ), length(f.μ))
@inline _affine_inout_dims(f::AffineTransform{(:σ,)}) = size(f.σ)
@inline _affine_inout_dims(f::AffineTransform{(:μ, :σ)}) = size(f.σ)
@inline _affine_inout_dims(f::AffineTransform{(:λ,)}) = (size(f.λ, 2), size(f.λ, 1))
@inline _affine_inout_dims(f::AffineTransform{(:μ, :λ)}) = (size(f.λ, 2), size(f.λ, 1))

const _StaticallySquareMat = Union{
    LinearAlgebra.AbstractTriangular,
    Diagonal,
    Symmetric,
    Hermitian,
}

@inline _check_affine_parent_dim(
    ::AffineTransform{N,<:Union{Tuple{Number},Tuple{Number,Number}}},
    parent,
) where {N} = nothing

@inline function _check_affine_parent_dim(
    f::AffineTransform{N,<:Tuple{AbstractArray,Number}},
    parent,
) where {N}
    size(f.μ) == size(parent) || throw(
        DimensionMismatch(
            "AffineTransform shift size $(size(f.μ)) does not match parent measure size $(size(parent))",
        ),
    )
    return nothing
end

function _affine_power_lebesgue_base(
    f::AffineTransform{N,T},
    parent::MeasureBase.PowerMeasure{L},
) where {
    N,
    L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}},
    T<:Union{Tuple{Number},Tuple{Number,Number},Tuple{AbstractArray,Number}},
}
    _check_affine_parent_dim(f, parent)
    return weightedmeasure(-length(parent) * logjac(f), parent)
end

function _affine_power_lebesgue_base(
    f::AffineTransform{(:μ,),<:Tuple{AbstractArray}},
    parent::MeasureBase.PowerMeasure{L},
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    size(f.μ) == size(parent) || throw(
        DimensionMismatch(
            "AffineTransform shift size $(size(f.μ)) does not match parent measure size $(size(parent))",
        ),
    )
    return weightedmeasure(-logjac(f), parent)
end

function _affine_power_lebesgue_base(
    f::AffineTransform{N,T},
    parent::MeasureBase.PowerMeasure{L},
) where {
    N,
    L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}},
    S<:_StaticallySquareMat,
    T<:Union{Tuple{S},Tuple{AbstractArray,S}},
}
    (m_out, n_in) = _affine_inout_dims(f)
    length(parent) == n_in || throw(
        DimensionMismatch(
            "AffineTransform input dimension $n_in does not match parent measure length $(length(parent))",
        ),
    )
    if N === (:μ, :σ) || N === (:μ, :λ)
        length(f.μ) == m_out || throw(
            DimensionMismatch(
                "AffineTransform shift length $(length(f.μ)) does not match output dimension $m_out",
            ),
        )
    end
    lj = logjac(f)
    isfinite(lj) || throw(
        ArgumentError("AffinePushfwd basemeasure requires full rank (got logjac = $lj)"),
    )
    return weightedmeasure(-lj, parent)
end

function _affine_power_lebesgue_base(
    f::AffineTransform{N},
    parent::MeasureBase.PowerMeasure{L},
) where {N,L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    (m_out, n_in) = _affine_inout_dims(f)
    length(parent) == n_in || throw(
        DimensionMismatch(
            "AffineTransform input dimension $n_in does not match parent measure length $(length(parent))",
        ),
    )
    if N === (:μ, :σ) || N === (:μ, :λ)
        length(f.μ) == m_out || throw(
            DimensionMismatch(
                "AffineTransform shift length $(length(f.μ)) does not match output dimension $m_out",
            ),
        )
    end
    m_out < n_in && throw(
        ArgumentError(
            "AffinePushfwd basemeasure requires an injective transform (got input dimension $n_in > output dimension $m_out)",
        ),
    )
    lj = logjac(f)
    isfinite(lj) || throw(
        ArgumentError("AffinePushfwd basemeasure requires full column/row rank (got logjac = $lj)"),
    )
    if m_out > n_in && !_is_ad_dual_type(_affine_par_eltype(f))
        r = rank(f)
        r == n_in || throw(
            ArgumentError(
                "AffinePushfwd basemeasure requires full rank $n_in (got rank $r)",
            ),
        )
    end
    return weightedmeasure(-lj, SubspaceLebesgue(paramsof(f)))
end

@inline _affine_root_logweight(
    f::AffineTransform{N,T},
    ::Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}},
) where {N,T<:Union{Tuple{Number},Tuple{Number,Number}}} = -Static.dynamic(logjac(f))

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
        Y_img = _affine_batched_fwd(f, K)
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
        Z = _affine_batched_inv(f, Y)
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
    Z_raw = _affine_batched_inv(f, Y)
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
@inline function MeasureBase.basemeasure(
    d::AffinePushfwd{N,L,T},
) where {N,L<:Lebesgue{MeasureBase.RealValues},T<:Union{Tuple{Number},Tuple{Number,Number}}}
    weightedmeasure(-logjac(d), d.parent)
end
@inline function MeasureBase.basemeasure(
    d::AffinePushfwd{N,L,T},
) where {N,L<:LebesgueBase,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    weightedmeasure(-logjac(d), d.parent)
end
@inline function MeasureBase.basemeasure(
    d::AffinePushfwd{N,P,T},
) where {
    N,
    L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}},
    P<:MeasureBase.PowerMeasure{L},
    T,
}
    _affine_power_lebesgue_base(getfield(d, :f), d.parent)
end

logjac(d::AffinePushfwd) = logjac(getfield(d, :f))

function Random.rand!(
    rng::Random.AbstractRNG,
    d::AffinePushfwd,
    x::AbstractVector{T},
) where {T}
    z = T <: AbstractFloat ? rand(MeasureBase.GenContext{T}(rng), parent(d)) : rand(rng, parent(d))
    f = getfield(d, :f)
    apply!(x, f, z)
    return x
end

# function Base.rand(rng::Random.AbstractRNG, ::Type{T}, d::AffinePushfwd) where {T}
#     f = getfield(d, :f)
#     z = rand(rng, T, parent(d))
#     apply!(x, f, z)
#     return z
# end

supportdim(nt::NamedTuple{(:μ, :σ),T}) where {T} = colsize(nt.σ)
supportdim(nt::NamedTuple{(:μ, :λ),T}) where {T} = rowsize(nt.λ)
supportdim(nt::NamedTuple{(:σ,),T}) where {T} = colsize(nt.σ)
supportdim(nt::NamedTuple{(:λ,),T}) where {T} = rowsize(nt.λ)
supportdim(nt::NamedTuple{(:μ,),T}) where {T} = size(nt.μ)

Random.rand!(d::AffinePushfwd, x::AbstractVector) = rand!(Random.default_rng(), d, x)

function Base.rand(rng::Random.AbstractRNG, ::Type{T}, d::AffinePushfwd) where {T}
    z = rand(rng, T, parent(d))
    y = getfield(d, :f)(z)
    # An atom of the parent is rounded to `T`, and only the image in `T` still shows that it's one
    (y isa T || !(z isa T)) && return y
    return _has_atoms(parent(d)) ? _convert_realtype(T, y) : y
end

@inline _has_atomic_root(m) =
    MeasureBase._atomic_draw(m) ||
    (MeasureBase._has_basemeasure(typeof(m)) &&
     MeasureBase._root_kind(rootmeasure(m)) isa MeasureBase._AtomicRoot)

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::AffinePushfwd)
    T = MeasureBase.get_precision(ctx)
    y = rand(MeasureBase.get_rng(ctx), T, d)
    return _has_atomic_root(parent(d)) ? y : _convert_realtype(T, y)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::AffinePushfwd,
    sz::MeasureBase.SizeLike,
)
    Z = MeasureBase.batched_rand_impl(ctx, parent(d), sz)
    Y = _affine_batched_fwd(getfield(d, :f), Z)
    return _has_atomic_root(parent(d)) ? Y : _convert_realtype(MeasureBase.get_precision(ctx), Y)
end

@inline _affine_scalar(::AffineTransform{N,<:Tuple{Vararg{Real}}}, x) where {N} = x isa Real
@inline _affine_scalar(::AffineTransform, x) = false

@inline _affine_domain_compatible(::AffineTransform{(:μ,),<:Tuple{Number}}, x) = x isa Number
@inline _affine_domain_compatible(::AffineTransform{(:μ, :σ),<:Tuple{Number,Number}}, x) = x isa Number
@inline _affine_domain_compatible(::AffineTransform{(:μ, :λ),<:Tuple{Number,Number}}, x) = x isa Number
@inline _affine_domain_compatible(::AffineTransform{(:σ,),<:Tuple{Number}}, x) =
    x isa Number || x isa AbstractArray
@inline _affine_domain_compatible(::AffineTransform{(:λ,),<:Tuple{Number}}, x) =
    x isa Number || x isa AbstractArray
@inline _affine_domain_compatible(f::AffineTransform{(:μ,),<:Tuple{AbstractArray}}, x::AbstractArray) =
    size(x) == size(f.μ)
@inline _affine_domain_compatible(
    f::AffineTransform{(:σ,),<:Tuple{Union{AbstractMatrix,Factorization}}},
    x::AbstractVector,
) = length(x) == size(f.σ, 1)
@inline _affine_domain_compatible(
    f::AffineTransform{(:λ,),<:Tuple{Union{AbstractMatrix,Factorization}}},
    x::AbstractVector,
) = length(x) == size(f.λ, 2)
@inline _affine_domain_compatible(
    f::AffineTransform{(:μ, :σ),<:Tuple{AbstractArray,Any}},
    x::AbstractArray,
) = size(x) == size(f.μ) && (f.σ isa Number || (x isa AbstractVector && length(x) == size(f.σ, 1)))
@inline _affine_domain_compatible(
    f::AffineTransform{(:μ, :λ),<:Tuple{AbstractArray,Any}},
    x::AbstractArray,
) = size(x) == size(f.μ) && (f.λ isa Number || (x isa AbstractVector && length(x) == size(f.λ, 2)))
@inline _affine_domain_compatible(::AffineTransform, x) = false

@inline _needs_subspace_check(f::AffineTransform{(:σ,)}) = !(f.σ isa Number) && size(f.σ, 1) != size(f.σ, 2)
@inline _needs_subspace_check(f::AffineTransform{(:μ, :σ)}) = !(f.σ isa Number) && size(f.σ, 1) != size(f.σ, 2)
@inline _needs_subspace_check(f::AffineTransform{(:λ,)}) = !(f.λ isa Number) && size(f.λ, 1) != size(f.λ, 2)
@inline _needs_subspace_check(f::AffineTransform{(:μ, :λ)}) = !(f.λ isa Number) && size(f.λ, 1) != size(f.λ, 2)
@inline _needs_subspace_check(::AffineTransform) = false

@inline function MeasureBase.insupportof(d::AffinePushfwd, x)
    _affine_domain_compatible(d.f, x) || return false
    if x isa Real && isfinite(x) && _is_counting_int_1d(d.parent)
        z1 = _primal_val(_affine_1d_pullback(d.f, x))
        isfinite(z1) && abs(z1) < Float64(typemax(Int) ÷ 2) || return false
        k = round(Int, z1)
        return _primal_val(d.f(k)) == _primal_val(x) && insupportof(d.parent, k)
    end
    _affine_scalar(d.f, x) && return insupportof(d.parent, _affine_1d_preimage(d, x))
    z = _affine_pullback(d.f, x)
    insupportof(d.parent, z) || return false
    _needs_subspace_check(d.f) && return _in_affine_image(d.f, z, x)
    return true
end

MeasureBase._symmetric_about_zero(d::AffinePushfwd{(:σ,),M,<:Tuple{Number}}) where {M} =
    MeasureBase._symmetric_about_zero(parent(d))
MeasureBase._symmetric_about_zero(d::AffinePushfwd{(:λ,),M,<:Tuple{Number}}) where {M} =
    MeasureBase._symmetric_about_zero(parent(d))
MeasureBase._symmetric_about_zero(d::AffinePushfwd{(:μ,),M,<:Tuple{Number}}) where {M} =
    iszero(d.μ) ? MeasureBase._symmetric_about_zero(parent(d)) : False()
MeasureBase._symmetric_about_zero(d::AffinePushfwd{(:μ, :σ),M,<:Tuple{Number,Number}}) where {M} =
    iszero(d.μ) ? MeasureBase._symmetric_about_zero(parent(d)) : False()
MeasureBase._symmetric_about_zero(d::AffinePushfwd{(:μ, :λ),M,<:Tuple{Number,Number}}) where {M} =
    iszero(d.μ) ? MeasureBase._symmetric_about_zero(parent(d)) : False()

@inline function Statistics.mean(d::AffinePushfwd)
    f = getfield(d, :f)
    f(mean(parent(d)))
end

@inline function Statistics.std(d::AffinePushfwd{(:μ,)})
    std(parent(d))
end

@inline function Statistics.std(
    d::AffinePushfwd{(:μ, :σ),M,<:Union{Tuple{Number,Number},Tuple{AbstractArray,Number}}},
) where {M}
    abs(d.σ) * std(parent(d))
end

@inline function Statistics.std(d::AffinePushfwd{(:σ,),M,<:Tuple{Number}}) where {M}
    abs(d.σ) * std(parent(d))
end

@inline function Statistics.std(d::AffinePushfwd{(:λ,),M,<:Tuple{Number}}) where {M}
    std(parent(d)) / abs(d.λ)
end

@inline function Statistics.std(
    d::AffinePushfwd{(:μ, :λ),M,<:Union{Tuple{Number,Number},Tuple{AbstractArray,Number}}},
) where {M}
    std(parent(d)) / abs(d.λ)
end

@inline function Statistics.var(d::AffinePushfwd{(:μ,)})
    var(parent(d))
end

@inline function Statistics.var(
    d::AffinePushfwd{(:μ, :σ),M,<:Union{Tuple{Number,Number},Tuple{AbstractArray,Number}}},
) where {M}
    d.σ^2 * var(parent(d))
end

@inline function Statistics.var(d::AffinePushfwd{(:σ,),M,<:Tuple{Number}}) where {M}
    d.σ^2 * var(parent(d))
end

@inline function Statistics.var(d::AffinePushfwd{(:λ,),M,<:Tuple{Number}}) where {M}
    var(parent(d)) / d.λ^2
end

@inline function Statistics.var(
    d::AffinePushfwd{(:μ, :λ),M,<:Union{Tuple{Number,Number},Tuple{AbstractArray,Number}}},
) where {M}
    var(parent(d)) / d.λ^2
end

function Statistics.cov(d::AffinePushfwd{(:μ,),M,<:Tuple{AbstractVector}}) where {M}
    cov(parent(d))
end

function Statistics.cov(
    d::AffinePushfwd{(:σ,),M,<:Tuple{Number}},
) where {M}
    d.σ^2 * cov(parent(d))
end

function Statistics.cov(
    d::AffinePushfwd{(:μ, :σ),M,<:Tuple{AbstractVector,Number}},
) where {M}
    d.σ^2 * cov(parent(d))
end

function Statistics.cov(
    d::AffinePushfwd{(:λ,),M,<:Tuple{Number}},
) where {M}
    cov(parent(d)) / d.λ^2
end

function Statistics.cov(
    d::AffinePushfwd{(:μ, :λ),M,<:Tuple{AbstractVector,Number}},
) where {M}
    cov(parent(d)) / d.λ^2
end

function Statistics.cov(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:Union{Tuple{AbstractMatrix},Tuple{AbstractVector,AbstractMatrix}}}
    C = cov(parent(d))
    if N === (:σ,) || N === (:μ, :σ)
        return d.σ * C * d.σ'
    else
        A = d.λ \ Matrix{eltype(C)}(I, size(d.λ, 1), size(d.λ, 1))
        return A * C * A'
    end
end

function Statistics.cov(
    d::AffinePushfwd{N,M,T},
) where {N,M,F<:Factorization,T<:Union{Tuple{F},Tuple{AbstractVector,F}}}
    C = cov(parent(d))
    if N === (:σ,) || N === (:μ, :σ)
        L = d.σ isa Cholesky ? getL(d.σ) : Matrix(d.σ)
        return L * C * L'
    else
        A = d.λ \ Matrix{eltype(C)}(I, size(d.λ, 1), size(d.λ, 1))
        return A * C * A'
    end
end

function Statistics.var(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:Union{Tuple{AbstractMatrix},Tuple{AbstractVector,AbstractMatrix},Tuple{Factorization},Tuple{AbstractVector,Factorization}}}
    diag(cov(d))
end

function Statistics.std(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:Union{Tuple{AbstractMatrix},Tuple{AbstractVector,AbstractMatrix},Tuple{Factorization},Tuple{AbstractVector,Factorization}}}
    sqrt.(var(d))
end

@inline _is_counting_int_root(::Union{CountingBase,Counting}) = true
@inline _is_counting_int_root(d::AffinePushfwd{(:μ,),M,<:Tuple{Integer}}) where {M} =
    _is_counting_int_root(parent(d))
@inline _is_counting_int_root(d::AffinePushfwd{(:σ,),M,<:Tuple{Integer}}) where {M} =
    _is_counting_int_root(parent(d))
@inline _is_counting_int_root(d::AffinePushfwd{(:μ, :σ),M,<:Tuple{Integer,Integer}}) where {M} =
    _is_counting_int_root(parent(d))
@inline _is_counting_int_root(::Any) = false
@inline _is_counting_int_1d(m) = _is_counting_int_root(rootmeasure(m))

###############################################################################
# Atoms
#
# `f` rounds, so `f \ f(c)` can miss `c`. That matters if `c` is an atom.

# An affine map moves atoms, but doesn't remove them
MeasureBase._atom_free(d::AffinePushfwd) = MeasureBase._atom_free(parent(d))

@inline _has_atoms(m) = !(MeasureBase._atom_free(rootmeasure(m)) == true)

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
    c = _snap_to_atom(parent(m), hits ∘ f, _affine_1d_pullback(f, z))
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
    z = _affine_1d_pullback(f, x)
    return _has_atoms(parent(d)) ? _snap_to_atom(parent(d), c -> _maps_to(f, c, x), z) : z
end

# The mass of `{z}`
@inline _atom_mass(m, z) = exp(MeasureBase.logdensity_rel(m, Dirac(z), z))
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

@inline _affine_1d_pullback(f::AffineTransform{(:μ,)}, x) = x - f.μ
@inline _affine_1d_pullback(f::AffineTransform{(:σ,)}, x) = f.σ \ x
@inline _affine_1d_pullback(f::AffineTransform{(:μ, :σ)}, x) = f.σ \ (x - f.μ)
@inline _affine_1d_pullback(f::AffineTransform{(:λ,)}, x) = f.λ * x
@inline _affine_1d_pullback(f::AffineTransform{(:μ, :λ)}, x) = f.λ * (x - f.μ)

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
    up = _affine_1d_pos_scale(d)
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
    p_d, up = parent(d), _affine_1d_pos_scale(d)
    z = _affine_1d_pullback(getfield(d, :f), x)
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

for N_af in ((:μ,), (:σ,), (:μ, :σ), (:λ,), (:μ, :λ))
    @eval @inline MeasureBase.smf(d::AffinePushfwd{$N_af}, x) = _affine_1d_smf(d, x)
end

###############################################################################
# csmf / logsmf / logcsmf / invcsmf / invlogsmf / invlogcsmf (atom-free 1D parents)

@inline function _affine_1d_csmf(d::AffinePushfwd, x)
    p_d = parent(d)
    MeasureBase._atom_free(MeasureBase.rootmeasure(p_d)) == true || return MeasureBase.NoSMF()
    z = _affine_1d_pullback(getfield(d, :f), x)
    c = MeasureBase.csmf(p_d, z)
    c isa MeasureBase.NoSMF && return c
    return _affine_1d_pos_scale(d) ? c : smf(p_d, z)
end

@inline function _affine_1d_logsmf(d::AffinePushfwd, x)
    p_d = parent(d)
    MeasureBase._atom_free(MeasureBase.rootmeasure(p_d)) == true || return MeasureBase.NoSMF()
    z = _affine_1d_pullback(getfield(d, :f), x)
    return _affine_1d_pos_scale(d) ? MeasureBase.logsmf(p_d, z) : MeasureBase.logcsmf(p_d, z)
end

@inline function _affine_1d_logcsmf(d::AffinePushfwd, x)
    p_d = parent(d)
    MeasureBase._atom_free(MeasureBase.rootmeasure(p_d)) == true || return MeasureBase.NoSMF()
    z = _affine_1d_pullback(getfield(d, :f), x)
    return _affine_1d_pos_scale(d) ? MeasureBase.logcsmf(p_d, z) : MeasureBase.logsmf(p_d, z)
end

@inline function _affine_1d_invcsmf(d::AffinePushfwd, q)
    p_d = parent(d)
    MeasureBase._atom_free(MeasureBase.rootmeasure(p_d)) == true || return MeasureBase.NoSMFInverse()
    ci = MeasureBase.invcsmf(p_d, q)
    ci isa MeasureBase.NoSMFInverse && return ci
    f = getfield(d, :f)
    return _affine_1d_pos_scale(d) ? _apply_or_noinv(f, ci) :
           _apply_or_noinv(f, invsmf(p_d, q))
end

@inline function _affine_1d_invlogsmf(d::AffinePushfwd, lp)
    p_d = parent(d)
    MeasureBase._atom_free(MeasureBase.rootmeasure(p_d)) == true || return MeasureBase.NoSMFInverse()
    f = getfield(d, :f)
    return _affine_1d_pos_scale(d) ? _apply_or_noinv(f, MeasureBase.invlogsmf(p_d, lp)) :
           _apply_or_noinv(f, MeasureBase.invlogcsmf(p_d, lp))
end

@inline function _affine_1d_invlogcsmf(d::AffinePushfwd, lq)
    p_d = parent(d)
    MeasureBase._atom_free(MeasureBase.rootmeasure(p_d)) == true || return MeasureBase.NoSMFInverse()
    f = getfield(d, :f)
    return _affine_1d_pos_scale(d) ? _apply_or_noinv(f, MeasureBase.invlogcsmf(p_d, lq)) :
           _apply_or_noinv(f, MeasureBase.invlogsmf(p_d, lq))
end

for N_af in ((:μ,), (:σ,), (:μ, :σ), (:λ,), (:μ, :λ))
    @eval begin
        @inline MeasureBase.csmf(d::AffinePushfwd{$N_af,M,T}, x) where {M,T<:Union{Tuple{Number},Tuple{Number,Number}}} =
            _affine_1d_csmf(d, x)
        @inline MeasureBase.logsmf(d::AffinePushfwd{$N_af,M,T}, x) where {M,T<:Union{Tuple{Number},Tuple{Number,Number}}} =
            _affine_1d_logsmf(d, x)
        @inline MeasureBase.logcsmf(d::AffinePushfwd{$N_af,M,T}, x) where {M,T<:Union{Tuple{Number},Tuple{Number,Number}}} =
            _affine_1d_logcsmf(d, x)
        @inline MeasureBase.invcsmf(d::AffinePushfwd{$N_af,M,T}, q) where {M,T<:Union{Tuple{Number},Tuple{Number,Number}}} =
            _affine_1d_invcsmf(d, q)
        @inline MeasureBase.invlogsmf(d::AffinePushfwd{$N_af,M,T}, lp) where {M,T<:Union{Tuple{Number},Tuple{Number,Number}}} =
            _affine_1d_invlogsmf(d, lp)
        @inline MeasureBase.invlogcsmf(d::AffinePushfwd{$N_af,M,T}, lq) where {M,T<:Union{Tuple{Number},Tuple{Number,Number}}} =
            _affine_1d_invlogcsmf(d, lq)
    end
end

###############################################################################
# invsmf

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:μ,)}, p)
    _apply_or_noinv(getfield(d, :f), invsmf(parent(d), p))
end

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:μ, :σ)}, p)
    d.σ > 0 ? _apply_or_noinv(getfield(d, :f), invsmf(parent(d), p)) : _neg_scale_invsmf(d, p)
end

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:σ,)}, p)
    d.σ > 0 ? _apply_or_noinv(getfield(d, :f), invsmf(parent(d), p)) : _neg_scale_invsmf(d, p)
end

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:λ,)}, p)
    d.λ > 0 ? _apply_or_noinv(getfield(d, :f), invsmf(parent(d), p)) : _neg_scale_invsmf(d, p)
end

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:μ, :λ)}, p)
    d.λ > 0 ? _apply_or_noinv(getfield(d, :f), invsmf(parent(d), p)) : _neg_scale_invsmf(d, p)
end

@inline _affine_1d_pos_scale(::AffinePushfwd{(:μ,)}) = true
@inline _affine_1d_pos_scale(d::AffinePushfwd{(:σ,)}) = d.σ > 0
@inline _affine_1d_pos_scale(d::AffinePushfwd{(:μ, :σ)}) = d.σ > 0
@inline _affine_1d_pos_scale(d::AffinePushfwd{(:λ,)}) = d.λ > 0
@inline _affine_1d_pos_scale(d::AffinePushfwd{(:μ, :λ)}) = d.λ > 0

function MeasureBase.invsmf(
    d::AffinePushfwd{N,M,T},
    a::Real,
    Δp::Real,
) where {N,M,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    p_d = parent(d)
    f = getfield(d, :f)
    if _affine_1d_pos_scale(d)
        return _apply_or_noinv(f, invsmf(p_d, _affine_1d_pullback(f, a), Δp))
    end
    if !_is_counting_int_1d(p_d)
        return _apply_or_noinv(f, invsmf(p_d, _affine_1d_pullback(f, a), -Δp))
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
