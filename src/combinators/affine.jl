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

struct OrthoLebesgue{N,T} <: AbstractMeasure
    par::NamedTuple{N,T}

    function OrthoLebesgue(nt::NamedTuple)
        nt_norm = _normalize_affine_par(nt)
        new{keys(nt_norm),typeof(values(nt_norm))}(nt_norm)
    end
end

Base.:(==)(a::OrthoLebesgue, b::OrthoLebesgue) = getfield(a, :par) == getfield(b, :par)
function Base.isequal(a::OrthoLebesgue, b::OrthoLebesgue)
    isequal(getfield(a, :par), getfield(b, :par))
end

MeasureBase.paramsof(d::OrthoLebesgue) = getfield(d, :par)

Base.getproperty(d::OrthoLebesgue, s::Symbol) = getproperty(paramsof(d), s)
Base.propertynames(d::OrthoLebesgue) = propertynames(paramsof(d))

MeasureBase.mspace_ndims(::Type{<:OrthoLebesgue}) = 1
MeasureBase.mspace_flatsize(d::OrthoLebesgue) = size(testvalue(d))
MeasureBase.mspace_elsize(d::OrthoLebesgue) = MeasureBase.mspace_flatsize(d)
MeasureBase.getdof(d::OrthoLebesgue) = rank(AffineTransform(paramsof(d)))
MeasureBase.massof(::OrthoLebesgue) = static(Inf)
MeasureBase.basemeasure_depth(::OrthoLebesgue) = static(0)

MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:μ, :σ)}) where {T} = MeasureBase.convert_realtype(T, d.μ)
MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:μ, :λ)}) where {T} = MeasureBase.convert_realtype(T, d.μ)
MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:μ,)}) where {T} = MeasureBase.convert_realtype(T, d.μ)

MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:σ,)}) where {T} = zeros(T, size(d.σ, 1))
MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:λ,)}) where {T} = zeros(T, size(d.λ, 2))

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
    scale = max(one(T), T(norm(x)), T(_affine_shift_norm(f)))
    rtol = sqrt(eps(T))
    return isapprox(y, x; rtol = rtol, atol = rtol * scale)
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

function MeasureBase.insupportof(d::OrthoLebesgue, x)
    f = AffineTransform(paramsof(d))
    _affine_domain_compatible(f, x) || return false
    z = _affine_pullback(f, x)
    return _in_affine_image(f, z, x)
end

MeasureBase.basemeasure(d::OrthoLebesgue) = d

MeasureBase.logdensity_def(::OrthoLebesgue, x) = static(0.0)

function _same_affine_subspace(a::OrthoLebesgue, b::OrthoLebesgue)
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

function MeasureBase.logdensity_rel_def(a::OrthoLebesgue, b::OrthoLebesgue, x)
    _same_affine_subspace(a, b) && return static(0.0)
    throw(
        ArgumentError(
            "OrthoLebesgue measures live on distinct affine subspaces and are mutually singular",
        ),
    )
end

function MeasureBase.logdensity_rel_def(
    a::OrthoLebesgue,
    b::MeasureBase.PowerMeasure{L},
    x,
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    if size(testvalue(a)) == size(b) && getdof(a) == length(b)
        return static(0.0)
    end
    throw(
        ArgumentError(
            "OrthoLebesgue subspace of dimension $(getdof(a)) is mutually singular with $(length(b))-dimensional Lebesgue measure",
        ),
    )
end

function MeasureBase.logdensity_rel_def(
    a::MeasureBase.PowerMeasure{L},
    b::OrthoLebesgue,
    x,
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    if size(a) == size(testvalue(b)) && length(a) == getdof(b)
        return static(0.0)
    end
    throw(
        ArgumentError(
            "$(length(a))-dimensional Lebesgue measure is mutually singular with OrthoLebesgue subspace of dimension $(getdof(b))",
        ),
    )
end

struct AffinePushfwd{N,M,T} <: MeasureBase.AbstractPushforward
    f::AffineTransform{N,T}
    parent::M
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
    z = MeasureBase.transport_to_std(S, parent(d), inverse(getfield(d, :f))(y))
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

@inline function MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{N,M,T}},
) where {N,M,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    MeasureBase.mspace_ndims(M)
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

@inline function MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{N,M,T}},
) where {N,M,T<:_AffineVecParTuple}
    1
end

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
    MeasureBase.unsafe_logdensityof(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:σ,),M,<:Tuple{Number}},
    x::AbstractArray,
) where {M}
    z = d.σ \ x
    MeasureBase.unsafe_logdensityof(d.parent, z)
end

@inline function MeasureBase.logdensity_def(d::AffinePushfwd{(:λ,)}, x::AbstractArray)
    z = _lmul_mat_or_fac(d.λ, x)
    MeasureBase.unsafe_logdensityof(d.parent, z)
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
    MeasureBase.unsafe_logdensityof(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:μ, :σ),M,<:Tuple{AbstractArray,Union{AbstractMatrix,Factorization}}},
    x::AbstractArray,
) where {M}
    z = solve(d.σ, _sub_mapped(x, d.μ))
    MeasureBase.unsafe_logdensityof(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:μ, :σ),M,<:Tuple{AbstractArray,Number}},
    x::AbstractArray,
) where {M}
    z = d.σ \ _sub_mapped(x, d.μ)
    MeasureBase.unsafe_logdensityof(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:μ, :λ),M,<:Tuple{AbstractArray,Any}},
    x::AbstractArray,
) where {M}
    z = _lmul_mat_or_fac(d.λ, _sub_mapped(x, d.μ))
    MeasureBase.unsafe_logdensityof(d.parent, z)
end

@inline function MeasureBase.logdensity_def(d::AffinePushfwd, x)
    if x isa Real && !_is_ad_dual(x) && isfinite(x) && _affine_domain_compatible(d.f, x) && _is_counting_int_1d(d.parent)
        z = _affine_1d_pullback(d.f, x)
        if isfinite(z) && abs(z) < Float64(typemax(Int) ÷ 2)
            k = round(Int, z)
            d.f(k) == x && return logdensity_def(d.parent, k)
        end
    end
    z = inverse(d.f)(x)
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
    return weightedmeasure(-lj, OrthoLebesgue(paramsof(f)))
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
    f = getfield(d, :f)
    return f(z)
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::AffinePushfwd)
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, d))
end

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
    if x isa Real && !_is_ad_dual(x) && isfinite(x) && _is_counting_int_1d(d.parent)
        z1 = _affine_1d_pullback(d.f, x)
        isfinite(z1) && abs(z1) < Float64(typemax(Int) ÷ 2) || return false
        k = round(Int, z1)
        return d.f(k) == x && insupportof(d.parent, k)
    end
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

@inline _apply_or_noinv(f, z::MeasureBase.NoSMFInverse) = z
@inline _apply_or_noinv(f, z) = f(z)

@inline _flip_smf(parent_d, p::MeasureBase.NoSMF) = p
@inline function _flip_smf(parent_d, p)
    m = dynamic(massof(parent_d))
    m isa Real && isfinite(m) ? m - p : one(p) - p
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

function _neg_scale_smf(d::AffinePushfwd, x)
    f = getfield(d, :f)
    p_d = parent(d)
    z = _affine_1d_pullback(f, x)
    if _is_counting_int_1d(p_d) && !_is_ad_dual(x)
        s0 = smf(p_d, 0)
        s0 isa MeasureBase.NoSMF && return s0
        T = float(typeof(s0))
        isnan(x) && return T(NaN)
        if !isfinite(z)
            return z < zero(z) ? T(_flip_smf(p_d, zero(T))) : zero(T)
        end
        k = ceil(Int, z)
        while f(k - 1) ≤ x
            k -= 1
        end
        while !(f(k) ≤ x)
            k += 1
        end
        return _tail_smf(p_d, k - 1)
    end
    return _tail_smf(p_d, z)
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

@inline function MeasureBase.smf(d::AffinePushfwd{(:μ,)}, x)
    f = getfield(d, :f)
    smf(parent(d), _affine_1d_pullback(f, x))
end

@inline function MeasureBase.smf(d::AffinePushfwd{(:μ, :σ)}, x)
    f = getfield(d, :f)
    d.σ > 0 ? smf(parent(d), _affine_1d_pullback(f, x)) : _neg_scale_smf(d, x)
end

@inline function MeasureBase.smf(d::AffinePushfwd{(:σ,)}, x)
    f = getfield(d, :f)
    d.σ > 0 ? smf(parent(d), _affine_1d_pullback(f, x)) : _neg_scale_smf(d, x)
end

@inline function MeasureBase.smf(d::AffinePushfwd{(:λ,)}, x)
    f = getfield(d, :f)
    d.λ > 0 ? smf(parent(d), _affine_1d_pullback(f, x)) : _neg_scale_smf(d, x)
end

@inline function MeasureBase.smf(d::AffinePushfwd{(:μ, :λ)}, x)
    f = getfield(d, :f)
    d.λ > 0 ? smf(parent(d), _affine_1d_pullback(f, x)) : _neg_scale_smf(d, x)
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
