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

struct AffineTransform{N,T}
    par::NamedTuple{N,T}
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

@inline InverseFunctions.inverse(f::AffineTransform{(:μ, :σ)}) = AffineTransform((μ = -(f.σ \ f.μ), λ = f.σ))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ, :λ)}) = AffineTransform((μ = -f.λ * f.μ, σ = f.λ))
@inline InverseFunctions.inverse(f::AffineTransform{(:σ,)}) = AffineTransform((λ = f.σ,))
@inline InverseFunctions.inverse(f::AffineTransform{(:λ,)}) = AffineTransform((σ = f.λ,))
@inline InverseFunctions.inverse(f::AffineTransform{(:μ,)}) = AffineTransform((μ = -f.μ,))

# `size(f) == (m,n)` means `f : ℝⁿ → ℝᵐ`  
Base.size(f::AffineTransform{(:μ, :σ)}) = size(f.σ)
Base.size(f::AffineTransform{(:μ, :λ)}) = size(f.λ)
Base.size(f::AffineTransform{(:σ,)}) = size(f.σ)
Base.size(f::AffineTransform{(:λ,)}) = size(f.λ)

LinearAlgebra.rank(f::AffineTransform{(:μ,)}) = length(f.μ)
LinearAlgebra.rank(f::AffineTransform{(:σ,)}) = rank(f.σ)
LinearAlgebra.rank(f::AffineTransform{(:λ,)}) = rank(f.λ)
LinearAlgebra.rank(f::AffineTransform{(:μ, :σ)}) = rank(f.σ)
LinearAlgebra.rank(f::AffineTransform{(:μ, :λ)}) = rank(f.λ)

function Base.size(f::AffineTransform{(:μ,)})
    (n,) = size(f.μ)
    return (n, n)
end

Base.size(f::AffineTransform, n::Int) = @inbounds size(f)[n]

(f::AffineTransform{(:μ,)})(x) = x + f.μ
(f::AffineTransform{(:σ,)})(x) = f.σ * x
(f::AffineTransform{(:λ,)})(x) = f.λ \ x
(f::AffineTransform{(:μ, :σ)})(x) = f.σ * x + f.μ
(f::AffineTransform{(:μ, :λ)})(x) = f.λ \ x + f.μ

rowsize(x) = ()
rowsize(x::AbstractArray) = (size(x, 1),)

function rowsize(f::AffineTransform)
    size_f = size(f)

    size_f isa Tuple{} && return 0
    return first(size_f)
end

colsize(x) = ()
colsize(x::AbstractArray) = (size(x, 2),)

function colsize(f::AffineTransform)
    size_f = size(f)

    size_f isa NTuple{2} && return last(size_f)
    return 0
end

@inline function apply!(x, f::AffineTransform{(:μ,)}, z)
    x .= z .+ f.μ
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

logjac(x::Number) = log(abs(x))

# TODO: `log` doesn't work for the multivariate case, we need the log absolute determinant
logjac(f::AffineTransform{(:μ, :σ)}) = logjac(f.σ)
logjac(f::AffineTransform{(:μ, :λ)}) = -logjac(f.λ)
logjac(f::AffineTransform{(:σ,)}) = logjac(f.σ)
logjac(f::AffineTransform{(:λ,)}) = -logjac(f.λ)
logjac(f::AffineTransform{(:μ,)}) = static(0.0)

###############################################################################

struct OrthoLebesgue{N,T} <: PrimitiveMeasure
    par::NamedTuple{N,T}

    OrthoLebesgue(nt::NamedTuple{N,T}) where {N,T} = new{N,T}(nt)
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

MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:μ, :σ)}) where {T} = MeasureBase.convert_realtype(T, d.μ)
MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:μ, :λ)}) where {T} = MeasureBase.convert_realtype(T, d.μ)
MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:μ,)}) where {T} = MeasureBase.convert_realtype(T, d.μ)

MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:σ,)}) where {T} = zeros(T, size(d.σ, 1))
MeasureBase.testvalue(::Type{T}, d::OrthoLebesgue{(:λ,)}) where {T} = zeros(T, size(d.λ, 2))

function MeasureBase.insupportof(d::OrthoLebesgue, x)
    f = AffineTransform(paramsof(d))
    finv = inverse(f)
    z = finv(x)
    f(z) ≈ x
end

MeasureBase.basemeasure(d::OrthoLebesgue) = d

MeasureBase.logdensity_def(::OrthoLebesgue, x) = static(0.0)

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
        return map(_ -> oftype(float(eltype(z)), NaN), z)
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

@inline function MeasureBase.mspace_ndims(
    ::Type{<:AffinePushfwd{N,M,T}},
) where {N,M,T<:Union{Tuple{AbstractArray},Tuple{AbstractArray,AbstractArray}}}
    1
end

@inline function MeasureBase.mspace_flatsize(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:Union{Tuple{AbstractArray},Tuple{AbstractArray,AbstractArray}}}
    size(d)
end

@inline function MeasureBase.mspace_elsize(
    d::AffinePushfwd{N,M,T},
) where {N,M,T<:Union{Tuple{AbstractArray},Tuple{AbstractArray,AbstractArray}}}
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
    z = d.λ * x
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
    d::AffinePushfwd{(:μ, :σ),M,<:Tuple{AbstractArray,Any}},
    x::AbstractArray,
) where {M}
    z = d.σ \ _sub_mapped(x, d.μ)
    MeasureBase.unsafe_logdensityof(d.parent, z)
end

@inline function MeasureBase.logdensity_def(
    d::AffinePushfwd{(:μ, :λ),M,<:Tuple{AbstractArray,Any}},
    x::AbstractArray,
) where {M}
    z = d.λ * _sub_mapped(x, d.μ)
    MeasureBase.unsafe_logdensityof(d.parent, z)
end

@inline function MeasureBase.logdensity_def(d::AffinePushfwd, x)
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

@inline function MeasureBase.basemeasure(d::AffinePushfwd{N,M,Tuple{A}}) where {N,M,A<:AbstractArray}
    weightedmeasure(-logjac(d), OrthoLebesgue(paramsof(getfield(d, :f))))
end

@inline function MeasureBase.basemeasure(
    d::AffinePushfwd{N,M,Tuple{A1,A2}},
) where {N,M,A1<:AbstractArray,A2<:AbstractArray}
    weightedmeasure(-logjac(d), OrthoLebesgue(paramsof(getfield(d, :f))))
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
    T<:Union{Tuple{Number},Tuple{Number,Number},Tuple{AbstractArray,Number}},
}
    weightedmeasure(-length(d.parent) * logjac(d), d.parent)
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

@inline _affine_domain_compatible(f::AffineTransform{N,T}, x::Number) where {N,T<:Union{Tuple{Number},Tuple{Number,Number}}} = true
@inline _affine_domain_compatible(f::AffineTransform{N,T}, x) where {N,T<:Union{Tuple{Number},Tuple{Number,Number}}} = x isa AbstractArray
@inline _affine_domain_compatible(f::AffineTransform{(:μ,)}, x::AbstractVector) = length(x) == length(f.μ)
@inline _affine_domain_compatible(f::AffineTransform{(:σ,)}, x::AbstractVector) =
    f.σ isa Number || length(x) == size(f.σ, 1)
@inline _affine_domain_compatible(f::AffineTransform{(:λ,)}, x::AbstractVector) =
    f.λ isa Number || length(x) == size(f.λ, 2)
@inline _affine_domain_compatible(f::AffineTransform{(:μ, :σ)}, x::AbstractVector) =
    length(x) == length(f.μ) && (f.σ isa Number || length(x) == size(f.σ, 1))
@inline _affine_domain_compatible(f::AffineTransform{(:μ, :λ)}, x::AbstractVector) =
    length(x) == length(f.μ) && (f.λ isa Number || length(x) == size(f.λ, 2))
@inline _affine_domain_compatible(::AffineTransform, x) = false

@inline function MeasureBase.insupportof(d::AffinePushfwd, x)
    _affine_domain_compatible(d.f, x) || return false
    insupportof(d.parent, inverse(d.f)(x))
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

@inline function Statistics.std(d::AffinePushfwd{(:μ, :σ),M,<:Tuple{Number,Number}}) where {M}
    abs(d.σ) * std(parent(d))
end

@inline function Statistics.std(d::AffinePushfwd{(:σ,),M,<:Tuple{Number}}) where {M}
    abs(d.σ) * std(parent(d))
end

@inline function Statistics.std(d::AffinePushfwd{(:λ,),M,<:Tuple{Number}}) where {M}
    std(parent(d)) / abs(d.λ)
end

@inline function Statistics.std(d::AffinePushfwd{(:μ, :λ),M,<:Tuple{Number,Number}}) where {M}
    std(parent(d)) / abs(d.λ)
end

@inline function Statistics.var(d::AffinePushfwd{(:μ,)})
    var(parent(d))
end

@inline function Statistics.var(d::AffinePushfwd{(:μ, :σ),M,<:Tuple{Number,Number}}) where {M}
    d.σ^2 * var(parent(d))
end

@inline function Statistics.var(d::AffinePushfwd{(:σ,),M,<:Tuple{Number}}) where {M}
    d.σ^2 * var(parent(d))
end

@inline function Statistics.var(d::AffinePushfwd{(:λ,),M,<:Tuple{Number}}) where {M}
    var(parent(d)) / d.λ^2
end

@inline function Statistics.var(d::AffinePushfwd{(:μ, :λ),M,<:Tuple{Number,Number}}) where {M}
    var(parent(d)) / d.λ^2
end

function Statistics.cov(d::AffinePushfwd{(:μ,),M,<:Tuple{AbstractVector}}) where {M}
    cov(parent(d))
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

@inline function _flip_smf(parent_d, p)
    m = dynamic(massof(parent_d))
    m isa Real && isfinite(m) ? m - p : one(p) - p
end

###############################################################################
# smf

@inline function MeasureBase.smf(d::AffinePushfwd{(:μ,)}, x)
    f = getfield(d, :f)
    smf(parent(d), inverse(f)(x))
end

@inline function MeasureBase.smf(d::AffinePushfwd{(:μ, :σ)}, x)
    f = getfield(d, :f)
    p = smf(parent(d), inverse(f)(x))
    d.σ > 0 ? p : _flip_smf(parent(d), p)
end

@inline function MeasureBase.smf(d::AffinePushfwd{(:σ,)}, x)
    f = getfield(d, :f)
    p = smf(parent(d), inverse(f)(x))
    d.σ > 0 ? p : _flip_smf(parent(d), p)
end

@inline function MeasureBase.smf(d::AffinePushfwd{(:λ,)}, x)
    f = getfield(d, :f)
    p = smf(parent(d), inverse(f)(x))
    d.λ > 0 ? p : _flip_smf(parent(d), p)
end

@inline function MeasureBase.smf(d::AffinePushfwd{(:μ, :λ)}, x)
    f = getfield(d, :f)
    p = smf(parent(d), inverse(f)(x))
    d.λ > 0 ? p : _flip_smf(parent(d), p)
end

###############################################################################
# invsmf

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:μ,)}, p)
    f = getfield(d, :f)
    f(invsmf(parent(d), p))
end

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:μ, :σ)}, p)
    p = d.σ > 0 ? p : _flip_smf(parent(d), p)
    f = getfield(d, :f)
    f(invsmf(parent(d), p))
end

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:σ,)}, p)
    p = d.σ > 0 ? p : _flip_smf(parent(d), p)
    f = getfield(d, :f)
    f(invsmf(parent(d), p))
end

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:λ,)}, p)
    p = d.λ > 0 ? p : _flip_smf(parent(d), p)
    f = getfield(d, :f)
    f(invsmf(parent(d), p))
end

@inline function MeasureBase.invsmf(d::AffinePushfwd{(:μ, :λ)}, p)
    p = d.λ > 0 ? p : _flip_smf(parent(d), p)
    f = getfield(d, :f)
    f(invsmf(parent(d), p))
end
