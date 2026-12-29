export NormalInvChiSq
import MeasureBase
using MeasureTheory
using KeywordCalls

using SpecialFunctions: loggamma

# @parameterized NormalInvChiSq(μ, σ², κ, ν)

struct NormalInvChiSq{N,T} <: ParameterizedMeasure{N}
    par::NamedTuple{N,T}
    function (NormalInvChiSq{N,T}(nt::NamedTuple{N,T}) where {N,T<:Tuple})
        # @assert nt.σ² > 0
        # @assert nt.κ > 0
        # @assert nt.ν > 0
        new{N,T}(nt)
    end
end

function NormalInvChiSq(μ, σ², κ, ν)
    NormalInvChiSq(NamedTuple{(:μ, :σ², :κ, :ν)}((μ, σ², κ, ν)))
end

@kwstruct NormalInvChiSq(μ, σ², κ, ν)

MeasureBase.massof(::NormalInvChiSq) = static(1.0)

function Base.rand(
    ::ConstantRNG,
    ::Type{T},
    ::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
) where {T<:Real}
    (; μ = zero(T), σ = one(T))
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::NormalInvChiSq)
    T = MeasureBase.get_precision(ctx)
    MeasureBase.convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, d))
end

function MeasureBase.insupportof(
    d::NormalInvChiSq,
    x::NamedTuple{(:μ, :σ),Tuple{M,S}},
) where {M<:Real,S<:Real}
    isfinite(x.μ) && _ispos_real(x.σ)
end
MeasureBase.insupportof(::NormalInvChiSq, ::Any) = false

# See Gelman et al BDA 2nd edition, section 3.3
function MeasureBase.logdensity_def(
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    x::NamedTuple{(:μ, :σ)},
)
    (μ₀, σ²₀, κ₀, ν₀) = paramsof(d)

    (μ, σ) = x
    _σ = _pos(σ)
    σ² = _σ^2

    logdensityof(ScaledInvChiSq(ν₀, σ²₀), σ²) +
    logtwo +
    log(_σ) +
    logdensityof(Normal((μ = μ₀, σ² = σ² / κ₀)), μ)
end

function MeasureBase.batched_logdensityof_impl(
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
    X::NamedTuple{(:μ, :σ)},
)
    broadcast((μ, σ) -> logdensityof(d, (; μ, σ)), X.μ, X.σ)
end

function MeasureBase.basemeasure(::NormalInvChiSq)
    productmeasure((μ = LebesgueBase(), σ = LebesgueBase()))
end

# See Gelman et al BDA 2nd edition, section 3.3
function Base.rand(
    rng::AbstractRNG,
    ::Type{T},
    d::NormalInvChiSq{(:μ, :σ², :κ, :ν)},
) where {T}
    (μ₀, σ²₀, κ₀, ν₀) = paramsof(d)

    σ² = rand(rng, T, ScaledInvChiSq(ν₀, σ²₀))
    σ = sqrt(σ²)
    # TODO: See about avoiding the sqrt here.
    μ = rand(rng, T, Normal(μ₀, σ / sqrt(κ₀)))
    return (; μ, σ)
end

function MeasureBase.mbind(::Type{Normal}, dist::NormalInvChiSq{(:μ, :σ², :κ, :ν)})
    (μ, σ², κ, ν) = paramsof(dist)
    σ = sqrt(σ² * (1 + inv(κ)))
    return StudentT(ν, μ, σ)
end

function MeasureBase.pushfwd(::Type{Normal}, dist::NormalInvChiSq{(:μ, :σ², :κ, :ν)})
    return MeasureBase.mbind(Normal, dist)
end
