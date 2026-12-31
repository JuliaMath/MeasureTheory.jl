# VonMises circular distribution on [μ - π, μ + π]

export VonMises

@parameterized VonMises(μ, κ) <: ScalarFamily

@doc """
    VonMises()
    VonMises(κ)
    VonMises(μ, κ)
    VonMises(; kwargs...)

Von Mises circular distribution on `[μ - π, μ + π]` with mean direction `μ ∈ ℝ`
(default `0`) and concentration `κ ≥ 0` (default `0`, uniform on `[-π, π]`),
with density `exp(κ cos(x - μ)) / (2π I₀(κ))`.
Keyword aliases: `location` / `mu` → `μ`, `kappa` → `κ`.
""" VonMises

@kwstruct VonMises()
@kwstruct VonMises(κ)
@kwstruct VonMises(μ, κ)

VonMises(κ) = VonMises((κ = κ,))

@kwalias VonMises [
    location => μ
    mu       => μ
    kappa    => κ
]

@inline _vonmises_mk(::VonMises{()}) = (0.0, 0.0)
@inline _vonmises_mk(d::VonMises{(:κ,)}) = (zero(float(d.κ)), float(d.κ))
@inline _vonmises_mk(d::VonMises{(:μ, :κ)}) = (d.μ, float(d.κ))

MeasureBase.massof(::VonMises) = static(1.0)
MeasureBase.testvalue(::Type{T}, d::VonMises) where {T} = _convert_realtype(T, first(_vonmises_mk(d)))
valid_params(d::VonMises) = ((μ, κ) = _vonmises_mk(d); _isfinite_real(μ) && _isnonneg_real(κ))
support_ends(d::VonMises) = (μ = first(_vonmises_mk(d)); (μ - π, μ + π))

@inline function MeasureBase.insupportof(d::VonMises, x)
    x isa Real && valid_params(d) || return false
    μ = first(_vonmises_mk(d))
    x isa Integer && μ isa Integer && return abs(_centered(x, μ)) ≤ π
    lo, hi = support_ends(d)
    return lo ≤ x ≤ hi
end

# The normalizing constant is in the base measure, so that a power needs it once
@inline function MeasureBase.basemeasure(d::VonMises)
    κ = _nonneg(last(_vonmises_mk(d)))
    return weightedmeasure(-log2π - _log_besseli0x(κ), LebesgueBase())
end
MeasureBase.basemeasure(::VonMises{()}) = weightedmeasure(static(-float(log2π)), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::VonMises, x)
    μ, κ = _vonmises_mk(d)
    # This is `κ (cos(x - μ) - 1)` without cancellation
    return -2 * _nonneg(κ) * sin(_finite(_centered(x, μ)) / 2)^2
end
MeasureBase.logdensity_def(::VonMises{()}, x) = zero(float(x))

###############################################################################
# The Bessel functions `I₀` and `I₁`
#
# SpecialFunctions.besselix is many times slower, and an error for a large argument. The coefficients have the precision
# of Float64.

# I₀(κ) = Σ (κ²/4)^k / (k!)² and I₁(κ) = κ/2 Σ (κ²/4)^k / (k! (k+1)!), with enough terms for κ < 30
const _BESSELI0_SERIES = ntuple(k -> Float64(1 // big(factorial(big(k - 1)))^2), Val(45))
const _BESSELI1_SERIES = ntuple(k -> Float64(1 // (factorial(big(k - 1)) * factorial(big(k)))), Val(45))
# √(2πκ) exp(-κ) I₀(κ) ~ Σ ((2k - 1)!!)² / (k! 8^k) κ^-k, with enough terms for κ ≥ 30
const _BESSELI0_ASYMPTOTIC =
    ntuple(k -> Float64(prod(((2j - 1)^2 // big(8j) for j in 1:(k - 1)); init = big(1) // 1)), Val(20))
const _BESSELI0_ASYMPTOTIC_DERIVATIVE = ntuple(k -> k * _BESSELI0_ASYMPTOTIC[k + 1], Val(19))

"`log(exp(-κ) I₀(κ))`"
@inline function _log_besseli0x(κ::Real)
    κ < 30 && return oftype(float(κ), log(evalpoly(κ^2 / 4, _BESSELI0_SERIES)) - κ)
    return oftype(float(κ), log(evalpoly(inv(κ), _BESSELI0_ASYMPTOTIC)) - (log2π + log(κ)) / 2)
end

"`1 - I₁(κ) / I₀(κ)`, which is minus the derivative of [`_log_besseli0x`](@ref)"
function _circular_variance(κ::Real)
    if κ < 30
        z = κ^2 / 4
        ratio = κ / 2 * evalpoly(z, _BESSELI1_SERIES) / evalpoly(z, _BESSELI0_SERIES)
        return oftype(float(κ), 1 - ratio)
    end
    t = inv(κ)
    return oftype(float(κ), t / 2 + t^2 * evalpoly(t, _BESSELI0_ASYMPTOTIC_DERIVATIVE) / evalpoly(t, _BESSELI0_ASYMPTOTIC))
end

# The mean direction, and the circular variance
Statistics.mean(d::VonMises) = float(first(_vonmises_mk(d)))
Statistics.var(d::VonMises) = _circular_variance(last(_vonmises_mk(d)))

###############################################################################
# Draws, with rejection from a wrapped Cauchy distribution (Best & Fisher 1979)

"`r` is the same for all draws from `d`"
struct VonMisesSampler{D<:VonMises}
    d::D
    κ::Float64
    r::Float64
end

function sampler(d::VonMises, n)
    _check_params(d)
    κ = Float64(_primal_val(last(_vonmises_mk(d))))
    τ = 1 + hypot(1, 2κ)
    ρ = (τ - sqrt(2τ)) / 2κ
    return VonMisesSampler(d, κ, (1 + ρ^2) / 2ρ)
end

MeasureBase.rand_impl(ctx::GenContext, d::VonMises) = rand_impl(ctx, sampler(d, 1))

function MeasureBase.rand_impl(ctx::GenContext, s::VonMisesSampler)
    μ = Float64(_primal_val(first(_vonmises_mk(s.d))))
    return _between_support_ends(s.d, convert(get_precision(ctx), μ + _rand_vonmises_angle(get_rng(ctx), s.κ, s.r)))
end

function _rand_vonmises_angle(rng::AbstractRNG, κ, r)
    # At these ends, `r` isn't accurate, but the distribution is uniform or normal up to rounding
    κ ≤ 1e-6 && return (2 * rand(rng) - 1) * π
    κ > 1e7 && return randn(rng) / sqrt(κ)
    while true
        z = cospi(rand(rng))
        f = (1 + r * z) / (r + z)
        c = κ * (r - f)
        u = rand(rng)
        if c * (2 - c) > u || log(c / u) + 1 ≥ c
            θ = acos(clamp(f, -1, 1))
            return rand(rng, Bool) ? θ : -θ
        end
    end
end
_rand_vonmises_angle(::ConstantRNG, κ, r) = 0.0
