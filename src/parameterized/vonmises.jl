# VonMises circular distribution on [μ - π, μ + π]

export VonMises

@parameterized VonMises(μ, κ)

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
@inline _vonmises_mk(d::VonMises{(:κ,)}) = (zero(float(d.κ)), d.κ)
@inline _vonmises_mk(d::VonMises{(:μ, :κ)}) = (d.μ, d.κ)

# _besselix_order is Dual-overloaded on 2nd arg in MeasureTheoryForwardDiffExt (supports nested Duals / hessian)
@inline _log_besselix0(κ::Real) = log(_besselix_order(0, κ))

MeasureBase.mspace_flatsize(::Type{<:VonMises}) = ()
MeasureBase.mspace_elsize(::VonMises) = ()
MeasureBase.massof(::VonMises) = static(1.0)

@inline function MeasureBase.insupportof(d::VonMises, x)
    (μ, κ) = _vonmises_mk(d)
    return x isa Real && isfinite(x) && _isfinite_real(μ) && _isnonneg_real(κ) &&
           (μ - π ≤ x ≤ μ + π)
end

@inline MeasureBase.basemeasure(::VonMises{()}) =
    weightedmeasure(static(-float(log2π)), LebesgueBase())

@inline function MeasureBase.basemeasure(d::VonMises)
    (_, κ) = _vonmises_mk(d)
    weightedmeasure(-static(float(log2π)) - _log_besselix0(_nonneg(κ)), LebesgueBase())
end

@inline MeasureBase.logdensity_def(::VonMises{()}, x::Real) =
    (isnan(x) || isinf(x)) ? oftype(float(x), -Inf) : zero(float(x))
@inline MeasureBase.logdensity_def(::VonMises{()}, x) = zero(x)

@inline function MeasureBase.logdensity_def(d::VonMises, x::Real)
    (μ, κ) = _vonmises_mk(d)
    (isnan(x) || isinf(x)) && return oftype(float(μ * κ * x), -Inf)
    _x = _finite(x)
    # cos(x - μ) - 1 === -2 * sin((x - μ) / 2)^2 avoids cancellation near x ≈ μ at huge κ!
    return -2 * _nonneg(κ) * sin((_x - _finite(μ)) / 2)^2
end
@inline function MeasureBase.logdensity_def(d::VonMises, x)
    (μ, κ) = _vonmises_mk(d)
    return -2 * κ * sin((x - μ) / 2)^2
end

@inline function _clamp_vonmises_support(::Type{FT}, μ64::Float64, y64::Float64) where {FT<:AbstractFloat}
    y = convert(FT, y64)
    Float64(y) < μ64 - π && (y = nextfloat(y))
    Float64(y) > μ64 + π && (y = prevfloat(y))
    return y
end

# Best & Fisher (1979) wrapped-Cauchy rejection sampler in Float64 + Gaussian fallback for κ > 1e7
function Base.rand(rng::AbstractRNG, ::Type{T}, d::VonMises) where {T}
    (μ, κ) = _vonmises_mk(d)
    FT = T <: AbstractFloat ? T : Float64
    (_isfinite_real(μ) && _isnonneg_real(κ)) ||
        throw(DomainError((μ, κ), "VonMises requires finite μ and finite κ >= 0"))
    μ64 = Float64(_primal_val(μ))
    κ64 = Float64(_primal_val(κ))
    rng isa ConstantRNG && return _clamp_vonmises_support(FT, μ64, μ64)
    if κ64 <= 1e-6
        angle = (2.0 * rand(rng, Float64) - 1.0) * π
        return _clamp_vonmises_support(FT, μ64, μ64 + angle)
    elseif κ64 > 1e7
        angle = clamp(randn(rng, Float64) / sqrt(κ64), -π, π)
        return _clamp_vonmises_support(FT, μ64, μ64 + angle)
    end
    τ = 1.0 + hypot(1.0, 2.0 * κ64)
    ρ = (τ - sqrt(2.0 * τ)) / (2.0 * κ64)
    r = (1.0 + ρ^2) / (2.0 * ρ)
    while true
        u1 = rand(rng, Float64)
        z = cospi(u1)
        f = (1.0 + r * z) / (r + z)
        c = κ64 * (r - f)
        u2 = rand(rng, Float64)
        if c * (2.0 - c) - u2 > 0.0 || (c > 0.0 && log(c / u2) + 1.0 - c >= 0.0)
            u3 = rand(rng, Float64)
            θ = acos(clamp(f, -1.0, 1.0))
            angle = u3 < 0.5 ? -θ : θ
            return _clamp_vonmises_support(FT, μ64, μ64 + angle)
        end
    end
end

function MeasureBase.testvalue(::Type{T}, d::VonMises) where {T}
    (μ, _) = _vonmises_mk(d)
    return _convert_realtype(T, μ)
end

# Circular mean direction μ; circular variance 1 - I_1(κ) / I_0(κ)
Statistics.mean(d::VonMises) = float(first(_vonmises_mk(d)))
function Statistics.var(d::VonMises)
    (_, κ) = _vonmises_mk(d)
    iszero(_primal_val(κ)) && return one(float(κ))
    return one(float(κ)) - _besselix_order(1, κ) / _besselix_order(0, κ)
end
