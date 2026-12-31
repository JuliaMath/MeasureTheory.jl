# Logistic distribution

export Logistic, HalfLogistic

@parameterized Logistic(μ, σ) <: ScalarFamily

@doc """
    Logistic()
    Logistic(μ, σ)
    Logistic(; kwargs...)

Logistic distribution on `ℝ` with location `μ` (default `0`) and scale `σ > 0`
(or inverse-scale `λ = 1/σ > 0`, default `σ = 1`), having CDF `logistic((x - μ) / σ)`.
Keyword aliases: `location` / `mean` / `mu` → `μ`, `scale` / `sigma` → `σ`, `rate` → `λ`.
""" Logistic

@kwstruct Logistic()
@kwstruct Logistic(μ)
@kwstruct Logistic(σ)
@kwstruct Logistic(μ, σ)
@kwstruct Logistic(λ)
@kwstruct Logistic(μ, λ)

@kwalias Logistic [
    location => μ
    mean     => μ
    mu       => μ
    scale    => σ
    sigma    => σ
    rate     => λ
]

MeasureBase.preferred_stdmeasure(::Type{<:Logistic}) = StdLogistic

const AffineLogistic = Union{(Logistic{N} for N in AFFINEPARS)...}
MeasureBase.proxy(d::AffineLogistic) = affine(paramsof(d), Logistic())
@delegate AffineLogistic

MeasureBase.massof(::Logistic{()}) = static(1.0)
MeasureBase.insupportof(::Logistic, x) = _isfinite_real(x)
MeasureBase.insupportof(::Logistic) = _isfinite_real
MeasureBase._symmetric_about_zero(::Logistic{()}) = True()
MeasureBase.basemeasure(::Logistic{()}) = LebesgueBase()

@inline function MeasureBase.logdensity_def(::Logistic{()}, x)
    a = abs(float(x))
    return -a - 2 * _log1pexp(-a)
end

standard_moments(::Logistic) = (0, π^2 / 3, π / sqrt(3))
standard_folded_mean(::Logistic) = 2 * logtwo

cdfrule(::Logistic{()}) = ImageOf(StdLogistic())
@inline tosource(::Logistic{()}, x) = x
@inline fromsource(::Logistic{()}, z) = z

@half Logistic
HalfLogistic(σ) = HalfLogistic((σ = σ,))

@doc """
    HalfLogistic()
    HalfLogistic(σ)
    HalfLogistic(; kwargs...)

Half-logistic distribution on `[0, ∞)` constructed as `Half(Logistic(...))`.
""" HalfLogistic
