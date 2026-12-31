# Weibull distribution

export Weibull

@parameterized Weibull(k, σ) <: ScalarFamily

@doc """
    Weibull()
    Weibull(k)
    Weibull(k, σ)
    Weibull(; kwargs...)

Weibull distribution on `(0, ∞)` with shape `k > 0` (default `1`, recovering
`Exponential()`) and scale `σ > 0` (`λ = 1/σ`, `logσ`, `logλ`, default `σ = 1`),
having survival function `exp(-(x / σ)^k)`.
Keyword aliases: `shape` / `α` / `alpha` → `k`, `scale` → `σ`, `rate` → `λ`.
""" Weibull

@kwalias Weibull [
    shape => k
    α     => k
    alpha => k
    scale => σ
    rate  => λ
]

@kwstruct Weibull()
@kwstruct Weibull(k)
@kwstruct Weibull(k, σ)
@kwstruct Weibull(k, λ)
@kwstruct Weibull(k, logσ)
@kwstruct Weibull(k, logλ)

Weibull(k) = Weibull((k = k,))

MeasureBase.massof(::Weibull) = static(1.0)
MeasureBase.insupportof(::Weibull, x) = _ispos_real(x)

@inline shapeof(::Weibull{()}) = 1
@inline shapeof(d::Weibull) = d.k
valid_params(d::Weibull) = _ispos_real(shapeof(d)) && valid_scale(scaleof(d))

MeasureBase.basemeasure(::Weibull{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::Weibull) =
    weightedmeasure(log(shapeof(d)) - logscale(scaleof(d)), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::Weibull, x)
    k = shapeof(d)
    _, logy = unscaled_with_log(scaleof(d), x)
    return (k - 1) * logy - exp(k * logy)
end

# E[(X / σ)^m] = Γ(1 + m / k)
function Statistics.mean(d::Weibull)
    t = inv(_numtype(d)(shapeof(d)))
    return scaled(scaleof(d), SpecialFunctions.gamma(1 + t))
end
Statistics.var(d::Weibull) = std(d)^2
function Statistics.std(d::Weibull)
    t = inv(_numtype(d)(shapeof(d)))
    return mean(d) * sqrt(expm1(_loggamma_curvature(1 + t, t)))
end

MeasureBase.preferred_stdmeasure(::Type{<:Weibull}) = StdExponential
support_ends(::Weibull) = (0, Inf)
cdfrule(::Weibull) = ImageOf(StdExponential())
@inline tosource(d::Weibull, x) = unscaled(scaleof(d), max(x, zero(x)))^shapeof(d)
@inline fromsource(d::Weibull, z) = scaled(scaleof(d), exp(log(z) / shapeof(d)))
@inline logtosource(d::Weibull, x) = shapeof(d) * log(unscaled(scaleof(d), max(x, zero(x))))
@inline fromlogsource(d::Weibull, lz) = scaled(scaleof(d), exp(lz / shapeof(d)))
