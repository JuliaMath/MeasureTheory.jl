
# Gamma distribution

export Gamma

@parameterized Gamma(k, σ) <: ScalarFamily

@doc """
    Gamma()
    Gamma(k)
    Gamma(k, σ)
    Gamma(; kwargs...)

Gamma distribution on `(0, ∞)` supporting seven parameterizations:

- `Gamma()`: standard `Gamma(k = 1, σ = 1)` (equivalent to `Exponential()`)
- `Gamma(k)` / `Gamma(k = k)`: shape `k > 0`, unit scale (`σ = 1`)
- `Gamma(k, σ)` / `Gamma(k = k, σ = σ)`: shape `k > 0` and scale `σ > 0` (mean `k * σ`)
- `Gamma(k = k, λ = λ)`: shape `k > 0` and rate `λ = 1/σ > 0` (mean `k / λ`)
- `Gamma(k = k, logσ = logσ)`: shape `k > 0` and log-scale `logσ ∈ ℝ`
- `Gamma(k = k, logλ = logλ)`: shape `k > 0` and log-rate `logλ ∈ ℝ`
- `Gamma(μ = μ, ϕ = ϕ)`: GLM mean `μ > 0` and dispersion `ϕ = 1/k > 0`
  (variance `ϕ * μ²`)

Keyword aliases: `shape` / `α` / `alpha` → `k`, `scale` / `θ` / `theta` → `σ`, `rate` → `λ`.
There's no `β`, because it's a rate in some books and a scale in others.

Conjugate prior for [`PoissonSuffStat`](@ref), [`BetaAlphaSuffStat`](@ref),
[`BetaBetaSuffStat`](@ref), and [`StickBreakingSuffStat`](@ref) via `gamma_prior | stat`.
""" Gamma

@kwalias Gamma [
    shape => k
    α     => k
    alpha => k
    scale => σ
    θ     => σ
    theta => σ
    rate  => λ
]

function _unknown_params_hint(::Type{Gamma}, names)
    (:β in names || :beta in names) || return ""
    return " In some books β is a rate and in others a scale, so use λ for a rate or σ for a scale."
end

@kwstruct Gamma()
@kwstruct Gamma(k)
@kwstruct Gamma(k, σ)
@kwstruct Gamma(k, λ)
@kwstruct Gamma(k, logσ)
@kwstruct Gamma(k, logλ)
@kwstruct Gamma(μ, ϕ)

Gamma(k) = Gamma((k = k,))

MeasureBase.massof(::Gamma) = static(1.0)
MeasureBase.insupportof(::Gamma, x) = _ispos_real(x)
MeasureBase.proxy(::Gamma{()}) = Exponential()

# Every parameterization is a shape and a scale
@inline shapeof(::Gamma{()}) = 1
@inline shapeof(d::Gamma) = d.k
@inline shapeof(d::Gamma{(:μ, :ϕ)}) = inv(d.ϕ)
@inline scaleof(d::Gamma{(:μ, :ϕ)}) = Scale(d.μ * d.ϕ)
valid_params(d::Gamma) = _ispos_real(shapeof(d)) && valid_scale(scaleof(d))

MeasureBase.basemeasure(::Gamma{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::Gamma) =
    weightedmeasure(-loggamma(shapeof(d)) - logscale(scaleof(d)), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::Gamma, x)
    y, logy = unscaled_with_log(scaleof(d), x)
    return (shapeof(d) - 1) * logy - y
end

# In a GLM, the dispersion is often the same for all observations. So here the weight doesn't depend on `μ`, and it's
# static if `ϕ` is.
@inline MeasureBase.basemeasure(d::Gamma{(:μ, :ϕ)}) = weightedmeasure(_dispersion_logweight(d.ϕ), LebesgueBase())
@inline _dispersion_logweight(ϕ) = -inv(ϕ) * log(ϕ) - loggamma(inv(ϕ))
@inline _dispersion_logweight(::StaticFloat64{ϕ}) where {ϕ} = static(_dispersion_logweight(ϕ))

@inline function MeasureBase.logdensity_def(d::Gamma{(:μ, :ϕ)}, x)
    r, logr = unscaled_with_log(Scale(d.μ), x)
    return inv(d.ϕ) * (logr - r) - log(_pos(x))
end

Statistics.mean(d::Gamma) = float(scaled(scaleof(d), shapeof(d)))
Statistics.mean(d::Gamma{(:μ, :ϕ)}) = float(d.μ)
Statistics.var(d::Gamma) = float(scalesquared(scaleof(d)) * shapeof(d))
Statistics.std(d::Gamma) = scaled(scaleof(d), sqrt(shapeof(d)))

MeasureBase.preferred_stdmeasure(::Type{<:Gamma}) = StdLogistic
support_ends(::Gamma) = (0, Inf)
cdfrule(::Gamma{()}) = ImageOf(StdExponential())
cdfrule(d::Gamma) = ImageOf(Gamma(shapeof(d)))
@inline tosource(d::Gamma, x) = unscaled(scaleof(d), max(x, zero(x)))
@inline fromsource(d::Gamma, z) = scaled(scaleof(d), z)

cdfrule(::Gamma{(:k,)}) = FromTails()
@inline tails(d::Gamma{(:k,)}, x) = _mt_gamma_cdf_pair(d.k, x)
@inline fromtails(d::Gamma{(:k,)}, p, q) = _gamma_fromtails(d.k, p, q)
@inline function logtails(d::Gamma{(:k,)}, x)
    F, S = tails(d, x)
    _is_tiny(F) && return (_log_gamma_lower(d.k, x), log1p(-F))
    _is_tiny(S) && return (log1p(-S), _log_gamma_upper(d.k, x))
    return _logs_of_tails(F, S)
end

function MeasureBase.rand_impl(ctx::GenContext, d::Gamma{(:k,)})
    T = get_precision(ctx)
    _check_params(d)
    return _into_support(d, _rand_gamma(get_rng(ctx), T, d.k))
end
