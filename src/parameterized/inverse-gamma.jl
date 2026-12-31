
# InverseGamma distribution

export InverseGamma

@parameterized InverseGamma(k, σ) <: ScalarFamily

@doc """
    InverseGamma()
    InverseGamma(k)
    InverseGamma(k, σ)
    InverseGamma(; kwargs...)

Inverse-gamma distribution on `(0, ∞)` (`1 / X ~ Gamma(k = k, λ = σ)`) supporting:

- `InverseGamma()`: standard `InverseGamma(k = 1, σ = 1)`
- `InverseGamma(k)` / `InverseGamma(k = k)`: shape `k > 0`, unit scale `σ = 1`
- `InverseGamma(k, σ)` / `InverseGamma(k = k, σ = σ)`: shape `k > 0` and scale `σ > 0`
  (mean `σ / (k - 1)` for `k > 1`, log-density `k * log(σ) - loggamma(k) - (k + 1) * log(x) - σ / x`)
- `InverseGamma(k = k, λ = λ)`: shape `k > 0` and inverse-scale `λ = 1/σ > 0`
- `InverseGamma(k = k, logσ = logσ)` and `InverseGamma(k = k, logλ = logλ)`
- `InverseGamma(μ = μ, ϕ = ϕ)`: mean `μ > 0` and squared CV `ϕ = Var(X) / μ² > 0`
  (`k = 2 + 1/ϕ`, `σ = μ * (1 + 1/ϕ)`)
- Legacy `InverseGamma(shape = ...)` / `InverseGamma(shape = ..., σ = ...)`

Keyword aliases: `α` / `alpha` → `k`, `scale` / `β` / `beta` / `θ` / `theta` → `σ`, `rate` → `λ`.
""" InverseGamma

@kwstruct InverseGamma()
@kwstruct InverseGamma(k)
@kwstruct InverseGamma(k, σ)
@kwstruct InverseGamma(k, λ)
@kwstruct InverseGamma(k, logσ)
@kwstruct InverseGamma(k, logλ)
@kwstruct InverseGamma(μ, ϕ)

# Backwards-compatible `shape` parameterizations
@kwstruct InverseGamma(shape)
@kwstruct InverseGamma(shape, σ)

@kwalias InverseGamma [
    α     => k
    alpha => k
    scale => σ
    β     => σ
    beta  => σ
    θ     => σ
    theta => σ
    rate  => λ
]

InverseGamma(k) = InverseGamma((k = k,))

MeasureBase.massof(::InverseGamma) = static(1.0)
MeasureBase.insupportof(::InverseGamma, x) = _ispos_real(x)

# Every parameterization is a shape and a scale. With mean μ and squared coefficient of variation ϕ, they're
# k = 2 + 1/ϕ and σ = μ (1 + 1/ϕ).
@inline shapeof(::InverseGamma{()}) = 1
@inline shapeof(d::InverseGamma) = _to_numtype(d, d.k)
@inline shapeof(d::Union{InverseGamma{(:shape,)},InverseGamma{(:shape, :σ)}}) = _to_numtype(d, d.shape)
@inline shapeof(d::InverseGamma{(:μ, :ϕ)}) = 2 + inv(d.ϕ)
@inline scaleof(d::InverseGamma{(:μ, :ϕ)}) = Scale(d.μ * (1 + inv(d.ϕ)))
valid_params(d::InverseGamma) = _ispos_real(shapeof(d)) && valid_scale(scaleof(d))

MeasureBase.basemeasure(::InverseGamma{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::InverseGamma) =
    weightedmeasure(-loggamma(shapeof(d)) - logscale(scaleof(d)), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::InverseGamma, x)
    y, logy = unscaled_with_log(scaleof(d), x)
    return -(shapeof(d) + 1) * logy - inv(y)
end

function Statistics.mean(d::InverseGamma)
    T = _numtype(d)
    k = T(shapeof(d))
    return k > 1 ? T(scaled(scaleof(d), inv(k - 1))) : T(Inf)
end
Statistics.mean(d::InverseGamma{(:μ, :ϕ)}) = float(d.μ)
Statistics.var(d::InverseGamma) = std(d)^2
function Statistics.std(d::InverseGamma)
    T = _numtype(d)
    k = T(shapeof(d))
    return k > 2 ? T(scaled(scaleof(d), inv((k - 1) * sqrt(k - 2)))) : T(Inf)
end
Statistics.std(d::InverseGamma{(:μ, :ϕ)}) = d.μ * sqrt(d.ϕ)

MeasureBase.preferred_stdmeasure(::Type{<:InverseGamma}) = StdLogistic
support_ends(::InverseGamma) = (0, Inf)
cdfrule(d::InverseGamma) = ReversedImageOf(Gamma(shapeof(d)))
cdfrule(::InverseGamma{()}) = ReversedImageOf(StdExponential())
@inline tosource(d::InverseGamma, x) = inv(unscaled(scaleof(d), max(x, zero(x))))
@inline fromsource(d::InverseGamma, z) = scaled(scaleof(d), inv(z))
