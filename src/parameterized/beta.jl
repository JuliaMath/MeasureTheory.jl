# Beta distribution

export Beta

import StatsFuns

@parameterized Beta(α, β) <: ScalarFamily

@doc """
    Beta()
    Beta(α = α)
    Beta(β = β)
    Beta(α, β)
    Beta(μ = μ, ν = ν)
    Beta(logitμ = logitμ, ν = ν)

Beta distribution on `[0, 1]` with compile-time specializations for unit
parameters and mean/sample-size parameterizations:

- `Beta()`: uniform `Beta(1, 1)` on `[0, 1]`
- `Beta(α = α)`: unit power-law `Beta(α, 1)` (`α > 0`) with density `α x^(α - 1)`,
  closed-form CDF `x^α`, single-exponential sampling, `StdUniform` transport, and
  `Gamma` conjugate sufficient statistics ([`BetaAlphaSuffStat`](@ref))
- `Beta(β = β)`: `Beta(1, β)` (`β > 0`) with density `β (1 - x)^(β - 1)`,
  closed-form CCDF `(1 - x)^β`, single-exponential sampling, `StdUniform` transport,
  and `Gamma` conjugate sufficient statistics ([`BetaBetaSuffStat`](@ref))
- `Beta(α, β)`: general two-parameter Beta distribution (`α > 0, β > 0`) with density
  `x^(α - 1) (1 - x)^(β - 1) / B(α, β)`
- `Beta(μ = μ, ν = ν)`: mean `μ ∈ (0, 1)` and concentration / pseudo-count `ν > 0`
  (`α = μ ν`, `β = (1 - μ) ν`)
- `Beta(logitμ = logitμ, ν = ν)`: log-odds mean `logitμ ∈ ℝ` and concentration `ν > 0`

Keyword aliases: `a` / `alpha` → `α`, `b` / `beta` → `β`, `df` / `nu` / `κ` / `kappa` → `ν`.
""" Beta

@kwstruct Beta()
@kwstruct Beta(α)
@kwstruct Beta(β)
@kwstruct Beta(α, β)
@kwstruct Beta(μ, ν)
@kwstruct Beta(logitμ, ν)

@kwalias Beta [
    a     => α
    alpha => α
    b     => β
    beta  => β
    df    => ν
    nu    => ν
    κ     => ν
    kappa => ν
]

@inline _beta_ab(d::Beta{(:α,)}) = (d.α, one(d.α))
@inline _beta_ab(d::Beta{(:β,)}) = (one(d.β), d.β)
@inline _beta_ab(d::Beta{(:α, :β)}) = map(_numtype(d), (d.α, d.β))
@inline _beta_ab(d::Beta{(:μ, :ν)}) = (d.μ * d.ν, (one(d.μ) - d.μ) * d.ν)
@inline _beta_ab(d::Beta{(:logitμ, :ν)}) = (logistic(d.logitμ) * d.ν, logistic(-d.logitμ) * d.ν)

MeasureBase.massof(::Beta) = static(1.0)
MeasureBase.insupportof(::Beta, x) = in𝕀(x)
MeasureBase.insupportof(::Beta) = in𝕀

valid_params(d::Beta) = _both(_ispos_real, _beta_ab(d))
support_ends(::Beta) = (0, 1)

# Beta() is Uniform()
MeasureBase.proxy(::Beta{()}) = Uniform()
@delegate Beta{()}
@inline _beta_ab(::Beta{()}) = (1.0, 1.0)

###############################################################################
# With one parameter, X = exp(-Z / α) or X = 1 - exp(-Z / β) for a standard exponential Z

@inline MeasureBase.basemeasure(d::Beta{(:α,)}) = weightedmeasure(log(d.α), LebesgueBase())
@inline MeasureBase.logdensity_def(d::Beta{(:α,)}, x) = _xlogy(d.α - 1, _unit(x))
cdfrule(::Beta{(:α,)}) = ReversedImageOf(StdExponential())
@inline tosource(d::Beta{(:α,)}, x) = -float(d.α) * log(clamp(x, zero(x), one(x)))
@inline fromsource(d::Beta{(:α,)}, z) = exp(-z / d.α)

@inline MeasureBase.basemeasure(d::Beta{(:β,)}) = weightedmeasure(log(d.β), LebesgueBase())
@inline MeasureBase.logdensity_def(d::Beta{(:β,)}, x) = _xlog1py(d.β - 1, -_unit(x))
cdfrule(::Beta{(:β,)}) = ImageOf(StdExponential())
@inline tosource(d::Beta{(:β,)}, x) = -float(d.β) * log1p(-clamp(x, zero(x), one(x)))
@inline fromsource(d::Beta{(:β,)}, z) = -expm1(-z / d.β)

MeasureBase.preferred_stdmeasure(::Type{<:Union{Beta{()},Beta{(:α,)},Beta{(:β,)}}}) = StdUniform

###############################################################################
# Two parameters

@inline function MeasureBase.basemeasure(d::Beta)
    (α, β) = _beta_ab(d)
    return weightedmeasure(-logbeta(α, β), LebesgueBase())
end

# The same, without the cancellation if `α` or `β` is tiny
@inline function MeasureBase.basemeasure(d::Beta{(:logitμ, :ν)})
    (α, β) = _beta_ab(d)
    ν = d.ν
    ℓ = log(ν) - _log1pexp(-d.logitμ) - _log1pexp(d.logitμ) + loggamma(ν + 1) - loggamma(α + 1) - loggamma(β + 1)
    return weightedmeasure(ℓ, LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::Beta, x)
    (α, β) = _beta_ab(d)
    _x = _unit(x)
    return _xlogy(α - 1, _x) + _xlog1py(β - 1, -_x)
end

function MeasureBase.rand_impl(ctx::GenContext, d::Beta)
    T = get_precision(ctx)
    _check_params(d)
    return _rand_beta_open(get_rng(ctx), T, _beta_ab(d)...)
end

# The proportions and 1/(α + β + 1), even when α + β overflows.
@inline function _beta_shares(α, β)
    a, b = promote(float(α), float(β))
    s = a + b
    unit = one(s)
    if isinf(s) && isfinite(a) && isfinite(b)
        a, b, unit = a / 2, b / 2, unit / 2
        s = a + b
    end
    return a / s, b / s, unit / (s + unit)
end
Statistics.mean(d::Beta) = first(_beta_shares(_beta_ab(d)...))
Statistics.mean(d::Beta{(:μ, :ν)}) = float(d.μ)
Statistics.mean(d::Beta{(:logitμ, :ν)}) = logistic(d.logitμ)
function Statistics.var(d::Beta)
    p, q, fraction = _beta_shares(_beta_ab(d)...)
    return p * q * fraction
end
Statistics.std(d::Beta) = sqrt(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:Beta}) = StdLogistic
cdfrule(::Beta) = FromTails()
@inline tails(d::Beta, x) = _incbeta_tails(_beta_ab(d)..., x, one(x) - x)
@inline logtails(d::Beta, x) = _incbeta_logtails(_beta_ab(d)..., x, one(x) - x)
@inline fromtails(d::Beta, p, q) = first(_incbeta_fromtails(_beta_ab(d)..., p, q))
