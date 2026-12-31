# NegativeBinomial distribution

export NegativeBinomial

@parameterized NegativeBinomial(r, p) <: ScalarFamily

@doc """
    NegativeBinomial(r)
    NegativeBinomial(r, p)
    NegativeBinomial(; kwargs...)

Negative binomial count distribution on `{0, 1, 2, ...}` with dispersion /
stopping parameter `r > 0`, supporting:

- `NegativeBinomial(r)`: defaults to `p = 0.5`
- `(r, p)`: count probability `p ∈ [0, 1)` with mean `r * p / (1 - p)`
  (note: `Distributions.NegativeBinomial(r, 1 - p)` uses `1 - p`)
- `(r, logitp)`: log-odds `logitp = log(p / (1 - p))`, mean `r * exp(logitp)`
- `(r, λ)`: Poisson-overdispersed mean `λ ≥ 0` and variance `λ + λ² / r`
  (converging to `Poisson(λ)` as `r → ∞`)
- `(r, logλ)`: log-mean `logλ ∈ ℝ` with mean `exp(logλ)`
""" NegativeBinomial

MeasureBase.massof(::NegativeBinomial) = static(1.0)
MeasureBase.insupportof(::NegativeBinomial, x) = _isnonneg_int(x)

@inline MeasureBase.basemeasure(d::NegativeBinomial) = weightedmeasure(_mul_logp(d.r, logcoprob(probof(d))), CountingBase())

MeasureBase.testvalue(::Type{T}, ::NegativeBinomial) where {T} = 0

@kwstruct NegativeBinomial(r, p)
@kwstruct NegativeBinomial(r, logitp)
@kwstruct NegativeBinomial(r, λ)
@kwstruct NegativeBinomial(r, logλ)

NegativeBinomial(n) = NegativeBinomial(n, 0.5)

@inline probof(d::NegativeBinomial{(:r, :λ)}) = Odds(d.λ / d.r)
@inline probof(d::NegativeBinomial{(:r, :logλ)}) = LogOdds(d.logλ - log(d.r))
with_prob(::Type{NegativeBinomial}, r, ::FairCoin) = NegativeBinomial(r)
with_prob(::Type{NegativeBinomial}, r, s::Prob) = NegativeBinomial((r = r, p = s.p))
with_prob(::Type{NegativeBinomial}, r, s::LogOdds) = NegativeBinomial((r = r, logitp = s.logitp))
with_prob(::Type{NegativeBinomial}, r, s::Probit) = NegativeBinomial((r = r, logitp = logprob(s) - logcoprob(s)))
with_prob(::Type{NegativeBinomial}, r, s::Odds) = NegativeBinomial((r = r, λ = r * s.odds))

valid_params(d::NegativeBinomial) = _ispos_real(d.r) && (s = probof(d); valid_prob(s) && coprob(s) > 0)

@inline function MeasureBase.logdensity_def(d::NegativeBinomial, y)
    r, s = d.r, probof(d)
    _y = _nonneg(y)
    ℓ = -log(_y + r) - logbeta(r, _succ(_y)) + _mul_logp(_y, logprob(s))
    return convert(_numtype(d, y), ℓ)
end

function MeasureBase.rand_impl(ctx::GenContext, d::NegativeBinomial)
    _check_params(d)
    return _rand_negbinom(get_rng(ctx), d.r, odds(probof(d)))
end

Statistics.mean(d::NegativeBinomial) = _to_numtype(d, d.r * odds(probof(d)))
Statistics.mean(d::NegativeBinomial{(:r, :λ)}) = float(d.λ)
Statistics.mean(d::NegativeBinomial{(:r, :logλ)}) = exp(d.logλ)
Statistics.var(d::NegativeBinomial) = mean(d) * (1 + odds(probof(d)))
Statistics.std(d::NegativeBinomial) = sqrt(var(d))
@inline skew_step(d::NegativeBinomial) = 1 + 2 * odds(probof(d))

# A gamma variate with shape `r` is below a multiple of an independent one with shape `k + 1`
support_ends(::NegativeBinomial) = (0, Inf)
cdfrule(::NegativeBinomial) = IntegerTails()
@inline tails(d::NegativeBinomial, k) = _incbeta_tails(_negbinom_beta(d, k)...)
@inline logtails(d::NegativeBinomial, k) = _incbeta_logtails(_negbinom_beta(d, k)...)
@inline _negbinom_beta(d, k) = (s = probof(d); (d.r, float(k) + 1, coprob(s), prob(s)))
