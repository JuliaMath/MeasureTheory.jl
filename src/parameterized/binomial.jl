# Binomial distribution

export Binomial
@parameterized Binomial(n, p) <: ScalarFamily

@doc """
    Binomial()
    Binomial(n)
    Binomial(n, p)
    Binomial(; kwargs...)

Binomial distribution over `{0, 1, ..., n}` with `n` trials and parameterizations:

- `Binomial()`: `n = 1, p = 0.5`
- `Binomial(n)`: `n` trials with `p = 0.5`
- `(n, p)`: success probability `p ∈ [0, 1]`
- `(n, logitp)`: logit link `p = logistic(logitp)`
- `(n, probitp)`: probit link `p = Φ(probitp)`
""" Binomial

MeasureBase.massof(::Binomial) = static(1.0)
MeasureBase.basemeasure(d::Binomial) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::Binomial) where {T} = 0
MeasureBase.testvalue(::Type{T}, d::Binomial{(:n, :p)}) where {T} = d.p == 1 ? _to_int(d.n) : 0

@kwstruct Binomial()
@kwstruct Binomial(n, p)
@kwstruct Binomial(n, logitp)
@kwstruct Binomial(n, probitp)

Binomial(n) = Binomial(n, 0.5)

@inline _trials(::Binomial{()}) = 1
@inline _trials(d::Binomial) = Static.dynamic(d.n)

with_prob(::Type{Binomial}, n, ::FairCoin) = Binomial(n)
with_prob(::Type{Binomial}, n, s::Prob) = Binomial((n = n, p = s.p))
with_prob(::Type{Binomial}, n, s::LogOdds) = Binomial((n = n, logitp = s.logitp))
with_prob(::Type{Binomial}, n, s::Probit) = Binomial((n = n, probitp = s.probitp))

valid_params(d::Binomial) = _isnonneg_int(_trials(d)) && valid_prob(probof(d))
@inline MeasureBase.insupportof(d::Binomial, x) = _isnonneg_int(x) && x ≤ _trials(d)

@inline MeasureBase.logdensity_def(d::Binomial{()}, y) = convert(_numtype(d, y), -logtwo)
const _BINOMIAL_DIRECT_LIMIT = 4096
@inline function MeasureBase.logdensity_def(d::Binomial, y)
    n, s = _trials(d), probof(d)
    _y = _clamp_count(y, n)
    if n > _BINOMIAL_DIRECT_LIMIT
        # Near the mode the logarithm of the binomial coefficient and
        # the log likelihood can cancel to nearly machine precision.
        p, q = prob(s), coprob(s)
        if _primal_val(p) > 0 && _primal_val(q) > 0
            return convert(_numtype(d, y), _log_binomial_counts(float(_y), float(n - _y), p, q))
        end
    end
    ℓ = _logchoose(n, _y) + _mul_logp(_y, logprob(s)) + _mul_logp(n - _y, logcoprob(s))
    return convert(_numtype(d, y), ℓ)
end

function MeasureBase.rand_impl(ctx::GenContext, d::Binomial)
    _check_params(d)
    return _rand_binomial(get_rng(ctx), _trials(d), prob(probof(d)))
end

Statistics.mean(d::Binomial) = _to_numtype(d, _trials(d) * prob(probof(d)))
Statistics.var(d::Binomial) = (s = probof(d); _to_numtype(d, _trials(d) * prob(s) * coprob(s)))
Statistics.std(d::Binomial) = sqrt(var(d))
@inline skew_step(d::Binomial) = (s = probof(d); coprob(s) - prob(s))

# The number of successes is at most `k` if the (k + 1)-th smallest of `n` uniform variates is above `p`
support_ends(d::Binomial) = (0, _to_int(_trials(d)))
cdfrule(::Binomial) = IntegerTails()
@inline tails(d::Binomial, k) = _incbeta_tails(_binomial_beta(d, k)...)
@inline logtails(d::Binomial, k) = _incbeta_logtails(_binomial_beta(d, k)...)
@inline _binomial_beta(d, k) = (s = probof(d); (float(_trials(d) - k), float(k) + 1, coprob(s), prob(s)))
