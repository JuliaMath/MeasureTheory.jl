# Beta-Binomial distribution

export BetaBinomial

@parameterized BetaBinomial(n, α, β) <: ScalarFamily

@doc """
    BetaBinomial(n, α, β)
    BetaBinomial(n = n, μ = μ, ν = ν)
    BetaBinomial(n = n, logitμ = logitμ, ν = ν)

Beta-binomial compound count distribution on `{0, 1, ..., n}` obtained by
integrating `p ~ Beta(α, β)` out of `Binomial(n, p)`.
Keyword aliases: `a` / `alpha` → `α`, `b` / `beta` → `β`,
`df` / `nu` / `κ` / `kappa` → `ν`.
""" BetaBinomial

MeasureBase.massof(::BetaBinomial) = static(1.0)
MeasureBase.basemeasure(d::BetaBinomial) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::BetaBinomial) where {T} = 0

@kwstruct BetaBinomial(n, α, β)
@kwstruct BetaBinomial(n, μ, ν)
@kwstruct BetaBinomial(n, logitμ, ν)

@kwalias BetaBinomial [
    a     => α
    alpha => α
    b     => β
    beta  => β
    df    => ν
    nu    => ν
    κ     => ν
    kappa => ν
]

# Dropping the trial count leaves one of the parameterizations of Beta.
@inline _betabinom_ab(d::BetaBinomial) = _beta_ab(_from_params(Beta, Base.tail(paramsof(d))))

# The logs don't underflow for an extreme `logitμ`
@inline _betabinom_logab(d::BetaBinomial{(:n, :α, :β)}) = (log(d.α), log(d.β))
@inline _betabinom_logab(d::BetaBinomial{(:n, :μ, :ν)}) = (log(d.μ) + log(d.ν), log1p(-d.μ) + log(d.ν))
@inline _betabinom_logab(d::BetaBinomial{(:n, :logitμ, :ν)}) =
    (log(d.ν) - _log1pexp(-d.logitμ), log(d.ν) - _log1pexp(d.logitμ))
@inline _betabinom_total(d::BetaBinomial) = _to_numtype(d, d.ν)
@inline _betabinom_total(d::BetaBinomial{(:n, :α, :β)}) = +(_betabinom_ab(d)...)

@inline _trials(d::BetaBinomial) = Static.dynamic(d.n)

function valid_params(d::BetaBinomial)
    (α, β) = _betabinom_ab(d)
    return _isnonneg_int(_trials(d)) && _isnonneg_real(α) && _isnonneg_real(β) && _betabinom_total(d) > 0
end

function MeasureBase.rand_impl(ctx::GenContext, d::BetaBinomial)
    _check_params(d)
    p = _rand_beta(get_rng(ctx), Float64, _betabinom_ab(d)...)
    return _rand_binomial(get_rng(ctx), _trials(d), p)
end

@inline MeasureBase.insupportof(d::BetaBinomial, x) = _isnonneg_int(x) && x ≤ _trials(d)

@inline function MeasureBase.logdensity_def(d::BetaBinomial, y)
    n = _trials(d)
    (α, β) = _betabinom_ab(d)
    _y = _clamp_count(y, n)
    if isinf(_betabinom_total(d)) && isfinite(α) && isfinite(β)
        a, b, _ = _widened(α, β)
        # A sum of narrow shapes can overflow well before a trial count is
        # negligible. Widen first, then use the binomial limit if necessary.
        if isfinite(a + b)
            return convert(_numtype(d, y), _betabinom_logpmf(float(n), float(_y), a, b))
        end
        p, q, _ = _beta_shares(a, b)
        return convert(_numtype(d, y), _log_binomial_term(float(n), float(_y), p, q))
    end
    if n > 4096 && _primal_val(α) > 0 && _primal_val(β) > 0
        return convert(_numtype(d, y), _betabinom_logpmf(float(n), float(_y), α, β))
    end
    logα, logβ = _betabinom_logab(d)
    ℓ = _logchoose(n, _y) + _log_rising(α, logα, _y) + _log_rising(β, logβ, n - _y) -
        _log_rising(_betabinom_total(d), log(_betabinom_total(d)), n)
    return convert(_numtype(d, y), ℓ)
end

# When even the sum of the two finite shapes overflows, adding an
# ordinary trial count cannot change either shape at working precision.
@inline function _large_beta_moment(α, β, a, b)
    odds = _logratio(α, β)
    return -(a * _log1pexp(-odds)) - b * _log1pexp(odds)
end

# Bayes' rule at the posterior mean p. Multiplying the binomial likelihood
# by the prior density and dividing by the posterior density leaves the
# marginal probability, without the large factorials in the rising powers.
function _betabinom_logpmf(n, k, α, β)
    a, b = α + k, β + (n - k)
    p, q = a / (a + b), b / (a + b)
    return _log_binomial_term(n, k, p, q) + _log_beta_term(α, β, p, q) - _log_beta_term(a, b, p, q)
end

Statistics.mean(d::BetaBinomial{(:n, :α, :β)}) = _to_numtype(d, _trials(d) * first(_beta_shares(_betabinom_ab(d)...)))
Statistics.mean(d::BetaBinomial{(:n, :μ, :ν)}) = _to_numtype(d, _trials(d) * d.μ)
Statistics.mean(d::BetaBinomial{(:n, :logitμ, :ν)}) = _to_numtype(d, _trials(d) * logistic(d.logitμ))
function Statistics.var(d::BetaBinomial)
    p, q, fraction = _beta_shares(_betabinom_ab(d)...)
    n = float(_trials(d))
    return _to_numtype(d, n * p * q * (1 + (n - 1) * fraction))
end
Statistics.std(d::BetaBinomial) = sqrt(var(d))

support_ends(d::BetaBinomial) = (0, _to_int(_trials(d)))
cdfrule(::BetaBinomial) = IntegerTails()
@inline logtails(d::BetaBinomial, k) = summed_logtails(d, k)
@inline tails(d::BetaBinomial, k) = map(exp, logtails(d, k))
@inline function pmf_ratio(d::BetaBinomial, k)
    (α, β) = _betabinom_ab(d)
    n = _trials(d)
    return ((k + α) / (k + 1)) * ((n - k) / (n - k - 1 + β))
end
