# Tail probabilities and quantiles of the gamma and beta distributions, where the incomplete gamma and beta functions
# underflow, or where SpecialFunctions' inverses of them are inaccurate or throw an error. All of these have at least the
# precision of Float64, and they also work for dual numbers.

@inline _widened(xs...) = promote(xs..., 0.0)

# The sums below take about `sqrt(k)` terms for a large parameter `k`. This only ends them for a `NaN`.
const _MAX_TERMS = 10^7

"`log P(X ≤ x)` for `X ~ Gamma(k)`, from the power series. It takes few terms if `x` isn't much larger than `k`."
function _log_gamma_lower(k_, x_)
    k, x, _ = _widened(k_, x_)
    total = term = one(x)
    for n in 1:_MAX_TERMS
        term *= x / (k + n)
        total += term
        _primal_val(term) < eps(typeof(_primal_val(term))) * _primal_val(total) && break
    end
    return _poisson_logprob(k, x, log(x)) + log(total)
end

"`log P(X > x)` for `X ~ Gamma(k)`, from the continued fraction. It takes few terms if `x` is much larger than `k`."
function _log_gamma_upper(k_, x_)
    k, x, _ = _widened(k_, x_)
    isinf(x) && return -x
    # Lentz's method
    b = x + 1 - k
    h = d = inv(b)
    c = b
    for n in 1:_MAX_TERMS
        a = -n * (n - k)
        b += 2
        d = inv(a * d + b)
        c = n == 1 ? b : b + a / c
        step = c * d
        h *= step
        abs(_primal_val(step) - 1) < 2eps(typeof(_primal_val(step))) && break
    end
    return _poisson_logprob(k, x, log(x)) + log(k * h)
end

"`log P(X ≤ x)` for `X ~ Beta(α, β)` and `y = 1 - x`. It takes few terms if `x` isn't close to the mean."
function _log_beta_lower(α_, β_, x_, y_)
    α, β, x, y, _ = _widened(α_, β_, x_, y_)
    return α * _log_of_part(x, y) + β * _log_of_part(y, x) - logbeta(α, β) + log(_beta_fraction(α, β, x, y))
end

"`log P(X > x)`, in the same way"
_log_beta_upper(α, β, x, y) = _log_beta_lower(β, α, y, x)

# `log(x)`, with the precision of the smaller one of `x` and `y = 1 - x`
@inline _log_of_part(x, y) = x < y ? log(x) : log1p(-y)

# The continued fraction of the incomplete beta function, in the form of Didonato and Morris (1992, algorithm 708). None of
# its denominators cancels, even if `α` is huge and `x` is close to 1.
function _beta_fraction(α, β, x, y)
    λ = α > β ? (α + β) * y - β : α - (α + β) * x
    # Lentz's method
    c = h = (1 + λ) / (1 + inv(α))
    d = zero(h)
    for n in 1:_MAX_TERMS
        s = α + 2n - 1
        w = n * (β - n) * x
        a = (1 + (n - 1) / α) * ((1 + (n - 1) / α + β / α) * x) * (α / s)^2 * w
        b = n + w / s + (1 + n / α) / (1 + (2n + 1) / α) * (1 + λ + n * (1 + y))
        d = inv(b + a * d)
        c = b + a / c
        step = c * d
        h *= step
        abs(_primal_val(step) - 1) < 2eps(typeof(_primal_val(step))) && break
    end
    return inv(h)
end

###############################################################################
# The functions of SpecialFunctions, except where they fail

# For smaller probabilities, the incomplete beta function can be 0 or lose digits
@inline _is_lost(p) = (T = typeof(_primal_val(p)); _primal_val(p) < max(floatmin(T), T(1e-200)))
# For smaller levels, their inverses can be far off, throw an error, or take a minute
const _LOWEST_LEVEL = 1e-100
# A dual number with the value 0 can be larger than 0
@inline _is_too_low(p) = 0 < _primal_val(p) < _LOWEST_LEVEL

@inline _incgamma_tails(k, x) = _repaired(_mt_gamma_cdf_pair(k, x)..., _log_gamma_lower, _log_gamma_upper, k, x)
@inline _incgamma_logtails(k, x) = _repaired_logs(_mt_gamma_cdf_pair(k, x)..., _log_gamma_lower, _log_gamma_upper, k, x)

# With `y = 1 - x`
@inline _incbeta_tails(α, β, x, y) = _repaired(_mt_beta_tails(α, β, x, y)..., _log_beta_lower, _log_beta_upper, α, β, x, y)
@inline _incbeta_logtails(α, β, x, y) =
    _repaired_logs(_mt_beta_tails(α, β, x, y)..., _log_beta_lower, _log_beta_upper, α, β, x, y)

@inline function _repaired(F, S, loglower::L, logupper::U, args...) where {L,U}
    _is_lost(min(F, S)) || return (F, S)
    return F < S ? (oftype(F, exp(loglower(args...))), S) : (F, oftype(S, exp(logupper(args...))))
end

@inline function _repaired_logs(F, S, loglower::L, logupper::U, args...) where {L,U}
    _is_lost(min(F, S)) || return _logs_of_tails(F, S)
    return F < S ? (loglower(args...), log1p(-F)) : (log1p(-S), logupper(args...))
end

"The `x` with `P(X ≤ x) = p` and `P(X > x) = q` for `X ~ Gamma(k)`"
@inline function _incgamma_fromtails(k_, p_, q_)
    T = float(promote_type(typeof(k_), typeof(p_), typeof(q_)))
    k, p, q, _ = _widened(k_, p_, q_)
    _is_too_low(p) && return T(_solve_farther(Gamma(k), p, q, _incgamma_quantile(k, _LOWEST_LEVEL, 1.0)))
    _is_too_low(q) && return T(_solve_farther(Gamma(k), p, q, _incgamma_quantile(k, 1.0, _LOWEST_LEVEL)))
    return T(_incgamma_quantile(k, p, q))
end

# The quantile of a positive family for a level that's farther out than that of `x`
@inline function _solve_farther(d, p, q, x)
    l = log(p) - log(q)
    return 0 < x < Inf ? solve_logit(d, l, x) : convert(_numtype(d, l), x)
end

@inline function _incgamma_quantile(k, p, q)
    _primal_val(k) < 1 && _primal_val(q) < 1e-50 && return _gamma_far_quantile(k, q)
    return _mt_gamma_tail_quantile(k, p, q)
end

function _gamma_far_quantile(k_, q_)
    k, q, _ = _widened(k_, q_)
    x = -log(q)
    # `log P(X > x) + x` changes slowly for a large `x`, so each step gains about two digits
    for _ in 1:8
        x = _log_gamma_upper(k, x) + x - log(q)
    end
    return x
end

"`(x, 1 - x)` for the `x` with `P(X ≤ x) = p` and `P(X > x) = q` for `X ~ Beta(α, β)`"
@inline function _incbeta_fromtails(α, β, p, q)
    T = float(promote_type(typeof(α), typeof(β), typeof(p), typeof(q)))
    if _may_be_near(α, p)
        x = _beta_near_quantile(α, β, p)
        isnan(x) || return (T(x), T(one(x) - x))
    end
    if _may_be_near(β, q)
        y = _beta_near_quantile(β, α, q)
        isnan(y) || return (T(one(y) - y), T(y))
    end
    _is_too_low(min(p, q)) || return _mt_beta_quantiles(α, β, p, q)
    x, y = p < q ? _mt_beta_quantiles(α, β, _LOWEST_LEVEL, 1.0) : _mt_beta_quantiles(α, β, 1.0, _LOWEST_LEVEL)
    # From the odds `x / y`, both `x` and `y` are accurate
    return map(T, _from_odds(_solve_farther(BetaPrime(α, β), p, q, x / y)))
end

# Whether the leading term could be small enough in `_beta_near_quantile`. This is cheaper to find out than the beta
# function there, because `α B(α, β)` is at least `Γ(α + 1) / (α + β)^α`, and `Γ(α + 1) > exp(-0.13)`.
@inline function _may_be_near(α_, p_)
    α, p = Float64(_primal_val(α_)), Float64(_primal_val(p_))
    return log(p) < α * (log(1e-3) + (α < 1 ? log(α) : 0.0)) + 0.13
end

# NaN if `x` isn't small enough
function _beta_near_quantile(α_, β_, p_)
    α, β, p, _ = _widened(α_, β_, p_)
    # The leading term of `P(X ≤ x)` is `x^α / (α B(α, β))`
    x = x0 = exp((log(p) + log(α) + logbeta(α, β)) / α)
    _primal_val(x0 * (α + β + 1)) < 1e-3 * min(1, _primal_val(α)) || return oftype(x0, NaN)
    # Each step gains about three digits
    for _ in 1:6
        x = x0 * exp(-(β * log1p(-x) + log(α * _beta_fraction(α, β, x, 1 - x))) / α)
    end
    return x
end
