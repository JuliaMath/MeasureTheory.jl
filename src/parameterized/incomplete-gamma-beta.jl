# Tail probabilities and quantiles of the gamma and beta distributions, where the incomplete gamma and beta functions
# underflow, or where SpecialFunctions' inverses of them are inaccurate or throw an error. All of these have at least the
# precision of Float64, and they also work for dual numbers.

@inline _widened(xs...) = promote(xs..., 0.0)

# The fractions below take fewer terms the farther out `x` is. This only ends them for a `NaN`.
const _MAX_TERMS = 10^7

# `b₀ + a₁ / (b₁ + a₂ / (b₂ + …))` by Lentz's method, where `terms(n) == (aₙ, bₙ)`
@inline function _continued_fraction(terms::F, b₀) where {F}
    h = c = b₀
    d = zero(b₀)
    for n in 1:_MAX_TERMS
        a, b = terms(n)
        d = inv(b + a * d)
        c = b + a / c
        step = c * d
        h *= step
        abs(_primal_val(step) - 1) < 2eps(typeof(_primal_val(step))) && break
    end
    return h
end

"`log P(X ≤ x)` for `X ~ Gamma(k)`. It takes few terms if `x` is far below the mean."
function _log_gamma_lower(k_, x_)
    k, x, _ = _widened(k_, x_)
    return _log_gamma_term(k, x) + log(k * _gamma_fraction(k, x))
end

"`log P(X > x)` for `X ~ Gamma(k)`. It takes few terms if `x` is far above the mean."
function _log_gamma_upper(k_, x_)
    k, x, _ = _widened(k_, x_)
    isinf(x) && return -x
    b₀ = x - k + 1
    return _log_gamma_term(k, x) + log(k / _continued_fraction(n -> (n * (k - n), b₀ + 2n), b₀))
end

"`log P(X ≤ x)` for `X ~ Beta(α, β)` and `y = 1 - x`. It takes few terms if `x` isn't close to the mean."
function _log_beta_lower(α_, β_, x_, y_)
    α, β, x, y, _ = _widened(α_, β_, x_, y_)
    # Only the shapes can vary here. Moving endpoints use _beta_endpoint.
    _primal_iszero(x) && return oftype(x, -Inf)
    return _log_beta_term(α, β, x, y) + log(_beta_fraction(α, β, x, y))
end

"`log P(X > x)`, in the same way"
_log_beta_upper(α, β, x, y) = _log_beta_lower(β, α, y, x)

# `log(x^k * exp(-x) / Γ(k + 1))`. For a large `k`, Stirling's formula is taken out, because its terms are much larger than
# the result, and would cancel.
function _log_gamma_term(k, x)
    k < 10 && return _poisson_logprob(k, x, log(x))
    return -k * _log_excess(x / k, (x - k) / k) - (log(k) + log2π) / 2 - _stirling_series(k)
end

# `log(x^α * y^β / B(α, β))`, in the same way
function _log_beta_term(α, β, x, y)
    min(α, β) < 10 && return α * _log_of_part(x, y) + β * _log_of_part(y, x) - logbeta(α, β)
    n = α + β
    λ = _below_mean(α, β, x, y)
    excess = α * _log_excess(n * x / α, -λ / α) + β * _log_excess(n * y / β, λ / β)
    return _log_beta_peak(α, β) - excess
end

# The same term at x = α / (α + β), for α and β both at least 10.
@inline function _log_beta_peak(α, β)
    n = α + β
    corrections = _stirling_series(n) - _stirling_series(α) - _stirling_series(β)
    return (log(α) + log(β / n) - log2π) / 2 + corrections
end

# `u - log(r)` for `u = r - 1`
@inline _log_excess(r, u) = 2 * u < -one(u) ? u - log(r) : -LogExpFunctions.log1pmx(u)

# A binomial probability with no subtraction of large logarithms when
# k is near n*p. For 0 < k < n, C(n,k) = n / (k * (n-k) * B(k,n-k)).
_log_binomial_term(n, k, p, q) = _log_binomial_counts(k, n - k, p, q)

# Keep both counts. A small failure count can disappear if we first
# round the trial and success counts to floating point and subtract.
function _log_binomial_counts(k, m, p, q)
    iszero(k) && return m * _log_of_part(q, p)
    iszero(m) && return k * _log_of_part(p, q)
    return _log_beta_term(k, m, p, q) + log((k + m) / k / m)
end

# `α - (α + β) * x`, without cancellation for a huge `α` or `β`
@inline _below_mean(α, β, x, y) = α > β ? (α + β) * y - β : α - (α + β) * x

# `log(x)`, with the precision of the smaller one of `x` and `y = 1 - x`
@inline _log_of_part(x, y) = x < y ? log(x) : log1p(-y)

# The continued fraction of the incomplete beta function, in the form of Didonato and Morris (1992, algorithm 708). None of
# its denominators cancels, even if `α` is huge and `x` is close to 1.
function _beta_fraction(α, β, x, y)
    λ = _below_mean(α, β, x, y)
    h = _continued_fraction((1 + λ) / (1 + inv(α))) do n
        s = α + 2n - 1
        w = n * (β - n) * x
        a = (1 + (n - 1) / α) * ((1 + (n - 1) / α + β / α) * x) * (α / s)^2 * w
        return (a, n + w / s + (1 + n / α) / (1 + (2n + 1) / α) * (1 + λ + n * (1 + y)))
    end
    return inv(h)
end

# The limit of the fraction above for `x / β` instead of `x`, if `β` goes to infinity
function _gamma_fraction(k, x)
    λ = k - x
    h = _continued_fraction((1 + λ) / (1 + inv(k))) do n
        s = k + 2n - 1
        w = n * x
        a = (1 + (n - 1) / k) * (x / k) * (k / s)^2 * w
        return (a, n + w / s + (1 + n / k) / (1 + (2n + 1) / k) * (1 + λ + 2n))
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
@inline _incbeta_tails(α, β, x, y) = _incbeta_pair(_repaired, α, β, x, y)
@inline _incbeta_logtails(α, β, x, y) = _incbeta_pair(_repaired_logs, α, β, x, y)
@inline function _incbeta_pair(repair::F, α, β, x, y) where {F}
    # A zero input probability is an endpoint, not an underflowed result.
    # Differentiating through log(0) loses even finite derivatives there.
    _is_ad_dual(x) && _primal_iszero(x) && return _beta_endpoint(repair, α, β, x)
    _is_ad_dual(y) && _primal_iszero(y) && return reverse(_beta_endpoint(repair, β, α, y))
    return repair(_mt_beta_tails(α, β, x, y)..., _log_beta_lower, _log_beta_upper, α, β, x, y)
end
function _beta_endpoint end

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

# If X ~ Beta(α, β), Z = -b * log(1-X) has the density of Gamma(α)
# times a constant and (sinh(Z/2b) / (Z/2b))^(α-1), b = β + (α-1)/2.
# Here even for Z = α + 40√α + 800 the first omitted log-density term
# (α-1) * Z² / (24b²) is below 3e-16. This avoids subtracting two nearly
# equal digammas in the derivative with respect to the larger shape.
@inline function _beta_gamma_limit(α, β)
    a, b = _primal_val(α), _primal_val(β)
    return b ≥ 1e10 && isfinite(b) && 0 < a ≤ min(1e5, b * 1e-10)
end
@inline _beta_gamma_scale(α, β) = β + (α - 1) / 2

function _beta_gamma_quantile(α, β, p, q)
    z = _incgamma_fromtails(α, p, q)
    x = -expm1(-z / _beta_gamma_scale(α, β))
    return (x, 1 - x)
end

"`(x, 1 - x)` for the `x` with `P(X ≤ x) = p` and `P(X > x) = q` for `X ~ Beta(α, β)`"
@inline function _incbeta_fromtails(α, β, p, q)
    T = float(promote_type(typeof(α), typeof(β), typeof(p), typeof(q)))
    _beta_gamma_limit(α, β) && return map(T, _beta_gamma_quantile(α, β, p, q))
    _beta_gamma_limit(β, α) && return reverse(map(T, _beta_gamma_quantile(β, α, q, p)))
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
