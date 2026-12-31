# Tail probabilities and quantiles of the gamma and beta distributions, where the incomplete gamma and beta functions
# underflow, or where SpecialFunctions' inverses of them are inaccurate or throw an error. All of these have at least the
# precision of Float64, and they also work for dual numbers.

@inline _widened(xs...) = promote(xs..., 0.0)

"`log P(X ≤ x)` for `X ~ Gamma(k)`, from the power series. It takes few terms if `x` isn't much larger than `k`."
function _log_gamma_lower(k_, x_)
    k, x, _ = _widened(k_, x_)
    total = term = one(x)
    for n in 1:100_000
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
    for n in 1:100_000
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

"`log P(X ≤ x)` for `X ~ Beta(α, β)` and `y = 1 - x`. It takes few terms if `x` is small."
function _log_beta_lower(α_, β_, x_, y_)
    α, β, x, y, _ = _widened(α_, β_, x_, y_)
    return α * log(x) - log(α) - logbeta(α, β) + β * log(y) + log(_beta_series(α, β, x))
end

# The hypergeometric series of the incomplete beta function
function _beta_series(α, β, x)
    total = term = one(x)
    for n in 1:100_000
        term *= (α + β + n - 1) / (α + n) * x
        total += term
        _primal_val(term) < eps(typeof(_primal_val(term))) * _primal_val(total) && break
    end
    return total
end

"The `x` with `P(X ≤ x) = p` and `P(X > x) = q` for `X ~ Gamma(k)`"
@inline function _gamma_fromtails(k, p, q)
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
@inline function _beta_fromtails(α, β, p, q)
    T = float(promote_type(typeof(α), typeof(β), typeof(p), typeof(q)))
    x = _beta_near_quantile(α, β, p)
    isnan(x) || return (T(x), T(one(x) - x))
    y = _beta_near_quantile(β, α, q)
    isnan(y) || return (T(one(y) - y), T(y))
    return _mt_beta_quantiles(α, β, p, q)
end

# NaN if `x` isn't small enough
function _beta_near_quantile(α_, β_, p_)
    α, β, p, _ = _widened(α_, β_, p_)
    # The leading term of `P(X ≤ x)` is `x^α / (α B(α, β))`
    x = x0 = exp((log(p) + log(α) + logbeta(α, β)) / α)
    _primal_val(x0 * (α + β + 1)) < 1e-3 * min(1, _primal_val(α)) || return oftype(x0, NaN)
    # Each step gains about three digits
    for _ in 1:6
        x = x0 * exp(-(β * log1p(-x) + log(_beta_series(α, β, x))) / α)
    end
    return x
end
