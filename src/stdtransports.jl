# The CDFs and quantiles of the gamma and beta distributions, for any number type. ForwardDiff's extension has their
# derivatives in every argument, including the shapes.

# `MeasureBase._dualtag` does the same, but only knows about `ForwardDiff` if `Distributions` is loaded too
@inline _mt_dualtag() = Nothing
@inline _mt_dualtag(::Real, rest::Real...) = _mt_dualtag(rest...)

@inline _mt_gamma_logpdf(α::Real, x::Real) = (α - 1) * log(x) - x - loggamma(α)
@inline _mt_beta_logpdf(α::Real, β::Real, x::Real, y::Real = 1 - x) =
    (α - 1) * _log_of_part(x, y) + (β - 1) * _log_of_part(y, x) - logbeta(α, β)

@inline _mt_gamma_cdf_pair(α::Real, x::Real) = _mt_gamma_cdf_pair_impl(_mt_dualtag(α, x), α, x)
@inline function _mt_gamma_cdf_pair_impl(::Type{Nothing}, α::Real, x::Real)
    T = float(promote_type(typeof(α), typeof(x)))
    (!isfinite(α) || isnan(x) || α <= 0) && return (T(NaN), T(NaN))
    x <= 0 && return (zero(T), one(T))
    isinf(x) && return (one(T), zero(T))
    p, q = SpecialFunctions.gamma_inc(Float64(α), Float64(x))
    return (T(p), T(q))
end

# The `x` with `P(X ≤ x) = p` for `X ~ Gamma(α)`, or `P(X > x) = p` if `upper`
@inline _mt_gamma_quantile(α::Real, p::Real, upper::Bool) = _mt_gamma_quantile_impl(_mt_dualtag(α, p), α, p, upper)
@inline function _mt_gamma_quantile_impl(::Type{Nothing}, α::Real, p::Real, upper::Bool)
    T = float(promote_type(typeof(α), typeof(p)))
    (!isfinite(α) || isnan(p) || α <= 0 || p < 0 || p > 1) && return T(NaN)
    iszero(p) && return upper ? T(Inf) : zero(T)
    isone(p) && return upper ? zero(T) : T(Inf)
    tails = (Float64(p), 1.0 - Float64(p))
    return T(SpecialFunctions.gamma_inc_inv(Float64(α), (upper ? reverse(tails) : tails)...))
end

@inline function _mt_beta_cdf_pair(α::Real, β::Real, x::Real)
    if _beta_gamma_limit(α, β)
        return _mt_gamma_cdf_pair(α, -_beta_gamma_scale(α, β) * log1p(-x))
    end
    return _mt_beta_cdf_pair_impl(_mt_dualtag(α, β, x), α, β, x)
end
@inline function _mt_beta_cdf_pair_impl(::Type{Nothing}, α::Real, β::Real, x::Real)
    T = float(promote_type(typeof(α), typeof(β), typeof(x)))
    (!isfinite(α) || !isfinite(β) || isnan(x) || α <= 0 || β <= 0) && return (T(NaN), T(NaN))
    x <= 0 && return (zero(T), one(T))
    x >= 1 && return (one(T), zero(T))
    p, q = SpecialFunctions.beta_inc(Float64(α), Float64(β), Float64(x))
    return (T(p), T(q))
end

@inline function _mt_beta_quantile_pair(α::Real, β::Real, p::Real)
    # beta_inc_inv solves for x, then subtracts it from 1. With a large first
    # shape even a lower quantile can round to 1. Solve for 1 - x directly
    # when that subtraction would cost about twelve bits or more.
    a, b = _primal_val(α), _primal_val(β)
    if isfinite(a) && b > 0 && a > 4096.0 * max(1, b)
        y = solve_logit(Beta(β, α), log1p(-p) - log(p), b / a)
        T = float(promote_type(typeof(α), typeof(β), typeof(p)))
        return (T(one(y) - y), T(y))
    end
    return _mt_beta_quantile_pair_impl(_mt_dualtag(α, β, p), α, β, p)
end
@inline function _mt_beta_quantile_pair_impl(::Type{Nothing}, α::Real, β::Real, p::Real)
    T = float(promote_type(typeof(α), typeof(β), typeof(p)))
    (!isfinite(α) || !isfinite(β) || isnan(p) || α <= 0 || β <= 0 || p < 0 || p > 1) &&
        return (T(NaN), T(NaN))
    iszero(p) && return (zero(T), one(T))
    isone(p) && return (one(T), zero(T))
    x, y = SpecialFunctions.beta_inc_inv(Float64(α), Float64(β), Float64(p))
    return (T(x), T(y))
end

@inline function _mt_beta_tails(α, β, z, c = one(z) - z)
    if _primal_val(z) <= _primal_val(c)
        return _mt_beta_cdf_pair(α, β, z)
    else
        q, p = _mt_beta_cdf_pair(β, α, c)
        return (p, q)
    end
end

@inline function _mt_beta_quantiles(α, β, p, q)
    if _primal_val(p) < _primal_val(q)
        return _mt_beta_quantile_pair(α, β, MeasureBase._unit_interior(p))
    else
        y, x = _mt_beta_quantile_pair(β, α, MeasureBase._unit_interior(q))
        return (x, y)
    end
end

@inline function _mt_gamma_tail_quantile(α, p, q)
    upper = _primal_val(p) >= _primal_val(q)
    return _mt_gamma_quantile(α, MeasureBase._unit_interior(upper ? q : p), upper)
end
