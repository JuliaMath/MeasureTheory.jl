# InverseGaussian (Wald) distribution
# Parameterizations:
# - `InverseGaussian(μ, λ)` (mean μ > 0, shape λ > 0, Var(X) = μ³ / λ)
# - `InverseGaussian(μ = ..., ϕ = ...)` (canonical GLM dispersion ϕ = 1 / λ, Var(X) = ϕ * μ³)

export InverseGaussian

@parameterized InverseGaussian(μ, λ) <: ScalarFamily

@doc """
    InverseGaussian()
    InverseGaussian(μ)
    InverseGaussian(μ, λ)
    InverseGaussian(μ = μ, ϕ = ϕ)

Inverse-Gaussian (Wald) distribution on `(0, ∞)` with mean `μ > 0` (default `1`)
and shape `λ > 0` (`Var(X) = μ³ / λ`, default `λ = 1`) or canonical GLM dispersion
`ϕ = 1 / λ > 0` (`Var(X) = ϕ * μ³`), having density
`√(λ / (2π x³)) exp(-λ (x - μ)² / (2 μ² x))`.
""" InverseGaussian

@kwstruct InverseGaussian()
@kwstruct InverseGaussian(μ)
@kwstruct InverseGaussian(μ, λ)
@kwstruct InverseGaussian(μ, ϕ)

InverseGaussian(μ) = InverseGaussian((μ = μ,))

MeasureBase.massof(::InverseGaussian) = static(1.0)
MeasureBase.insupportof(::InverseGaussian, x) = _ispos_real(x)

@inline _invgauss_mu_lambda(::InverseGaussian{()}) = (1, 1)
@inline _invgauss_mu_lambda(d::InverseGaussian{(:μ,)}) = (d.μ, one(d.μ))
@inline _invgauss_mu_lambda(d::InverseGaussian{(:μ, :λ)}) = (d.μ, d.λ)
@inline _invgauss_mu_lambda(d::InverseGaussian{(:μ, :ϕ)}) = (d.μ, inv(d.ϕ))
valid_params(d::InverseGaussian) = _both(_ispos_real, _invgauss_mu_lambda(d))

MeasureBase.basemeasure(::Union{InverseGaussian{()},InverseGaussian{(:μ,)}}) = LebesgueBase()
MeasureBase.basemeasure(d::InverseGaussian{(:μ, :λ)}) = weightedmeasure(log(d.λ) / 2, LebesgueBase())
MeasureBase.basemeasure(d::InverseGaussian{(:μ, :ϕ)}) = weightedmeasure(-log(d.ϕ) / 2, LebesgueBase())

@inline function MeasureBase.logdensity_def(d::InverseGaussian, x)
    (μ, λ) = _invgauss_mu_lambda(d)
    _x = _pos(x)
    u = ((_x - μ) / sqrt(_x)) / μ
    # u² can overflow even when λu² is finite.
    return (-3 * log(_x) - (λ * u) * u - log2π) / 2
end

# Rationalized Michael–Schucany–Haas (1976) two-root chi-square draw (cancellation-free for all λ/μ)
function MeasureBase.rand_impl(ctx::GenContext, d::InverseGaussian)
    T = get_precision(ctx)
    rng = get_rng(ctx)
    _check_params(d)
    (μ, λ) = _invgauss_mu_lambda(d)
    W = float(promote_type(T, Float64))
    μw, λw = convert(W, _primal_val(μ)), convert(W, _primal_val(λ))
    z = randn(rng, W)
    v = z^2
    w = (μw * v) / (2 * λw)
    r = one(W) + w + (w > sqrt(floatmax(W)) / 2 ? w + one(W) : sqrt(w * (w + 2)))
    # The smaller root `μ / r` has probability `r / (1 + r)`
    draw = ifelse(rand(rng, W) * (one(W) + r) ≤ r, μw / r, μw * r)
    return _between_support_ends(d, convert(T, draw))
end

function MeasureBase.testvalue(::Type{T}, d::InverseGaussian) where {T}
    return _convert_realtype(T, mean(d))
end

Statistics.mean(d::InverseGaussian) = float(first(_invgauss_mu_lambda(d)))
Statistics.var(d::InverseGaussian) = std(d)^2
function Statistics.std(d::InverseGaussian)
    (μ, λ) = _invgauss_mu_lambda(d)
    return μ * sqrt(μ / λ)
end

MeasureBase.preferred_stdmeasure(::Type{<:InverseGaussian}) = StdLogistic
support_ends(::InverseGaussian) = (0, Inf)
cdfrule(::InverseGaussian) = FromTails()
@inline tails(d::InverseGaussian, x) = _invgauss_tails(_invgauss_pair, _invgauss_mu_lambda(d)..., x)
@inline logtails(d::InverseGaussian, x) = _invgauss_tails(_invgauss_logpair, _invgauss_mu_lambda(d)..., x)
@inline fromtails(d::InverseGaussian, p, q) = fromlogit(d, log(p) - log(q))
@inline fromlogit(d::InverseGaussian, l) = solve_logit(d, l, _invgauss_guess(d, Float64(_primal_val(l))), asinh)

function _invgauss_guess(d, l)
    μ, λ = map(p -> Float64(_primal_val(p)), _invgauss_mu_lambda(d))
    φ = λ / μ
    # `X` is close to log-normal, but not far out
    if φ > 0.5
        z = stdconvert(StdNormal, StdLogistic, l)
        z^2 < 2.25 * φ && return μ * exp(z / sqrt(φ) - inv(2φ))
    end
    # `λ / X` is close to the square of a normal variate, except for `X` much larger than `μ`
    p = logistic(l) / 2
    x = λ / (_is_tiny(p) ? invlogsmf(StdNormal(), -_log1pexp(-l) - logtwo) : Φinv(p))^2
    x < μ && return x
    # There, `P(X > x)` is about `φ exp(φ - t) / (√(π t) (1 + 2t))` with `t = λ x / 2μ²`
    h = φ + _log1pexp(l)
    logt = h + log(φ * sqrt(invπ))
    # For small t, simplify 2μ exp(2logt) / φ before φ can round to zero.
    logt ≤ 1 && return exp(log(λ) + logtwo - logπ + 2h)
    t = max(logt - 1.5 * log(logt), 1.0)
    # The quantile can be finite even when its ratio to μ overflows.
    return 2 * (μ < 1 ? (μ * t) / φ : μ * (t / φ))
end

# (erfcx(a) - erfcx(b)) / (b - a) for large a, including the limit at b = a.
# Use ρ = b / a so that powers of a cannot overflow.
@inline function _erfcx_asymptotic_slope(a, b, c)
    ρ = b / a
    w = inv(ρ * a^2)
    c3 = evalpoly(ρ, (1, 1, 1)) * w / (2 * ρ)
    c5 = 3 * evalpoly(ρ, (1, 1, 1, 1, 1)) * w^2 / (4 * ρ^2)
    c7 = 15 * evalpoly(ρ, (1, 1, 1, 1, 1, 1, 1)) * w^3 / (8 * ρ^3)
    return w * (1 - c3 + c5 - c7) * c / 2
end

# erfcx(a) - erfcx(b) for -1/2 ≤ a < b = a + δ, without cancellation
function _erfcx_difference(a, b, δ)
    T = typeof(δ)
    m = (a + b) / 2
    c = 2 / sqrt(T(π))
    if _primal_val(a) > 50
        return δ * _erfcx_asymptotic_slope(a, b, c)
    elseif _primal_val(δ) < 1e-3 * max(1, _primal_val(m))
        # A Taylor series around the midpoint, where f' = 2m f - c
        f = SpecialFunctions.erfcx(m)
        f1 = 2 * m * f - c
        f2 = 2 * (f + m * f1)
        f3 = 4 * f1 + 2 * m * f2
        return -δ * (f1 + δ^2 * f3 / 24)
    end
    return SpecialFunctions.erfcx(a) - SpecialFunctions.erfcx(b)
end

# Avoid exp(log(p)) for ordinary tails. The derivative of log(p) with
# respect to λ can overflow even when the derivative of p is finite.
@inline function _invgauss_pair(logscale, factor, _)
    p = exp(logscale) * factor
    return (p, one(p) - p)
end
@inline function _invgauss_logpair(logscale, factor, _)
    l = logscale + log(factor)
    return (l, _log1mexp_neg(l))
end

# For y = log(x), the logit slope is x f(x) / (F S). Cancel the common
# exponential in x f(x) = exp(logscale) k / √π and one tail before dividing.
# The slope is unchanged when the two log-tails are reversed.
@inline function _invgauss_logslope(logscale, factor, k)
    lp, lq = _invgauss_logpair(logscale, factor, k)
    return (lp, k / (sqrt(oftype(k, π)) * factor * exp(lq)), lq)
end
@inline function _logit_and_slope(d::InverseGaussian, y, ::typeof(exp))
    lF, slope, lS = _invgauss_tails(_invgauss_logslope, _invgauss_mu_lambda(d)..., exp(y))
    return (lF - lS, slope)
end

# At enormous x / μ the two arguments m ± s round to their midpoint, and
# erfcx(m - s) - erfcx(m + s) ≈ -2s erfcx′(m). Compute m without x / μ,
# and keep s separate because even the scaled difference can underflow.
@noinline function _invgauss_far_tail(pair::F, μ, λ, x, s) where {F}
    T = typeof(x)
    m = sqrt(λ) * T(invsqrt2) * sqrt(x) / μ
    z = m^2
    isinf(z) && return reverse(pair(T(-Inf), one(T), T(Inf)))
    c = 2 / sqrt(T(π))
    slope = _primal_val(m) > 50 ? _erfcx_asymptotic_slope(m, m, c) : c - 2m * SpecialFunctions.erfcx(m)
    pair === _invgauss_pair && return reverse(pair(-z, s * slope, s))
    # log(λ) has an infinite slope for subnormal λ, including in inactive dual components.
    logs = log(sqrt(λ)) - (log(x) + T(logtwo)) / 2
    return reverse(pair(logs - z, slope, one(T)))
end

# With u = √(λ / x) (x / μ - 1) and v = √(λ / x) (x / μ + 1), the CDF is Φ(u) + exp(2λ/μ) Φ(-v), and the second term is
# exp(-u² / 2) erfcx(v / √2) / 2, which doesn't overflow
function _invgauss_tails(pair::F, μ_, λ_, x_) where {F}
    μ, λ, x, _ = _widened(μ_, λ_, x_)
    T = typeof(x)
    # λ / x can underflow while its square root is representable.
    s, r = sqrt(λ) * T(invsqrt2) / sqrt(x), x / μ
    _primal_val(r) > sqrt(floatmax(typeof(_primal_val(r)))) && return _invgauss_far_tail(pair, μ, λ, x, s)
    a, b = s * (r - 1), s * (r + 1)
    logexp = -a^2 - T(logtwo)
    # For small s the upper tail can be tiny even to the left of the mean.
    # There a ≥ -1/2, so the scaled difference is safe on both sides.
    if _primal_val(r) ≤ 1 && _primal_val(s) > 0.5
        return pair(logexp, SpecialFunctions.erfcx(-a) + SpecialFunctions.erfcx(b), 2s)
    else
        return reverse(pair(logexp, _erfcx_difference(a, b, 2s), 2s))
    end
end

# Rounding can make the log of a probability positive
@inline _log1mexp_neg(l) = log1mexp(min(l, -floatmin(typeof(_primal_val(l)))))
