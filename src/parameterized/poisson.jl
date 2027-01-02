# Poisson distribution

export Poisson

@parameterized Poisson(λ) <: ScalarFamily

@doc """
    Poisson()
    Poisson(λ)
    Poisson(; kwargs...)

Poisson count distribution on `{0, 1, 2, ...}` supporting:

- `Poisson()`: unit rate (`λ = 1`)
- `Poisson(λ)` / `Poisson(λ = λ)`: mean / rate `λ ≥ 0`
- `Poisson(logλ = logλ)`: log-rate `logλ ∈ ℝ`
""" Poisson

@kwstruct Poisson()
@kwstruct Poisson(λ)

MeasureBase.massof(::Poisson) = static(1.0)
MeasureBase.basemeasure(::Poisson) = Counting(BoundedInts(static(0), static(Inf)))

@kwstruct Poisson(logλ)

@inline MeasureBase.insupportof(::Poisson, x) = _isnonneg_int(x)

@inline _rate_and_log(::Poisson{()}) = (1, false)
@inline _rate_and_log(d::Poisson{(:λ,)}) = (d.λ, log(d.λ))
@inline _rate_and_log(d::Poisson{(:logλ,)}) = (exp(d.logλ), d.logλ)
@inline _rate(d::Poisson) = first(_rate_and_log(d))
@inline _rate(d::Poisson{(:λ,)}) = d.λ
valid_params(d::Poisson) = _isnonneg_real(_rate(d))

@inline function MeasureBase.logdensity_def(d::Poisson, y)
    λ, logλ = _rate_and_log(d)
    return convert(_numtype(d, y), _poisson_logprob(_nonneg(y), λ, logλ))
end

# `log(λ^k * exp(-λ) / k!)`
@inline function _poisson_logprob(k, λ, logλ)
    if k > _COUNT_DIRECT_LIMIT && isfinite(k) && k / 2 <= λ <= 2 * float(k)
        count, rate, _ = _widened(k, λ)
        return _log_gamma_term(count, rate)
    end
    return _poisson_direct(k, λ, logλ)
end

# Both the Poisson score and the small-shape gamma term use this formula.
# Device compilers reject even unreachable recursion between those callers.
@inline function _poisson_direct(k, λ, logλ)
    logfactorial = loggamma(_succ(k))
    # For a huge count, the terms can be `Inf - Inf`
    return ifelse(isinf(logfactorial), -logfactorial, _mul_logp(k, logλ) - λ - logfactorial)
end

function MeasureBase.rand_impl(ctx::GenContext, d::Poisson)
    _check_params(d)
    return _rand_poisson(get_rng(ctx), _rate(d))
end

Statistics.mean(d::Poisson) = _to_numtype(d, _rate(d))
Statistics.var(d::Poisson) = mean(d)
Statistics.std(d::Poisson) = sqrt(mean(d))
@inline skew_step(::Poisson) = 1

# More than `k` events happen before time `λ` if the waiting time for `k + 1` of them is less than `λ`
support_ends(::Poisson) = (0, Inf)
cdfrule(::Poisson) = IntegerTails()
@inline tails(d::Poisson, k) = reverse(tails(Gamma(float(k) + 1), _rate(d)))
@inline logtails(d::Poisson, k) = reverse(logtails(Gamma(float(k) + 1), _rate(d)))
