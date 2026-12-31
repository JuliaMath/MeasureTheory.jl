# NegativeBinomial distribution

export NegativeBinomial
import Base

@parameterized NegativeBinomial(r, p)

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

MeasureBase.mspace_flatsize(::Type{<:NegativeBinomial}) = ()
MeasureBase.mspace_elsize(::NegativeBinomial) = ()
MeasureBase.massof(::NegativeBinomial) = static(1.0)
MeasureBase.insupportof(::NegativeBinomial, x) = _isnonneg_int(x)

MeasureBase.basemeasure(::NegativeBinomial) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::NegativeBinomial) where {T} = 0

@kwstruct NegativeBinomial(r, p)
@kwstruct NegativeBinomial(r, logitp)
@kwstruct NegativeBinomial(r, λ)
@kwstruct NegativeBinomial(r, logλ)

NegativeBinomial(n) = NegativeBinomial(n, 0.5)

@inline _negbinom_q_stop(d::NegativeBinomial{(:r, :p)}) = one(d.p) - d.p
@inline _negbinom_q_stop(d::NegativeBinomial{(:r, :logitp)}) = logistic(-d.logitp)
@inline _negbinom_q_stop(d::NegativeBinomial{(:r, :λ)}) = d.r / (d.r + d.λ)
@inline _negbinom_q_stop(d::NegativeBinomial{(:r, :logλ)}) = d.r / (d.r + exp(d.logλ))

Base.rand(rng::AbstractRNG, ::Type{T}, d::NegativeBinomial{(:r, :p)}) where {T} =
    _rand_negbinom(rng, d.r, d.p)
Base.rand(rng::AbstractRNG, ::Type{T}, d::NegativeBinomial{(:r, :logitp)}) where {T} =
    _rand_negbinom_mean(rng, d.r, d.r * exp(d.logitp))
Base.rand(rng::AbstractRNG, ::Type{T}, d::NegativeBinomial{(:r, :λ)}) where {T} =
    _rand_negbinom_mean(rng, d.r, d.λ)
Base.rand(rng::AbstractRNG, ::Type{T}, d::NegativeBinomial{(:r, :logλ)}) where {T} =
    _rand_negbinom_mean(rng, d.r, exp(d.logλ))

@inline function MeasureBase.logdensity_def(d::NegativeBinomial{(:r, :p)}, y)
    (r, p) = (d.r, d.p)
    _y = _nonneg(y)
    return -log(_y + r) - logbeta(r, _succ(_y)) + _xlogy(_y, p) + _xlog1py(r, -p)
end

@inline function MeasureBase.logdensity_def(d::NegativeBinomial{(:r, :logitp)}, y)
    (r, logitp) = (d.r, d.logitp)
    _y = _nonneg(y)
    return -log(_y + r) - logbeta(r, _succ(_y)) +
           _mul_logp(_y, -_log1pexp(-logitp)) +
           _mul_logp(r, -_log1pexp(logitp))
end

@inline function MeasureBase.logdensity_def(d::NegativeBinomial{(:r, :λ)}, y)
    (r, λ) = (d.r, d.λ)
    _y = _nonneg(y)
    s = r + λ
    return -log(_y + r) - logbeta(r, _succ(_y)) + _xlogy(_y, λ / s) + _xlogy(r, r / s)
end

@inline function MeasureBase.logdensity_def(d::NegativeBinomial{(:r, :logλ)}, y)
    (r, logλ) = (d.r, d.logλ)
    _y = _nonneg(y)
    logr = log(r)
    return -log(_y + r) - logbeta(r, _succ(_y)) +
           _mul_logp(_y, -_log1pexp(logr - logλ)) +
           _mul_logp(r, -_log1pexp(logλ - logr))
end

Statistics.mean(d::NegativeBinomial{(:r, :p)}) = d.r * d.p / (one(d.p) - d.p)
Statistics.var(d::NegativeBinomial{(:r, :p)}) = d.r * d.p / (one(d.p) - d.p)^2

Statistics.mean(d::NegativeBinomial{(:r, :logitp)}) = d.r * exp(d.logitp)
function Statistics.var(d::NegativeBinomial{(:r, :logitp)})
    e = exp(d.logitp)
    return d.r * e * (one(e) + e)
end

Statistics.mean(d::NegativeBinomial{(:r, :λ)}) = d.λ
Statistics.var(d::NegativeBinomial{(:r, :λ)}) = d.λ + d.λ^2 / d.r

Statistics.mean(d::NegativeBinomial{(:r, :logλ)}) = exp(d.logλ)
function Statistics.var(d::NegativeBinomial{(:r, :logλ)})
    λ = exp(d.logλ)
    return λ + λ^2 / d.r
end

Statistics.std(d::NegativeBinomial) = sqrt(var(d))

function MeasureBase.smf(d::NegativeBinomial, k)
    q = _negbinom_q_stop(d)
    T = float(promote_type(typeof(d.r), typeof(q), typeof(k)))
    isnan(k) && return T(NaN)
    _primal_val(k) < 0 && return zero(T)
    isinf(_primal_val(k)) && return one(T)
    isone(_primal_val(q)) && !_is_ad_dual(q) && return one(T)
    fk = floor(float(_primal_val(k)))
    return smf(Beta(d.r, fk + 1), q)
end

function MeasureBase.invsmf(d::NegativeBinomial, p::Real)
    isnan(p) && return NaN
    r = Float64(d.r)
    q = Float64(_negbinom_q_stop(d))
    (_ispos_real(r) && 0 < q <= 1) ||
        throw(DomainError(paramsof(d), "Invalid NegativeBinomial parameters"))
    p ≤ zero(p) && return 0
    p ≥ one(p) && return Inf
    isone(q) && return 0
    v = StatsFuns.nbinominvcdf(r, q, Float64(p))
    isfinite(v) || return v
    k = max(0, trunc(Int, round(v)))
    tol = 8 * eps(float(p))
    while k > 0 && smf(d, k - 1) ≥ p - tol
        k -= 1
    end
    while isfinite(smf(d, k)) && smf(d, k) < p - tol
        k += 1
    end
    return k
end

function MeasureBase.invsmf(d::NegativeBinomial, a::Real, Δp::Real)
    (isnan(a) || isnan(Δp)) && return NaN
    fa = smf(d, a)
    iszero(Δp) && return invsmf(d, fa)
    target = fa + Δp
    target ≤ zero(target) && return 0
    target ≥ one(target) && return Inf
    r = Float64(d.r)
    q = Float64(_negbinom_q_stop(d))
    isone(q) && return 0
    tc = Float64(clamp(target, zero(target), one(target)))
    v = StatsFuns.nbinominvcdf(r, q, tc)
    isfinite(v) || return v
    k = max(0, trunc(Int, round(v)))
    tol = 8 * eps(float(max(abs(fa), abs(Δp), abs(target))))
    while k > 0 && smf(d, k - 1) ≥ target - tol
        k -= 1
    end
    while isfinite(smf(d, k)) && smf(d, k) < target - tol
        k += 1
    end
    return k
end
