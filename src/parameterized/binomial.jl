# Binomial distribution

export Binomial
import Base
import StatsFuns
using SpecialFunctions

@parameterized Binomial(n, p)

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

MeasureBase.mspace_flatsize(::Type{<:Binomial}) = ()
MeasureBase.mspace_elsize(::Binomial) = ()
MeasureBase.massof(::Binomial) = static(1.0)
MeasureBase.basemeasure(d::Binomial) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::Binomial) where {T} = 0
MeasureBase.testvalue(::Type{T}, d::Binomial{(:n, :p)}) where {T} = d.p == 1 ? d.n : 0

@kwstruct Binomial()

@inline function MeasureBase.logdensity_def(d::Binomial{()}, y)
    return -logtwo
end

@inline function MeasureBase.insupportof(d::Binomial{()}, x)
    _isnonneg_int(x) && x ≤ 1
end

Base.rand(rng::AbstractRNG, ::Type{T}, ::Binomial{()}) where {T} = Int(rand(rng, Bool))

Binomial(n) = Binomial(n, 0.5)

###############################################################################
@kwstruct Binomial(n, p)

@inline function MeasureBase.insupportof(d::Binomial, x)
    _isnonneg_int(x) && x ≤ d.n
end

@inline function MeasureBase.logdensity_def(d::Binomial{(:n, :p)}, y)
    (n, p) = (d.n, d.p)
    _y = _clamp_count(y, n)
    return -log1p(n) - logbeta(n - _y + 1, _y + 1) + _xlogy(_y, p) + _xlog1py(n - _y, -p)
end

function Base.rand(
    rng::AbstractRNG,
    ::Type{T},
    d::Binomial{(:n, :p)},
) where {T}
    return _rand_binomial(rng, d.n, d.p)
end

###############################################################################
@kwstruct Binomial(n, logitp)

@inline function MeasureBase.logdensity_def(d::Binomial{(:n, :logitp)}, y)
    n = d.n
    x = d.logitp
    _y = _clamp_count(y, n)
    return -log1p(n) - logbeta(n - _y + 1, _y + 1) +
           _mul_logp(_y, -_log1pexp(-x)) +
           _mul_logp(n - _y, -_log1pexp(x))
end

function Base.rand(
    rng::AbstractRNG,
    ::Type{T},
    d::Binomial{(:n, :logitp)},
) where {T}
    return _rand_binomial(rng, d.n, logistic(d.logitp))
end

###############################################################################
@kwstruct Binomial(n, probitp)

@inline function MeasureBase.logdensity_def(d::Binomial{(:n, :probitp)}, y)
    n = d.n
    z = d.probitp
    _y = _clamp_count(y, n)
    return -log1p(n) - logbeta(n - _y + 1, _y + 1) +
           _mul_logp(_y, _probit_logp(z)) +
           _mul_logp(n - _y, _probit_log1mp(z))
end

function Base.rand(
    rng::AbstractRNG,
    ::Type{T},
    d::Binomial{(:n, :probitp)},
) where {T}
    return _rand_binomial(rng, d.n, Φ(d.probitp))
end

@inline _binomial_n(::Binomial{()}) = 1
@inline _binomial_n(d::Binomial) = d.n

@inline _binomial_prob(::Binomial{()}) = 0.5
@inline _binomial_prob(d::Binomial{(:n, :p)}) = d.p
@inline _binomial_prob(d::Binomial{(:n, :logitp)}) = logistic(d.logitp)
@inline _binomial_prob(d::Binomial{(:n, :probitp)}) = Φ(d.probitp)

Statistics.mean(::Binomial{()}) = 0.5
Statistics.var(::Binomial{()}) = 0.25
Statistics.mean(d::Binomial{(:n, :p)}) = d.n * d.p
Statistics.var(d::Binomial{(:n, :p)}) = d.n * d.p * (one(d.p) - d.p)
Statistics.mean(d::Binomial{(:n, :logitp)}) = d.n * logistic(d.logitp)
function Statistics.var(d::Binomial{(:n, :logitp)})
    p = logistic(d.logitp)
    return d.n * p * logistic(-d.logitp)
end
Statistics.mean(d::Binomial{(:n, :probitp)}) = d.n * Φ(d.probitp)
Statistics.var(d::Binomial{(:n, :probitp)}) = d.n * Φ(d.probitp) * Φ(-d.probitp)
Statistics.std(d::Binomial) = sqrt(var(d))

function MeasureBase.smf(μ::Binomial, k)
    p = _binomial_prob(μ)
    n = _binomial_n(μ)
    T = float(promote_type(typeof(p), typeof(k)))
    isnan(k) && return T(NaN)
    _primal_val(k) < 0 && return zero(T)
    _primal_val(k) ≥ n && return one(T)
    iszero(_primal_val(p)) && !_is_ad_dual(p) && return one(T)
    isone(_primal_val(p)) && !_is_ad_dual(p) && return zero(T)
    fk = floor(_primal_val(k))
    return MeasureBase.csmf(Beta(fk + 1, n - fk), p)
end

function MeasureBase.invsmf(d::Binomial, p::Real)
    isnan(p) && return NaN
    n = trunc(Int, _binomial_n(d))
    prob = Float64(_binomial_prob(d))
    p ≤ zero(p) && return 0
    p ≥ one(p) && return n
    iszero(prob) && return 0
    isone(prob) && return n
    k = clamp(trunc(Int, round(StatsFuns.binominvcdf(n, prob, Float64(p)))), 0, n)
    tol = 8 * eps(float(p))
    while k > 0 && smf(d, k - 1) ≥ p - tol
        k -= 1
    end
    while k < n && smf(d, k) < p - tol
        k += 1
    end
    return k
end

function MeasureBase.invsmf(d::Binomial, a::Real, Δp::Real)
    (isnan(a) || isnan(Δp)) && return NaN
    fa = smf(d, a)
    iszero(Δp) && return invsmf(d, fa)
    n = trunc(Int, _binomial_n(d))
    prob = Float64(_binomial_prob(d))
    target = fa + Δp
    target ≤ zero(target) && return 0
    target ≥ one(target) && return n
    iszero(prob) && return 0
    isone(prob) && return n
    tc = Float64(clamp(target, zero(target), one(target)))
    k = clamp(trunc(Int, round(StatsFuns.binominvcdf(n, prob, tc))), 0, n)
    tol = 8 * eps(float(max(abs(fa), abs(Δp), abs(target))))
    while k > 0 && smf(d, k - 1) ≥ target - tol
        k -= 1
    end
    while k < n && smf(d, k) < target - tol
        k += 1
    end
    return k
end
