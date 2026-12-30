# Binomial distribution

export Binomial
import Base
import StatsFuns
using SpecialFunctions

probit(p) = Φinv(p)

@inline _probit_logp(z::Real) = StatsFuns.normlogcdf(z)
@inline _probit_logp(z) = log(Φ(z))
@inline _probit_log1mp(z::Real) = StatsFuns.normlogccdf(z)
@inline _probit_log1mp(z) = log(Φ(-z))

@parameterized Binomial(n, p)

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
    _dist_rand(rng, T, Dists.Binomial(d.n, d.p))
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
    _dist_rand(rng, T, Dists.Binomial(d.n, logistic(d.logitp)))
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
    _dist_rand(rng, T, Dists.Binomial(d.n, Φ(d.probitp)))
end

distproxy(::Binomial{()}) = Dists.Binomial(1, 0.5)
distproxy(d::Binomial{(:n, :p),Tuple{I,A}}) where {I<:Integer,A} = Dists.Binomial(d.n, d.p)

function distproxy(d::Binomial{(:n, :logitp),Tuple{I,A}}) where {I<:Integer,A}
    Dists.Binomial(d.n, logistic(d.logitp))
end

function distproxy(d::Binomial{(:n, :probitp),Tuple{I,A}}) where {I<:Integer,A}
    Dists.Binomial(d.n, Φ(d.probitp))
end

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

function MeasureBase.smf(μ::Binomial{(:n, :p)}, k)
    T = float(promote_type(typeof(μ.p), typeof(k)))
    isnan(k) && return T(NaN)
    k < 0 && return zero(T)
    k ≥ μ.n && return one(T)

    fk = floor(k)
    α = fk + 1
    β = μ.n - fk

    return csmf(Beta(α, β), μ.p)
end

function _tail_smf(μ::Binomial{(:n, :p)}, k)
    T = float(promote_type(typeof(μ.p), typeof(k)))
    isnan(k) && return T(NaN)
    k < 0 && return one(T)
    k ≥ μ.n && return zero(T)

    fk = floor(k)
    α = fk + 1
    β = μ.n - fk

    return smf(Beta(α, β), μ.p)
end

MeasureBase.smf(d::Binomial, k) = Dists.cdf(distproxy(d), k)

_binomial_n(::Binomial{()}) = 1
_binomial_n(d::Binomial) = d.n

function MeasureBase.invsmf(d::Binomial, p::Real)
    isnan(p) && return NaN
    n = _binomial_n(d)
    p ≤ zero(p) && return 0
    p ≥ one(p) && return n
    k = Int(Statistics.quantile(distproxy(d), p))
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
    n = _binomial_n(d)
    target = fa + Δp
    target ≤ zero(target) && return 0
    target ≥ one(target) && return n
    k = Int(Statistics.quantile(distproxy(d), clamp(target, zero(target), one(target))))
    tol = 8 * eps(float(max(abs(fa), abs(Δp), abs(target))))
    while k > 0 && smf(d, k - 1) ≥ target - tol
        k -= 1
    end
    while k < n && smf(d, k) < target - tol
        k += 1
    end
    return k
end
