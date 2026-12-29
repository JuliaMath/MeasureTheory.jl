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

@inline function _binom_mul_logp(k::Number, lp::Number)
    iszero(k) && isinf(lp) ? zero(promote_type(typeof(k), typeof(lp))) : k * lp
end
@inline _binom_mul_logp(k, lp) = k * lp

@parameterized Binomial(n, p)

MeasureBase.mspace_flatsize(::Type{<:Binomial}) = ()
MeasureBase.mspace_elsize(::Type{<:Binomial}) = ()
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
           _binom_mul_logp(_y, -_log1pexp(-x)) +
           _binom_mul_logp(n - _y, -_log1pexp(x))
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
           _binom_mul_logp(_y, _probit_logp(z)) +
           _binom_mul_logp(n - _y, _probit_log1mp(z))
end

function Base.rand(
    rng::AbstractRNG,
    ::Type{T},
    d::Binomial{(:n, :probitp)},
) where {T}
    _dist_rand(rng, T, Dists.Binomial(d.n, Φ(d.probitp)))
end

MeasureBase.proxy(d::Binomial{(:n, :p),Tuple{I,A}}) where {I<:Integer,A} = Dists.Binomial(d.n, d.p)

function MeasureBase.proxy(d::Binomial{(:n, :logitp),Tuple{I,A}}) where {I<:Integer,A}
    Dists.Binomial(d.n, logistic(d.logitp))
end

function MeasureBase.proxy(d::Binomial{(:n, :probitp),Tuple{I,A}}) where {I<:Integer,A}
    Dists.Binomial(d.n, Φ(d.probitp))
end

function MeasureBase.smf(μ::Binomial{(:n, :p)}, k)
    α = max(0, floor(k) + 1)
    β = max(0, μ.n - floor(k))

    beta_smf = smf(Beta(α, β), μ.p)
    one(beta_smf) - beta_smf
end
