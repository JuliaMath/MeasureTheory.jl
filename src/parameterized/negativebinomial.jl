# NegativeBinomial distribution

export NegativeBinomial
import Base

@parameterized NegativeBinomial(r, p)

MeasureBase.mspace_flatsize(::Type{<:NegativeBinomial}) = ()
MeasureBase.mspace_elsize(::NegativeBinomial) = ()
MeasureBase.massof(::NegativeBinomial) = static(1.0)
MeasureBase.insupportof(::NegativeBinomial, x) = _isnonneg_int(x)

MeasureBase.basemeasure(::NegativeBinomial) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::NegativeBinomial) where {T} = 0

function Base.rand(rng::AbstractRNG, ::Type{T}, d::NegativeBinomial) where {T}
    _dist_rand(rng, T, distproxy(d))
end

###############################################################################
@kwstruct NegativeBinomial(r, p)

NegativeBinomial(n) = NegativeBinomial(n, 0.5)

@inline function MeasureBase.logdensity_def(d::NegativeBinomial{(:r, :p)}, y)
    (r, p) = (d.r, d.p)
    _y = _nonneg(y)
    return -log(_y + r) - logbeta(r, _y + 1) + _xlogy(_y, p) + _xlog1py(r, -p)
end

distproxy(d::NegativeBinomial{(:r, :p)}) = Dists.NegativeBinomial(d.r, one(d.p) - d.p)

###############################################################################
@kwstruct NegativeBinomial(r, logitp)

@inline function MeasureBase.logdensity_def(d::NegativeBinomial{(:r, :logitp)}, y)
    (r, logitp) = (d.r, d.logitp)
    _y = _nonneg(y)
    return -log(_y + r) - logbeta(r, _y + 1) +
           _mul_logp(_y, -_log1pexp(-logitp)) +
           _mul_logp(r, -_log1pexp(logitp))
end

distproxy(d::NegativeBinomial{(:r, :logitp)}) = Dists.NegativeBinomial(d.r, logistic(-d.logitp))

###############################################################################
@kwstruct NegativeBinomial(r, λ)
# mean λ, as in Poisson
# Converges to Poisson as r→∞

@inline function MeasureBase.logdensity_def(d::NegativeBinomial{(:r, :λ)}, y)
    (r, λ) = (d.r, d.λ)
    _y = _nonneg(y)
    s = r + λ
    return -log(_y + r) - logbeta(r, _y + 1) + _xlogy(_y, λ / s) + _xlogy(r, r / s)
end

function distproxy(d::NegativeBinomial{(:r, :λ)})
    p_dists = d.r / (d.r + d.λ)
    return Dists.NegativeBinomial(d.r, p_dists)
end

# # https://en.wikipedia.org/wiki/Negative_binomial_distribution#Gamma%E2%80%93Poisson_mixture
# function Base.rand(rng::AbstractRNG, d::NegativeBinomial{(:r,:λ)})
#     r = d.r
#     λ = d.λ
#     μ = rand(rng, Dists.Gamma(r, λ/r))
#     return rand(rng, Dists.Poisson(μ))
# end

###############################################################################
@kwstruct NegativeBinomial(r, logλ)

@inline function MeasureBase.logdensity_def(d::NegativeBinomial{(:r, :logλ)}, y)
    (r, logλ) = (d.r, d.logλ)
    _y = _nonneg(y)
    logr = log(r)
    return -log(_y + r) - logbeta(r, _y + 1) +
           _mul_logp(_y, -_log1pexp(logr - logλ)) +
           _mul_logp(r, -_log1pexp(logλ - logr))
end

function distproxy(d::NegativeBinomial{(:r, :logλ)})
    λ = exp(d.logλ)
    p_dists = d.r / (d.r + λ)
    return Dists.NegativeBinomial(d.r, p_dists)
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

###############################################################################
