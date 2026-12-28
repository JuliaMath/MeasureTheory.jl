# NegativeBinomial distribution

export NegativeBinomial
import Base

@parameterized NegativeBinomial(r, p)

MeasureBase.mspace_flatsize(::Type{<:NegativeBinomial}) = ()
MeasureBase.mspace_elsize(::Type{<:NegativeBinomial}) = ()
massof(::NegativeBinomial) = static(1.0)
insupportof(::NegativeBinomial, x) = _isnonneg_int(x)

basemeasure(::NegativeBinomial) = CountingBase()

testvalue(::Type{T}, ::NegativeBinomial) where {T} = 0

function Base.rand(rng::AbstractRNG, ::Type{T}, d::NegativeBinomial) where {T}
    _dist_rand(rng, T, proxy(d))
end

###############################################################################
@kwstruct NegativeBinomial(r, p)

NegativeBinomial(n) = NegativeBinomial(n, 0.5)

@inline function logdensity_def(d::NegativeBinomial{(:r, :p)}, y)
    (r, p) = (d.r, d.p)
    _y = _nonneg(y)
    return -log(_y + r) - logbeta(r, _y + 1) + _xlogy(_y, p) + _xlog1py(r, -p)
end

proxy(d::NegativeBinomial{(:r, :p)}) = Dists.NegativeBinomial(d.r, d.p)

###############################################################################
@kwstruct NegativeBinomial(r, logitp)

@inline function logdensity_def(d::NegativeBinomial{(:r, :logitp)}, y)
    (r, logitp) = (d.r, d.logitp)
    _y = _nonneg(y)
    return -log(_y + r) - logbeta(r, _y + 1) - _y * _log1pexp(-logitp) - r * _log1pexp(logitp)
end

proxy(d::NegativeBinomial{(:r, :logitp)}) = Dists.NegativeBinomial(d.r, logistic(d.logitp))

###############################################################################
@kwstruct NegativeBinomial(r, λ)
# mean λ, as in Poisson
# Converges to Poisson as r→∞

@inline function logdensity_def(d::NegativeBinomial{(:r, :λ)}, y)
    (r, λ) = (d.r, d.λ)
    _y = _nonneg(y)
    return -log(_y + r) - logbeta(r, _y + 1) + _xlogy(_y, λ) + _xlogx(r) - _xlogy(_y + r, r + λ)
end

function proxy(d::NegativeBinomial{(:r, :λ)})
    p = d.λ / (d.r + d.λ)
    return Dists.NegativeBinomial(d.r, p)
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

@inline function logdensity_def(d::NegativeBinomial{(:r, :logλ)}, y)
    (r, logλ) = (d.r, d.logλ)
    _y = _nonneg(y)
    λ = exp(logλ)
    return -log(_y + r) - logbeta(r, _y + 1) + _y * logλ + _xlogx(r) - _xlogy(_y + r, r + λ)
end

function proxy(d::NegativeBinomial{(:r, :logλ)})
    λ = exp(d.logλ)
    p = λ / (d.r + λ)
    return Dists.NegativeBinomial(d.r, p)
end

###############################################################################
