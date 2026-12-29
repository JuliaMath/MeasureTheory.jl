# Poisson distribution

export Poisson
import Base
using SpecialFunctions: loggamma

@parameterized Poisson(λ)

@kwstruct Poisson()
@kwstruct Poisson(λ)

MeasureBase.mspace_flatsize(::Type{<:Poisson}) = ()
MeasureBase.mspace_elsize(::Poisson) = ()
MeasureBase.massof(::Poisson) = static(1.0)
MeasureBase.basemeasure(::Poisson) = Counting(BoundedInts(static(0), static(Inf)))

@inline function MeasureBase.logdensity_def(d::Poisson{()}, y::T) where {T}
    _y = _nonneg(y)
    return -one(float(T)) - loggamma(one(T) + _y)
end

@inline function MeasureBase.logdensity_def(d::Poisson{(:λ,)}, y)
    _y = _nonneg(y)
    λ = d.λ
    lg = loggamma(1 + _y)
    lg isa Real && isinf(lg) && λ isa Real && isfinite(λ) && return oftype(lg, -Inf)
    return _xlogy(_y, λ) - λ - lg
end

@kwstruct Poisson(logλ)

@inline function MeasureBase.logdensity_def(d::Poisson{(:logλ,)}, y)
    _y = _nonneg(y)
    lg = loggamma(1 + _y)
    lg isa Real && isinf(lg) && d.logλ isa Real && isfinite(d.logλ) && return oftype(lg, -Inf)
    return _y * d.logλ - exp(d.logλ) - lg
end

Base.rand(rng::AbstractRNG, T::Type, ::Poisson{()}) = _dist_rand(rng, T, Dists.Poisson(1.0))
Base.rand(rng::AbstractRNG, T::Type, d::Poisson{(:λ,)}) = _dist_rand(rng, T, Dists.Poisson(d.λ))
function Base.rand(rng::AbstractRNG, T::Type, d::Poisson{(:logλ,)})
    _dist_rand(rng, T, Dists.Poisson(exp(d.logλ)))
end

@inline function MeasureBase.insupportof(::Poisson, x)
    _isnonneg_int(x)
end

distproxy(::Poisson{()}) = Dists.Poisson(1.0)
distproxy(d::Poisson{(:λ,)}) = Dists.Poisson(d.λ)
distproxy(d::Poisson{(:logλ,)}) = Dists.Poisson(exp(d.logλ))

MeasureBase.smf(d::Poisson, x) = Dists.cdf(distproxy(d), x)
MeasureBase.invsmf(d::Poisson, p) = Statistics.quantile(distproxy(d), p)
