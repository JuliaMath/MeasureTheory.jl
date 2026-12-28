# Poisson distribution

export Poisson
import Base
using SpecialFunctions: loggamma

@parameterized Poisson()

@kwstruct Poisson()
@kwstruct Poisson(λ)

Poisson(λ) = Poisson((λ = λ,))

MeasureBase.mspace_flatsize(::Type{<:Poisson}) = ()
MeasureBase.mspace_elsize(::Type{<:Poisson}) = ()
massof(::Poisson) = static(1.0)
basemeasure(::Poisson) = Counting(BoundedInts(static(0), static(Inf)))

@inline function logdensity_def(d::Poisson{()}, y::T) where {T}
    _y = _nonneg(y)
    return _y - one(T) - loggamma(one(T) + _y)
end

@inline function logdensity_def(d::Poisson{(:λ,)}, y)
    _y = _nonneg(y)
    λ = d.λ
    return xlogy(_y, λ) - λ - loggamma(1 + _y)
end

@kwstruct Poisson(logλ)

@inline function logdensity_def(d::Poisson{(:logλ,)}, y)
    _y = _nonneg(y)
    return _y * d.logλ - exp(d.logλ) - loggamma(1 + _y)
end

Base.rand(rng::AbstractRNG, T::Type, ::Poisson{()}) = _dist_rand(rng, T, Dists.Poisson(1.0))
Base.rand(rng::AbstractRNG, T::Type, d::Poisson{(:λ,)}) = _dist_rand(rng, T, Dists.Poisson(d.λ))
function Base.rand(rng::AbstractRNG, T::Type, d::Poisson{(:logλ,)})
    _dist_rand(rng, T, Dists.Poisson(exp(d.logλ)))
end

@inline function insupportof(::Poisson, x)
    _isnonneg_int(x)
end
