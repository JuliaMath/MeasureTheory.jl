# Bernoulli distribution

export Bernoulli
import Base
using StatsFuns: logistic

@parameterized Bernoulli()

@kwstruct Bernoulli()

@kwstruct Bernoulli(p)

@kwstruct Bernoulli(logitp)

Bernoulli(p) = Bernoulli((p = p,))

MeasureBase.mspace_flatsize(::Type{<:Bernoulli}) = ()
massof(::Bernoulli) = static(1.0)
basemeasure(::Bernoulli) = CountingBase()

testvalue(::Type{T}, ::Bernoulli) where {T} = true

insupportof(::Bernoulli, x) = x == true || x == false

@inline function logdensity_def(d::Bernoulli{(:p,)}, y)
    p = d.p
    y == true ? log(p) : log1p(-p)
end

@inline function logdensity_def(d::Bernoulli{()}, y)
    return -logtwo
end

@inline function logdensity_def(d::Bernoulli{(:logitp,)}, y)
    x = d.logitp
    return y * x - log1pexp(x)
end

Base.rand(rng::AbstractRNG, T::Type, d::Bernoulli{()}) = rand(rng, T) < one(T) / 2

Base.rand(rng::AbstractRNG, T::Type, d::Bernoulli{(:p,)}) = rand(rng, T) < d.p

function Base.rand(rng::AbstractRNG, T::Type, d::Bernoulli{(:logitp,)})
    rand(rng, T) < logistic(d.logitp)
end

function smf(b::B, x::X) where {B<:Bernoulli,X}
    T = Core.Compiler.return_type(densityof, Tuple{B,X})
    x < zero(x) && return zero(T)
    x ≥ one(x) && return one(T)
    return densityof(b, zero(x))
end

mean(::Bernoulli{()}) = 0.5
mean(d::Bernoulli{(:p,)}) = d.p
mean(d::Bernoulli{(:logitp,)}) = logistic(d.logitp)
function var(d::Bernoulli)
    p = mean(d)
    p * (one(p) - p)
end

function invsmf(b::Bernoulli, p)
    p0 = densityof(b, 0)
    p ≤ p0 ? 0 : 1
end

function invsmf(b::Bernoulli, a, Δp)
    iszero(Δp) && return invsmf(b, smf(b, a))
    Δp > zero(Δp) ? 1 : 0
end

proxy(d::Bernoulli{(:p,)}) = Dists.Bernoulli(d.p)
proxy(d::Bernoulli{(:logitp,)}) = Dists.Bernoulli(logistic(d.logitp))
