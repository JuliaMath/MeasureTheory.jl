# Bernoulli distribution

export Bernoulli
import Base

@parameterized Bernoulli(p)

@kwstruct Bernoulli()

@kwstruct Bernoulli(p)

@kwstruct Bernoulli(logitp)

MeasureBase.mspace_flatsize(::Type{<:Bernoulli}) = ()
MeasureBase.mspace_elsize(::Bernoulli) = ()
MeasureBase.massof(::Bernoulli) = static(1.0)
MeasureBase.basemeasure(::Bernoulli) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::Bernoulli) where {T} = true
MeasureBase.testvalue(::Type{T}, d::Bernoulli{(:p,)}) where {T} = !(d.p == 0)

MeasureBase.insupportof(::Bernoulli, x) = x isa Real && (x == true || x == false)

@inline function MeasureBase.logdensity_def(d::Bernoulli{(:p,)}, y)
    p = d.p
    y == true ? log(p) : log1p(-p)
end

@inline function MeasureBase.logdensity_def(d::Bernoulli{()}, y)
    return -logtwo
end

@inline function MeasureBase.logdensity_def(d::Bernoulli{(:logitp,)}, y)
    x = d.logitp
    return y == true ? -_log1pexp(-x) : -_log1pexp(x)
end

Base.rand(rng::AbstractRNG, T::Type, d::Bernoulli{()}) = rand(rng, T) < one(T) / 2

Base.rand(rng::AbstractRNG, T::Type, d::Bernoulli{(:p,)}) = rand(rng, T) < d.p

function Base.rand(rng::AbstractRNG, T::Type, d::Bernoulli{(:logitp,)})
    rand(rng, T) < logistic(d.logitp)
end

function MeasureBase.smf(b::Bernoulli, x)
    p0 = densityof(b, false)
    x < zero(x) && return zero(p0)
    x ≥ one(x) && return one(p0)
    return p0
end

Statistics.mean(::Bernoulli{()}) = 0.5
Statistics.mean(d::Bernoulli{(:p,)}) = d.p
Statistics.mean(d::Bernoulli{(:logitp,)}) = logistic(d.logitp)
function Statistics.var(d::Bernoulli)
    p = mean(d)
    p * (one(p) - p)
end

function MeasureBase.invsmf(b::Bernoulli, p)
    p0 = densityof(b, false)
    p ≤ p0 ? 0 : 1
end

function MeasureBase.invsmf(b::Bernoulli, a, Δp)
    p0 = densityof(b, false)
    if a < zero(a)
        return Δp ≤ p0 ? 0 : 1
    elseif a < one(a)
        iszero(Δp) && return iszero(p0) ? 1 : 0
        return Δp > zero(Δp) ? 1 : 0
    else
        iszero(Δp) && return iszero(densityof(b, true)) ? 0 : 1
        return Δp ≤ p0 - one(p0) ? 0 : 1
    end
end

distproxy(::Bernoulli{()}) = Dists.Bernoulli(0.5)
distproxy(d::Bernoulli{(:p,)}) = Dists.Bernoulli(d.p)
distproxy(d::Bernoulli{(:logitp,)}) = Dists.Bernoulli(logistic(d.logitp))
