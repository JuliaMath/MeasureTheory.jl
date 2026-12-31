# Bernoulli distribution

export Bernoulli
import Base

@parameterized Bernoulli(p)

@doc """
    Bernoulli()
    Bernoulli(p)
    Bernoulli(; kwargs...)

Bernoulli distribution on `{false, true}` (and `{0, 1}` for density evaluation)
with parameterizations:

- `Bernoulli()`: fair coin (`p = 0.5`)
- `Bernoulli(p)` / `Bernoulli(p = p)`: success probability `p ∈ [0, 1]`
- `Bernoulli(logitp = logitp)`: log-odds `logitp = log(p / (1 - p)) ∈ ℝ`
""" Bernoulli

@kwstruct Bernoulli()

@kwstruct Bernoulli(p)

@kwstruct Bernoulli(logitp)

@kwstruct Bernoulli(probitp)

MeasureBase.mspace_flatsize(::Type{<:Bernoulli}) = ()
MeasureBase.mspace_elsize(::Bernoulli) = ()
MeasureBase.massof(::Bernoulli) = static(1.0)
MeasureBase.basemeasure(::Bernoulli) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::Bernoulli) where {T} = true
MeasureBase.testvalue(::Type{T}, d::Bernoulli{(:p,)}) where {T} = !(d.p == 0)
MeasureBase.testvalue(::Type{T}, d::Bernoulli{(:logitp,)}) where {T} = !(d.logitp == -Inf)
MeasureBase.testvalue(::Type{T}, d::Bernoulli{(:probitp,)}) where {T} = !(d.probitp == -Inf)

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

@inline function MeasureBase.logdensity_def(d::Bernoulli{(:probitp,)}, y)
    z = d.probitp
    return y == true ? _probit_logp(z) : _probit_log1mp(z)
end

@inline _rand_u01(rng::AbstractRNG, ::Type{T}) where {T<:AbstractFloat} = rand(rng, T)
@inline _rand_u01(rng::AbstractRNG, ::Type) = rand(rng)

Base.rand(rng::AbstractRNG, ::Type{T}, d::Bernoulli{()}) where {T} = _rand_u01(rng, T) < 0.5

Base.rand(rng::AbstractRNG, ::Type{T}, d::Bernoulli{(:p,)}) where {T} = _rand_u01(rng, T) < d.p

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Bernoulli{(:logitp,)}) where {T}
    _rand_u01(rng, T) < logistic(d.logitp)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Bernoulli{(:probitp,)}) where {T}
    _rand_u01(rng, T) < Φ(d.probitp)
end

function MeasureBase.smf(b::Bernoulli, x)
    p0 = densityof(b, false)
    T = float(promote_type(typeof(p0), typeof(x)))
    isnan(x) && return T(NaN)
    x < zero(x) && return zero(T)
    x ≥ one(x) && return one(T)
    return convert(T, p0)
end

@inline _bernoulli_region(x) = x < zero(x) ? 0 : (x < one(x) ? 1 : 2)

function MeasureBase.smf(b::Bernoulli, x::Real, y::Real)
    T = float(typeof(densityof(b, false)))
    (isnan(x) || isnan(y)) && return T(NaN)
    rx = _bernoulli_region(x)
    ry = _bernoulli_region(y)
    rx == ry && return zero(T)
    if rx == 0 && ry == 1
        return T(densityof(b, false))
    elseif rx == 1 && ry == 0
        return -T(densityof(b, false))
    elseif rx == 1 && ry == 2
        return T(densityof(b, true))
    elseif rx == 2 && ry == 1
        return -T(densityof(b, true))
    elseif rx == 0 && ry == 2
        return one(T)
    else
        return -one(T)
    end
end

Statistics.mean(::Bernoulli{()}) = 0.5
Statistics.mean(d::Bernoulli{(:p,)}) = d.p
Statistics.mean(d::Bernoulli{(:logitp,)}) = logistic(d.logitp)
Statistics.mean(d::Bernoulli{(:probitp,)}) = Φ(d.probitp)
function Statistics.var(d::Bernoulli)
    p = mean(d)
    p * (one(p) - p)
end
Statistics.var(d::Bernoulli{(:logitp,)}) = logistic(d.logitp) * logistic(-d.logitp)
Statistics.var(d::Bernoulli{(:probitp,)}) = Φ(d.probitp) * Φ(-d.probitp)
Statistics.std(d::Bernoulli) = sqrt(var(d))

function MeasureBase.invsmf(b::Bernoulli, p)
    isnan(p) && return oftype(float(p), NaN)
    p0 = densityof(b, false)
    return p ≤ p0 ? 0 : 1
end

function MeasureBase.invsmf(b::Bernoulli, a, Δp)
    (isnan(a) || isnan(Δp)) && return float(promote_type(typeof(a), typeof(Δp)))(NaN)
    p0 = densityof(b, false)
    if a < zero(a)
        tol = min(2 * eps(float(p0)), p0 / 2)
        return Δp ≤ p0 + tol ? 0 : 1
    elseif a < one(a)
        iszero(Δp) && return iszero(p0) ? 1 : 0
        return Δp > zero(Δp) ? 1 : 0
    else
        p1 = densityof(b, true)
        iszero(Δp) && return iszero(p1) ? 0 : 1
        tol = min(2 * eps(float(p1)), p1 / 2)
        return Δp ≤ -p1 + tol ? 0 : 1
    end
end
