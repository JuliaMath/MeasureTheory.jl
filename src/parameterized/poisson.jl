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
    return _mul_logp(_y, d.logλ) - exp(d.logλ) - lg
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

Statistics.mean(::Poisson{()}) = 1.0
Statistics.var(::Poisson{()}) = 1.0
Statistics.std(::Poisson{()}) = 1.0

Statistics.mean(d::Poisson{(:λ,)}) = d.λ
Statistics.var(d::Poisson{(:λ,)}) = d.λ
Statistics.std(d::Poisson{(:λ,)}) = sqrt(d.λ)

Statistics.mean(d::Poisson{(:logλ,)}) = exp(d.logλ)
Statistics.var(d::Poisson{(:logλ,)}) = exp(d.logλ)
Statistics.std(d::Poisson{(:logλ,)}) = exp(d.logλ / 2)

convolve(μ::Poisson, ν::Poisson) = Poisson(mean(μ) + mean(ν))

function MeasureBase.smf(d::Poisson, x)
    λ = mean(d)
    if _is_ad_dual(λ) || _is_ad_dual(x)
        T = float(promote_type(typeof(λ), typeof(x)))
        isnan(x) && return convert(T, NaN)
        x < zero(x) && return zero(T)
        isinf(x) && return one(T)
        kmax = trunc(Int, floor(x))
        acc = zero(T)
        for k in 0:kmax
            acc += exp(DensityInterface.logdensityof(d, k))
        end
        return clamp(acc, zero(T), one(T))
    end
    return Dists.cdf(distproxy(d), x)
end

function MeasureBase.invsmf(d::Poisson, p::Real)
    isnan(p) && return NaN
    p ≤ zero(p) && return 0
    p ≥ one(p) && return Statistics.quantile(distproxy(d), one(p))
    q = Statistics.quantile(distproxy(d), p)
    isfinite(q) || return q
    k = Int(q)
    tol = 8 * eps(float(p))
    while k > 0 && smf(d, k - 1) ≥ p - tol
        k -= 1
    end
    while isfinite(smf(d, k)) && smf(d, k) < p - tol
        k += 1
    end
    return k
end

function MeasureBase.invsmf(d::Poisson, a::Real, Δp::Real)
    (isnan(a) || isnan(Δp)) && return NaN
    fa = smf(d, a)
    iszero(Δp) && return invsmf(d, fa)
    target = fa + Δp
    target ≤ zero(target) && return 0
    target ≥ one(target) && return Statistics.quantile(distproxy(d), one(target))
    q = Statistics.quantile(distproxy(d), clamp(target, zero(target), one(target)))
    isfinite(q) || return q
    k = Int(q)
    tol = 8 * eps(float(max(abs(fa), abs(Δp), abs(target))))
    while k > 0 && smf(d, k - 1) ≥ target - tol
        k -= 1
    end
    while isfinite(smf(d, k)) && smf(d, k) < target - tol
        k += 1
    end
    return k
end
