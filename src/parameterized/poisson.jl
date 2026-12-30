# Poisson distribution

export Poisson
import Base
using SpecialFunctions: loggamma

@parameterized Poisson(λ)

@doc """
    Poisson()
    Poisson(λ)
    Poisson(; kwargs...)

Poisson count distribution on `{0, 1, 2, ...}` supporting:

- `Poisson()`: unit rate (`λ = 1`)
- `Poisson(λ)` / `Poisson(λ = λ)`: mean / rate `λ ≥ 0`
- `Poisson(logλ = logλ)`: log-rate `logλ ∈ ℝ`
""" Poisson

@kwstruct Poisson()
@kwstruct Poisson(λ)

MeasureBase.mspace_flatsize(::Type{<:Poisson}) = ()
MeasureBase.mspace_elsize(::Poisson) = ()
MeasureBase.massof(::Poisson) = static(1.0)
MeasureBase.basemeasure(::Poisson) = Counting(BoundedInts(static(0), static(Inf)))

@inline function MeasureBase.logdensity_def(d::Poisson{()}, y::T) where {T}
    _y = _nonneg(y)
    return -one(float(T)) - loggamma(_succ(_y))
end

@inline function MeasureBase.logdensity_def(d::Poisson{(:λ,)}, y)
    _y = _nonneg(y)
    λ = d.λ
    lg = loggamma(_succ(_y))
    lg isa Real && isinf(lg) && λ isa Real && isfinite(λ) && return oftype(lg, -Inf)
    return _xlogy(_y, λ) - λ - lg
end

@kwstruct Poisson(logλ)

@inline function MeasureBase.logdensity_def(d::Poisson{(:logλ,)}, y)
    _y = _nonneg(y)
    lg = loggamma(_succ(_y))
    lg isa Real && isinf(lg) && d.logλ isa Real && isfinite(d.logλ) && return oftype(lg, -Inf)
    return _mul_logp(_y, d.logλ) - exp(d.logλ) - lg
end

Base.rand(rng::AbstractRNG, ::Type{T}, ::Poisson{()}) where {T} = _rand_poisson(rng, 1.0)
Base.rand(rng::AbstractRNG, ::Type{T}, d::Poisson{(:λ,)}) where {T} = _rand_poisson(rng, d.λ)
function Base.rand(rng::AbstractRNG, ::Type{T}, d::Poisson{(:logλ,)}) where {T}
    return _rand_poisson(rng, exp(d.logλ))
end

@inline function MeasureBase.insupportof(::Poisson, x)
    _isnonneg_int(x)
end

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
    T = float(promote_type(typeof(λ), typeof(x)))
    isnan(x) && return convert(T, NaN)
    _primal_val(x) < 0 && return zero(T)
    isinf(_primal_val(x)) && return one(T)
    if _is_ad_dual(λ) || _is_ad_dual(x)
        # terms this far above the mean vanish
        λp = _primal_val(λ)
        kmax = trunc(Int, min(floor(_primal_val(x)), λp + 50 * sqrt(λp) + 200))
        acc = zero(T)
        for k in 0:kmax
            acc += exp(DensityInterface.logdensityof(d, k))
        end
        return clamp(acc, zero(T), one(T))
    end
    iszero(λ) && return one(T)
    return convert(T, StatsFuns.poiscdf(λ, floor(float(x))))
end

function MeasureBase.invsmf(d::Poisson, p::Real)
    isnan(p) && return NaN
    λ = Float64(mean(d))
    _isnonneg_real(λ) || throw(DomainError(λ, "Invalid Poisson rate λ"))
    p ≤ zero(p) && return 0
    p ≥ one(p) && return Inf
    iszero(λ) && return 0
    q = StatsFuns.poisinvcdf(λ, Float64(p))
    isfinite(q) || return q
    k = max(0, trunc(Int, round(q)))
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
    target ≥ one(target) && return Inf
    λ = Float64(mean(d))
    iszero(λ) && return 0
    q = StatsFuns.poisinvcdf(λ, Float64(clamp(target, zero(target), one(target))))
    isfinite(q) || return q
    k = max(0, trunc(Int, round(q)))
    tol = 8 * eps(float(max(abs(fa), abs(Δp), abs(target))))
    while k > 0 && smf(d, k - 1) ≥ target - tol
        k -= 1
    end
    while isfinite(smf(d, k)) && smf(d, k) < target - tol
        k += 1
    end
    return k
end
