# Location and scale parameters

struct UnitScale end

struct Scale{T}
    σ::T
end

struct Rate{T}
    λ::T
end

struct LogScale{T}
    logσ::T
end

struct LogRate{T}
    logλ::T
end

struct Variance{T}
    σ²::T
end

struct Precision{T}
    τ::T
end

"""
    scaleof(d)

The scale of `d`, which can be given as `σ`, as its inverse `λ`, or as the log of either one. A variance `σ²` and a
precision `τ` are the squares of a scale and of its inverse. Functions of a scale `s` avoid needless conversions:

- `scaled(s, z)` multiplies by the scale, and `unscaled(s, x)` divides by it.
- `logscale(s)` is its log.
- `scalevalue(s)` is the scale itself, and `scalesquared(s)` its square.
- `valid_scale(s)` says whether it's a positive number.
"""
function scaleof end

# `haskey` is known to the compiler here, so only one branch is left
@inline function scaleof(d::MeasureFamily)
    par = paramsof(d)
    haskey(par, :σ) && return Scale(par.σ)
    haskey(par, :λ) && return Rate(par.λ)
    haskey(par, :logσ) && return LogScale(par.logσ)
    haskey(par, :logλ) && return LogRate(par.logλ)
    haskey(par, :σ²) && return Variance(par.σ²)
    haskey(par, :τ) && return Precision(par.τ)
    return UnitScale()
end

"`μ`, or `false` without that parameter, which is the additive identity for every number type"
@inline locationof(d::MeasureFamily) = (par = paramsof(d); haskey(par, :μ) ? par.μ : false)

@inline scaled(::UnitScale, z) = z
@inline scaled(s::Scale, z) = z * s.σ
@inline scaled(s::Rate, z) = z / s.λ
@inline scaled(s::LogScale, z) = z * exp(s.logσ)
@inline scaled(s::LogRate, z) = z * exp(-s.logλ)
@inline scaled(s::Variance, z) = z * sqrt(s.σ²)
@inline scaled(s::Precision, z) = z / sqrt(s.τ)

@inline unscaled(::UnitScale, x) = x
@inline unscaled(s::Scale, x) = x / s.σ
@inline unscaled(s::Rate, x) = x * s.λ
@inline unscaled(s::LogScale, x) = _mul_nonneg_rate(x, exp(-s.logσ))
@inline unscaled(s::LogRate, x) = _mul_nonneg_rate(x, exp(s.logλ))
@inline unscaled(s::Variance, x) = x / sqrt(s.σ²)
@inline unscaled(s::Precision, x) = x * sqrt(s.τ)

# `x / σ` and its logarithm, for a density on the positive numbers. The first can round to 0 or Inf, but then the second is
# still accurate.
@inline function unscaled_with_log(s, x)
    _x = _pos(x)
    y = unscaled(s, _x)
    v = _primal_val(y)
    return (y, floatmin(v) ≤ v ≤ floatmax(v) ? log(y) : log(_x) - logscale(s))
end

@inline logscale(::UnitScale) = false
@inline logscale(s::Scale) = log(s.σ)
@inline logscale(s::Rate) = -log(s.λ)
@inline logscale(s::LogScale) = s.logσ
@inline logscale(s::LogRate) = -s.logλ
@inline logscale(s::Variance) = log(s.σ²) / 2
@inline logscale(s::Precision) = -log(s.τ) / 2

@inline scalevalue(::UnitScale) = true
@inline scalevalue(s) = scaled(s, true)

@inline scalesquared(::UnitScale) = true
@inline scalesquared(s) = float(scalevalue(s))^2
@inline scalesquared(s::Variance) = s.σ²
@inline scalesquared(s::Precision) = inv(s.τ)

@inline ratevalue(::UnitScale) = true
@inline ratevalue(s) = unscaled(s, true)

@inline valid_scale(::UnitScale) = true
@inline valid_scale(s::Union{Scale,Rate,Variance,Precision}) = _ispos_real(getfield(s, 1))
@inline valid_scale(s::Union{LogScale,LogRate}) = _isfinite_real(getfield(s, 1))

# An equal scale that needs neither `exp` nor `sqrt` for each point
@inline simplified(s::Union{UnitScale,Scale,Rate}) = s
@inline simplified(s::LogScale) = Rate(exp(-s.logσ))
@inline simplified(s::LogRate) = Rate(exp(s.logλ))
@inline simplified(s::Variance) = Scale(sqrt(s.σ²))
@inline simplified(s::Precision) = Rate(sqrt(s.τ))

"""
    with_scale(P, k, s)

The measure of family `P` with shape `k` and scale `s`, in the parameterization that `s` comes from
"""
with_scale(::Type{P}, k, ::UnitScale) where {P} = P((k = k,))
with_scale(::Type{P}, k, s::Scale) where {P} = P((k = k, σ = s.σ))
with_scale(::Type{P}, k, s::Rate) where {P} = P((k = k, λ = s.λ))
with_scale(::Type{P}, k, s::LogScale) where {P} = P((k = k, logσ = s.logσ))
with_scale(::Type{P}, k, s::LogRate) where {P} = P((k = k, logλ = s.logλ))

"""
    standard_moments(d)

The mean, variance and standard deviation that a location-scale family would have with `μ = 0` and `σ = 1`, or `nothing`,
which stands for the moments of `proxy(d)`, if it has one. Other families have methods for `mean`, `var` and `std`.
"""
standard_moments(::MeasureFamily) = nothing

Statistics.mean(d::MeasureFamily) = _mean(standard_moments(d), d)
Statistics.var(d::MeasureFamily) = _var(standard_moments(d), d)
Statistics.std(d::MeasureFamily) = _std(standard_moments(d), d)

@inline _mean(::Nothing, d) = _of_proxy(mean, d)
@inline _var(::Nothing, d) = _of_proxy(var, d)
@inline _std(::Nothing, d) = _of_proxy(std, d)
# The compiler knows the value of `hasmethod`. MeasureBase's method says that the moment isn't known.
@inline _of_proxy(f, d) = hasmethod(proxy, Tuple{typeof(d)}) ? f(proxy(d)) : invoke(f, Tuple{AbstractMeasure}, d)
@inline _mean((m, _, _), d) = (T = _numtype(d); convert(T, locationof(d) + scaled(scaleof(d), convert(T, m))))
@inline _var((_, v, _), d) = (T = _numtype(d); convert(T, scalesquared(scaleof(d)) * convert(T, v)))
@inline _std((_, _, s), d) = (T = _numtype(d); convert(T, abs(scaled(scaleof(d), convert(T, s)))))

"""
    standard_folded_mean(d)

The mean of `|X|` for a draw `X` from a family that is symmetric about zero, with `σ = 1`. It gives `Half(d)` its moments.
"""
function standard_folded_mean end

function Statistics.mean(h::MeasureBase.Half{<:MeasureFamily})
    d = MeasureBase.unhalf(h)
    T = _numtype(d)
    return convert(T, scaled(scaleof(d), convert(T, standard_folded_mean(d))))
end
Statistics.var(h::MeasureBase.Half{<:MeasureFamily}) = (m = mean(h); isinf(m) ? m : var(MeasureBase.unhalf(h)) - m^2)

"""
    _loggamma_curvature(c, t)

`loggamma(c + t) - 2 * loggamma(c) + loggamma(c - t)`, which appears in variances, without cancellation for a small `t`.
"""
function _loggamma_curvature(c, t)
    abs(t) < c / 16 || return loggamma(c + t) - 2 * loggamma(c) + loggamma(c - t)
    # The Taylor series
    T = float(promote_type(typeof(c), typeof(t)))
    total = zero(T)
    term = 2 * one(T)
    for m in 1:7
        term *= T(t)^2 / ((2m - 1) * 2m)
        total += term * T(SpecialFunctions.polygamma(2m - 1, c))
    end
    return total
end
