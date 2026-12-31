# Skellam distribution on Z (difference N_1 - N_2 of independent Poissons)

export Skellam

@parameterized Skellam(λ1, λ2) <: ScalarFamily

@doc """
    Skellam(λ1, λ2)
    Skellam(; λ1, λ2)
    Skellam(; logλ1, logλ2)

Skellam distribution on `ℤ` for the difference `N₁ - N₂` of independent
`N₁ ~ Poisson(λ1)` and `N₂ ~ Poisson(λ2)` (`λ1 ≥ 0, λ2 ≥ 0`, mean `λ1 - λ2`,
variance `λ1 + λ2`).
Keyword aliases: `μ1` / `mu1` → `λ1`, `μ2` / `mu2` → `λ2`,
`logμ1` → `logλ1`, `logμ2` → `logλ2`.
""" Skellam

@kwstruct Skellam(λ1, λ2)
@kwstruct Skellam(logλ1, logλ2)

@kwalias Skellam [
    μ1    => λ1
    mu1   => λ1
    μ2    => λ2
    mu2   => λ2
    logμ1 => logλ1
    logμ2 => logλ2
]

@inline _skellam_rates(d::Skellam) = map(_numtype(d), (d.λ1, d.λ2))
@inline _skellam_rates(d::Skellam{(:logλ1, :logλ2)}) = (exp(d.logλ1), exp(d.logλ2))
@inline _skellam_lograte(d::Skellam, ::Val{1}) = log(d.λ1)
@inline _skellam_lograte(d::Skellam, ::Val{2}) = log(d.λ2)
@inline _skellam_lograte(d::Skellam{(:logλ1, :logλ2)}, ::Val{1}) = d.logλ1
@inline _skellam_lograte(d::Skellam{(:logλ1, :logλ2)}, ::Val{2}) = d.logλ2
@inline valid_params(d::Skellam) = _both(_isnonneg_real, _skellam_rates(d))

# Olver's 3-term uniform asymptotic expansion (DLMF 10.41.3) for log(e^(-z) * I_ν(z)), ν >= 50, z > 0
function _olver_log_besselix(ν, z)
    T = float(promote_type(typeof(ν), typeof(z)))
    fν = T(ν)
    fz = T(z)
    tr = fz / fν
    h = hypot(one(T), tr)
    η = h + log(tr) - log1p(h)
    p = inv(h)
    p2 = p * p
    u1 = p * (3 - 5 * p2) / 24
    u2 = p2 * (81 + p2 * (-462 + 385 * p2)) / 1152
    u3 = p * p2 * (30375 + p2 * (-369603 + p2 * (765765 - 425425 * p2))) / 414720
    invν = inv(fν)
    corr = log1p(invν * (u1 + invν * (u2 + invν * u3)))
    return fν * η - fz - (T(log2π) + log(fν) + log(h)) / 2 + corr
end

# _besselix_order is Dual-overloaded on 2nd arg in MeasureTheoryForwardDiffExt (supports arbitrary nested Duals)
@inline function _log_besselix_order(ν::Real, z::Real)
    zp = _primal_val(z)
    νp = _primal_val(ν)
    if νp >= 50 && zp > 0 && (νp >= 1e4 || iszero(SpecialFunctions.besselix(νp, zp)))
        return _olver_log_besselix(ν, z)
    end
    return log(_besselix_order(ν, z))
end

MeasureBase.massof(::Skellam) = static(1.0)
MeasureBase.basemeasure(::Skellam) = CountingBase()
MeasureBase.insupportof(d::Skellam, x) = valid_params(d) && _is_int(x)

function MeasureBase.testvalue(::Type{T}, d::Skellam) where {T}
    bound = 2.0^60
    return _to_int(round(clamp(_finite(Float64(_primal_val(mean(d)))), -bound, bound)))
end

@inline function MeasureBase.logdensity_def(d::Skellam, k)
    return convert(_numtype(d, k), valid_params(d) ? _skellam_logpmf(d, float(_finite_count(k))) : -Inf)
end

@inline function _skellam_logpmf(d, k)
    (λ1, λ2) = map(float, _skellam_rates(d))
    ν = abs(round(k))
    logfactorial = loggamma(ν + 1)
    isfinite(logfactorial) || return -logfactorial
    if λ1 * λ2 ≤ 1e-8
        # Two terms of the power series are enough. They also have the right derivatives if a rate is 0.
        logλ = k < 0 ? _skellam_lograte(d, Val(2)) : _skellam_lograte(d, Val(1))
        q = λ1 * λ2
        series = log1p((q / (ν + 1)) * (1 + q / (2 * (ν + 2))))
        return -(λ1 + λ2) + _mul_logp(ν, logλ) - logfactorial + series
    end
    # Here the exponents of `besselix` cancel without rounding or overflow
    s1, s2 = sqrt(λ1), sqrt(λ2)
    logratio = _skellam_lograte(d, Val(1)) - _skellam_lograte(d, Val(2))
    return -(s1 - s2)^2 + (round(k) / 2) * logratio + _log_besselix_order(ν, 2 * s1 * s2)
end

function MeasureBase.rand_impl(ctx::GenContext, d::Skellam)
    _check_params(d)
    (λ1, λ2) = _skellam_rates(d)
    return _rand_poisson(get_rng(ctx), λ1) - _rand_poisson(get_rng(ctx), λ2)
end

Statistics.mean(d::Skellam) = _to_numtype(d, -(_skellam_rates(d)...))
Statistics.var(d::Skellam) = _to_numtype(d, +(_skellam_rates(d)...))
Statistics.std(d::Skellam) = sqrt(var(d))
