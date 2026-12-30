# Skellam distribution on Z (difference N_1 - N_2 of independent Poissons)

export Skellam

@parameterized Skellam(λ1, λ2)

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

@inline _skellam_valid_params(d::Skellam{(:λ1, :λ2)}) =
    _isnonneg_real(d.λ1) && _isnonneg_real(d.λ2)
@inline _skellam_valid_params(d::Skellam{(:logλ1, :logλ2)}) =
    (d.logλ1 isa Real && !isnan(d.logλ1) && d.logλ1 < Inf) &&
    (d.logλ2 isa Real && !isnan(d.logλ2) && d.logλ2 < Inf)

@inline function _skellam_rates(d::Skellam{(:λ1, :λ2)})
    λ1 = _nonneg(d.λ1)
    λ2 = _nonneg(d.λ2)
    l1 = d.λ1 isa Real && d.λ1 > zero(d.λ1) && isfinite(d.λ1) ? log(d.λ1) :
         (d.λ1 isa Real && iszero(_primal_val(d.λ1)) ? log(d.λ1) : oftype(float(λ1), -Inf))
    l2 = d.λ2 isa Real && d.λ2 > zero(d.λ2) && isfinite(d.λ2) ? log(d.λ2) :
         (d.λ2 isa Real && iszero(_primal_val(d.λ2)) ? log(d.λ2) : oftype(float(λ2), -Inf))
    return (λ1, λ2, l1, l2)
end
@inline function _skellam_rates(d::Skellam{(:logλ1, :logλ2)})
    l1 = d.logλ1 isa Real && !isnan(d.logλ1) && d.logλ1 < Inf ? d.logλ1 : zero(float(d.logλ1))
    l2 = d.logλ2 isa Real && !isnan(d.logλ2) && d.logλ2 < Inf ? d.logλ2 : zero(float(d.logλ2))
    return (exp(l1), exp(l2), l1, l2)
end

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

MeasureBase.mspace_flatsize(::Type{<:Skellam}) = ()
MeasureBase.mspace_elsize(::Skellam) = ()
MeasureBase.massof(::Skellam) = static(1.0)
MeasureBase.basemeasure(::Skellam) = CountingBase()
MeasureBase.insupportof(d::Skellam, x) = _skellam_valid_params(d) && _is_int(x)

function MeasureBase.testvalue(::Type{T}, d::Skellam) where {T}
    _skellam_valid_params(d) || return 0
    (λ1, λ2, _, _) = _skellam_rates(d)
    diff = Float64(_primal_val(λ1)) - Float64(_primal_val(λ2))
    isfinite(diff) || return 0
    bound = Float64(Int(1) << (8 * sizeof(Int) - 4))
    return round(Int, clamp(diff, -bound, bound))
end

@inline function MeasureBase.logdensity_def(d::Skellam, k)
    (λ1, λ2, l1, l2) = _skellam_rates(d)
    T = float(promote_type(typeof(λ1), typeof(λ2), typeof(l1), typeof(l2)))
    R = float(typeof(_primal_val(zero(T))))
    kf = convert(R, k isa Real && isfinite(k) ? round(k) : 0)
    ν = abs(kf)
    lg = R(loggamma(ν + one(R)))
    !isfinite(lg) && return oftype(zero(T), -Inf)

    # Exact 2-term log-series whenever λ1*λ2 <= 1e-8 (covers λ == 0, Dual(0, 1), and logλ = -800!)
    l_prod_primal = Float64(_primal_val(l1)) + Float64(_primal_val(l2))
    if !(l_prod_primal > -18.420680743952367) # log(1e-8)
        l_main = kf >= zero(R) ? l1 : l2
        if !_is_ad_dual(l_main) && isinf(l_main) && signbit(l_main) && ν > zero(R)
            return oftype(zero(T), -Inf)
        end
        q = d isa Skellam{(:logλ1, :logλ2)} ? exp(l1 + l2) : λ1 * λ2
        series = log1p((q / (ν + one(R))) * (one(T) + q / (2 * (ν + 2 * one(R)))))
        return convert(T, -(λ1 + λ2) + _mul_logp(ν, l_main) - lg + series)
    end

    s1 = sqrt(λ1)
    s2 = sqrt(λ2)
    z = 2 * s1 * s2
    # -(λ1 + λ2) + 2*sqrt(λ1*λ2) = -(sqrt(λ1) - sqrt(λ2))^2 avoids cancellation & overflow!
    return convert(T, -(s1 - s2)^2 + (kf / R(2)) * (l1 - l2) + _log_besselix_order(ν, z))
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Skellam) where {T}
    _skellam_valid_params(d) ||
        throw(DomainError(paramsof(d), "Skellam rates must be finite and nonnegative"))
    rng isa ConstantRNG && return testvalue(T, d)
    (λ1, λ2, _, _) = _skellam_rates(d)
    return rand(rng, T, Poisson(λ1)) - rand(rng, T, Poisson(λ2))
end

function Statistics.mean(d::Skellam{(:λ1, :λ2)})
    return float(d.λ1 - d.λ2)
end
function Statistics.mean(d::Skellam{(:logλ1, :logλ2)})
    return float(exp(d.logλ1) - exp(d.logλ2))
end

function Statistics.var(d::Skellam{(:λ1, :λ2)})
    return float(d.λ1 + d.λ2)
end
function Statistics.var(d::Skellam{(:logλ1, :logλ2)})
    return float(exp(d.logλ1) + exp(d.logλ2))
end
Statistics.std(d::Skellam) = sqrt(var(d))
