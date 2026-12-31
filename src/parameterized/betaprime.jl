# BetaPrime distribution
# Some code based on https://github.com/JuliaStats/Distributions.jl/blob/master/src/univariate/continuous/betaprime.jl

export BetaPrime

@parameterized BetaPrime(α, β) <: ScalarFamily

@doc """
    BetaPrime(α, β)
    BetaPrime(μ = μ, ν = ν)
    BetaPrime(; kwargs...)

Beta prime (inverted Beta) distribution on `(0, ∞)` with shape parameters
`α > 0, β > 0` (or mean `μ > 0` and sample-size `ν > 0` with `α = μ * ν, β = ν + 1`)
and density `x^(α - 1) (1 + x)^(-α - β) / B(α, β)`.

Conjugate prior for the concentration parameter `α` of independent draws from
the zero-discount marginalized stick-breaking predictive
`iid(StickBreaking(α) ▷ StickBreakingDiscrete)` via
`BetaPrime(a, b) | stat` (with `stat::StickBreakingPredictiveSuffStat`).
Keyword aliases: `a` / `alpha` → `α`, `b` / `beta` / `betaPrime` → `β`,
`df` / `nu` / `κ` / `kappa` → `ν`.
""" BetaPrime

@kwstruct BetaPrime(α, β)
@kwstruct BetaPrime(μ, ν)

@kwalias BetaPrime [
    a         => α
    alpha     => α
    b         => β
    beta      => β
    betaPrime => β
    df        => ν
    nu        => ν
    κ         => ν
    kappa     => ν
]

@inline _betaprime_ab(d::BetaPrime{(:α, :β)}) = map(_numtype(d), (d.α, d.β))
@inline _betaprime_ab(d::BetaPrime{(:μ, :ν)}) = (ν = _to_numtype(d, d.ν); (d.μ * ν, ν + one(ν)))

MeasureBase.massof(::BetaPrime) = static(1.0)
MeasureBase.insupportof(::BetaPrime, x) = _ispos_real(x)
MeasureBase.testvalue(::Type{T}, ::BetaPrime) where {T} = one(T)
valid_params(d::BetaPrime) = _both(_ispos_real, _betaprime_ab(d))

@inline MeasureBase.basemeasure(d::BetaPrime) = weightedmeasure(-logbeta(_betaprime_ab(d)...), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::BetaPrime, x)
    (α, β) = _betaprime_ab(d)
    _x = _pos(x)
    return _xlogy(α - 1, _x) - (α + β) * log1p(_x)
end

# The ratio of draws from Gamma(α) and Gamma(β)
function MeasureBase.rand_impl(ctx::GenContext, d::BetaPrime)
    T = get_precision(ctx)
    _check_params(d)
    (α, β) = _betaprime_ab(d)
    return _between_support_ends(d, _rand_gamma_ratio(get_rng(ctx), T, α, β))
end

function Statistics.mean(d::BetaPrime)
    (α, β) = map(float, _betaprime_ab(d))
    return β > 1 ? α / (β - 1) : oftype(α / β, Inf)
end
Statistics.mean(d::BetaPrime{(:μ, :ν)}) = float(d.μ)

# Var(X) = μ(1 + μ)/gap, where μ = a/b and gap = ν - 1 = β - 2.
# Subtract 1 from ν directly since ν + 1 can round to 2 even when ν > 1.
function _betaprime_parts(d::BetaPrime{(:μ, :ν)})
    μ, ν = map(_numtype(d), (d.μ, d.ν))
    return μ, one(μ), ν - 1
end
function _betaprime_parts(d::BetaPrime{(:α, :β)})
    α, β = _betaprime_ab(d)
    return α, β - 1, β - 2
end

function Statistics.var(d::BetaPrime)
    a, b, gap = _betaprime_parts(d)
    _primal_val(gap) > 0 || return oftype(gap, Inf)
    T = typeof(_primal_val(a))
    if T <: AbstractFloat && _primal_val(a) < floatmin(T) && _primal_val(gap) ≤ 1
        # Scale a subnormal numerator into the normal range before division.
        return (a / eps(T)) * (eps(T) * (1 + a / b) / (b * gap))
    end
    if _is_ad_dual(gap)
        # ForwardDiff 0.10 squares denominators in its quotient rule. Split
        # both divisions so the intermediate squares stay in range.
        r, s = sqrt(b), sqrt(gap)
        μ = (a / r) / r
        return (μ / s) * ((1 + μ) / s)
    end
    μ = a / b
    p = μ * (1 + μ)
    # Divide first if the numerator overflowed.
    return isfinite(_primal_val(p)) ? p / gap : μ * ((1 + μ) / gap)
end

function Statistics.std(d::BetaPrime)
    # Use the fast path for ordinary floats. With dual numbers the derivative
    # of the variance can overflow even when both σ and its derivative fit.
    if _numtype(d) <: AbstractFloat
        v = var(d)
        floatmin(typeof(v)) ≤ v < Inf && return sqrt(v)
    end
    # Compute σ directly, including when σ² underflows or overflows.
    a, b, gap = _betaprime_parts(d)
    _primal_val(gap) > 0 || return oftype(gap, Inf)
    r = sqrt(a) / sqrt(b)
    u = hypot(one(r), r)
    # Divide first for small gaps. For large gaps, multiplying first keeps
    # the derivative of the quotient from underflowing.
    return _primal_val(gap) < 1 ? r * (u / sqrt(gap)) : (r * u) / sqrt(gap)
end

# X / (1 + X) has a Beta(α, β) distribution
MeasureBase.preferred_stdmeasure(::Type{<:BetaPrime}) = StdLogistic
support_ends(::BetaPrime) = (0, Inf)
cdfrule(::BetaPrime) = FromTails()
@inline _from_odds(x) = (y = inv(one(x) + x); (x * y, y))
@inline tails(d::BetaPrime, x) = _incbeta_tails(_betaprime_ab(d)..., _from_odds(x)...)
@inline logtails(d::BetaPrime, x) = _incbeta_logtails(_betaprime_ab(d)..., _from_odds(x)...)
@inline fromtails(d::BetaPrime, p, q) = /(_incbeta_fromtails(_betaprime_ab(d)..., p, q)...)
