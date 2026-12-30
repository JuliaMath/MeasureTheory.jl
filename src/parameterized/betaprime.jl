# BetaPrime distribution
# Some code based on https://github.com/JuliaStats/Distributions.jl/blob/master/src/univariate/continuous/betaprime.jl

export BetaPrime

@parameterized BetaPrime(α, β)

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

@inline _betaprime_ab(d::BetaPrime{(:α, :β)}) = (d.α, d.β)
@inline _betaprime_ab(d::BetaPrime{(:μ, :ν)}) = (d.μ * d.ν, d.ν + one(d.ν))

@inline function MeasureBase.logdensity_def(d::BetaPrime, x::Real)
    (α, β) = _betaprime_ab(d)
    x == Inf && return oftype(float(α * β * x), -Inf)
    _x = _pos(x)
    return _xlogy(α - 1, _x) - (α + β) * log1p(_x)
end
@inline function MeasureBase.logdensity_def(d::BetaPrime, x)
    (α, β) = _betaprime_ab(d)
    return _xlogy(α - 1, x) - (α + β) * log1p(x)
end

function zval(::Type{<:BetaPrime}, x::Real)
    y = max(x, 0)
    z = y / (1 + y)
    return isinf(x) && x > 0 ? one(z) : z
end

function xval(::Type{<:BetaPrime}, z::Real)
    return z / (1 - z)
end

MeasureBase.mspace_flatsize(::Type{<:BetaPrime}) = ()
MeasureBase.mspace_elsize(::BetaPrime) = ()
MeasureBase.massof(::BetaPrime) = static(1.0)

@inline function MeasureBase.basemeasure(d::BetaPrime)
    (α, β) = _betaprime_ab(d)
    weightedmeasure(-logbeta(α, β), LebesgueBase())
end

MeasureBase.testvalue(::Type{T}, ::BetaPrime) where {T} = one(T)

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::BetaPrime) where {T}
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return one(FT)
    (α, β) = _betaprime_ab(μ)
    (α > 0 && β > 0) ||
        throw(DomainError((α, β), "BetaPrime shape parameters (α, β) must be positive"))
    W = float(promote_type(FT, typeof(α), typeof(β)))
    val = exp(_log_gamma_any(rng, convert(W, α)) - _log_gamma_any(rng, convert(W, β)))
    return convert(FT, val)
end

MeasureBase.insupportof(::BetaPrime, x) = _ispos_real(x)

function MeasureBase.smf(d::BetaPrime, x::Real)
    (α, β) = _betaprime_ab(d)
    T = float(promote_type(typeof(α), typeof(β), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return zero(T)
    isinf(_primal_val(x)) && return one(T)
    return convert(T, first(_betaratio_tails(α, β, one(T), one(T), x)))
end

function MeasureBase.csmf(d::BetaPrime, x::Real)
    (α, β) = _betaprime_ab(d)
    T = float(promote_type(typeof(α), typeof(β), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return one(T)
    isinf(_primal_val(x)) && return zero(T)
    return convert(T, last(_betaratio_tails(α, β, one(T), one(T), x)))
end

function MeasureBase.invsmf(d::BetaPrime, p::Real)
    (α, β) = _betaprime_ab(d)
    T = float(promote_type(typeof(α), typeof(β), typeof(p)))
    (isnan(p) || _primal_val(p) < 0 || _primal_val(p) > 1) && return T(NaN)
    iszero(_primal_val(p)) && return zero(T)
    isone(_primal_val(p)) && return T(Inf)
    y, c = _mt_beta_quantiles(α, β, p, one(p) - p)
    return convert(T, _mt_capped(y / c))
end

function MeasureBase.invcsmf(d::BetaPrime, q::Real)
    (α, β) = _betaprime_ab(d)
    T = float(promote_type(typeof(α), typeof(β), typeof(q)))
    (isnan(q) || _primal_val(q) < 0 || _primal_val(q) > 1) && return T(NaN)
    iszero(_primal_val(q)) && return T(Inf)
    isone(_primal_val(q)) && return zero(T)
    y, c = _mt_beta_quantiles(α, β, one(q) - q, q)
    return convert(T, _mt_capped(y / c))
end

function Statistics.mean(d::BetaPrime{(:α, :β)})
    T = float(promote_type(typeof(d.α), typeof(d.β)))
    return d.β > one(d.β) ? d.α / (d.β - one(d.β)) : T(NaN)
end
Statistics.mean(d::BetaPrime{(:μ, :ν)}) = float(d.μ)

function Statistics.var(d::BetaPrime)
    (α0, β0) = _betaprime_ab(d)
    T = float(promote_type(typeof(α0), typeof(β0)))
    α, β = T(α0), T(β0)
    return β > 2 ? α * (α + β - one(T)) / ((β - 2) * (β - one(T))^2) : T(NaN)
end
Statistics.std(d::BetaPrime) = sqrt(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:BetaPrime}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::BetaPrime,
    x,
)
    (α, β) = _betaprime_ab(d)
    return MeasureBase._nan_outside(d, x, _betaratio_to_stdlogistic(α, β, 1, 1, x))
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::BetaPrime,
    l,
)
    (α, β) = _betaprime_ab(d)
    return _betaratio_from_stdlogistic(α, β, 1, 1, l)
end
