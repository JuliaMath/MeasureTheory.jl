# BetaPrime distribution
# Some code based on https://github.com/JuliaStats/Distributions.jl/blob/master/src/univariate/continuous/betaprime.jl

export BetaPrime

@parameterized BetaPrime(α, β)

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
    x <= zero(x) && return zero(T)
    isinf(x) && return one(T)
    xf = T(x)
    return xf > one(T) ?
           convert(T, StatsFuns.betaccdf(β, α, inv(one(T) + xf))) :
           convert(T, StatsFuns.betacdf(α, β, xf / (one(T) + xf)))
end

function MeasureBase.csmf(d::BetaPrime, x::Real)
    (α, β) = _betaprime_ab(d)
    T = float(promote_type(typeof(α), typeof(β), typeof(x)))
    isnan(x) && return T(NaN)
    x <= zero(x) && return one(T)
    isinf(x) && return zero(T)
    xf = T(x)
    return xf > one(T) ?
           convert(T, StatsFuns.betacdf(β, α, inv(one(T) + xf))) :
           convert(T, StatsFuns.betaccdf(α, β, xf / (one(T) + xf)))
end

function MeasureBase.invsmf(d::BetaPrime, p::Real)
    (α, β) = _betaprime_ab(d)
    T = float(promote_type(typeof(α), typeof(β), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    pf = T(p)
    if pf > T(0.5)
        w = T(StatsFuns.betainvccdf(β, α, pf))
        return (one(T) - w) / w
    else
        z = T(StatsFuns.betainvcdf(α, β, pf))
        return z / (one(T) - z)
    end
end

function MeasureBase.invcsmf(d::BetaPrime, q::Real)
    (α, β) = _betaprime_ab(d)
    T = float(promote_type(typeof(α), typeof(β), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    qf = T(q)
    if qf <= T(0.5)
        w = T(StatsFuns.betainvcdf(β, α, qf))
        return (one(T) - w) / w
    else
        z = T(StatsFuns.betainvccdf(α, β, qf))
        return z / (one(T) - z)
    end
end

function distproxy(d::BetaPrime)
    (α, β) = _betaprime_ab(d)
    Dists.BetaPrime(α, β)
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
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.BetaPrime(α, β; check_args = false),
        x,
    )
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::BetaPrime,
    l,
)
    (α, β) = _betaprime_ab(d)
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.BetaPrime(α, β; check_args = false),
        l,
    )
end
