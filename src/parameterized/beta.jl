# Beta distribution

export Beta

import StatsFuns

@parameterized Beta(α, β)

@kwstruct Beta()
@kwstruct Beta(α)
@kwstruct Beta(β)
@kwstruct Beta(α, β)

@kwalias Beta [
    a => α
    alpha => α
    b => β
    beta => β
]

@inline _beta_float_type(::Type{T}) where {T<:AbstractFloat} = T
@inline _beta_float_type(::Type) = Float64

MeasureBase.mspace_flatsize(::Type{<:Beta}) = ()
MeasureBase.mspace_elsize(::Beta) = ()
MeasureBase.massof(::Beta) = static(1.0)

MeasureBase.insupportof(::Beta, x) = in𝕀(x)
MeasureBase.insupportof(::Beta) = in𝕀

###############################################################################
# Beta() == Beta(1, 1)

@inline MeasureBase.logdensity_def(::Beta{()}, x) = zero(MeasureBase._logd_numtype(x))
@inline MeasureBase.basemeasure(::Beta{()}) = LebesgueBase()

Base.rand(rng::AbstractRNG, ::Type{T}, ::Beta{()}) where {T} = rand(rng, _beta_float_type(T))

MeasureBase.smf(::Beta{()}, x::Real) = smf(MeasureBase.StdUniform(), x)
MeasureBase.csmf(::Beta{()}, x::Real) = csmf(MeasureBase.StdUniform(), x)
MeasureBase.invsmf(::Beta{()}, p) = invsmf(MeasureBase.StdUniform(), p)
MeasureBase.invcsmf(::Beta{()}, q) = invcsmf(MeasureBase.StdUniform(), q)

MeasureBase.preferred_stdmeasure(::Type{<:Beta{()}}) = MeasureBase.StdUniform
@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdUniform}, d::Beta{()}, x)
    MeasureBase._nan_outside(d, x, float(_unit(x)))
end
@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdUniform}, ::Beta{()}, u)
    MeasureBase._nan_outside(MeasureBase.StdUniform(), u, float(_unit(u)))
end

Statistics.mean(::Beta{()}) = 0.5
Statistics.var(::Beta{()}) = 1 / 12
Statistics.std(::Beta{()}) = sqrt(1 / 12)

distproxy(::Beta{()}) = Dists.Beta(1.0, 1.0)

###############################################################################
# Beta(α = α) == Beta(α, 1) (unit power-law specialization)

@inline function MeasureBase.logdensity_def(d::Beta{(:α,)}, x)
    return _xlogy(d.α - 1, _unit(x))
end

@inline function MeasureBase.basemeasure(d::Beta{(:α,)})
    return weightedmeasure(log(d.α), LebesgueBase())
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Beta{(:α,)}) where {T}
    FT = _beta_float_type(T)
    return exp(-randexp(rng, FT) / FT(d.α))
end

function MeasureBase.smf(d::Beta{(:α,)}, x::Real)
    T = float(promote_type(typeof(d.α), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    x ≥ one(x) && return one(T)
    return T(x)^T(d.α)
end

function MeasureBase.csmf(d::Beta{(:α,)}, x::Real)
    T = float(promote_type(typeof(d.α), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    x ≥ one(x) && return zero(T)
    return -expm1(T(d.α) * log(T(x)))
end

function MeasureBase.invsmf(d::Beta{(:α,)}, p::Real)
    T = float(promote_type(typeof(d.α), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return one(T)
    return T(p)^inv(T(d.α))
end

function MeasureBase.invcsmf(d::Beta{(:α,)}, q::Real)
    T = float(promote_type(typeof(d.α), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return one(T)
    isone(q) && return zero(T)
    return exp(log1p(-T(q)) / T(d.α))
end

MeasureBase.preferred_stdmeasure(::Type{<:Beta{(:α,)}}) = MeasureBase.StdUniform
@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdUniform}, d::Beta{(:α,)}, x)
    MeasureBase._nan_outside(d, x, float(_unit(x))^d.α)
end
@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdUniform}, d::Beta{(:α,)}, u)
    MeasureBase._nan_outside(MeasureBase.StdUniform(), u, MeasureBase._unit_interior(u)^inv(d.α))
end

Statistics.mean(d::Beta{(:α,)}) = d.α / (d.α + 1)
Statistics.var(d::Beta{(:α,)}) = d.α / ((d.α + 1)^2 * (d.α + 2))
Statistics.std(d::Beta{(:α,)}) = sqrt(var(d))

distproxy(d::Beta{(:α,)}) = Dists.Beta(d.α, one(d.α))

###############################################################################
# Beta(β = β) == Beta(1, β)

@inline function MeasureBase.logdensity_def(d::Beta{(:β,)}, x)
    return _xlog1py(d.β - 1, -_unit(x))
end

@inline function MeasureBase.basemeasure(d::Beta{(:β,)})
    return weightedmeasure(log(d.β), LebesgueBase())
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Beta{(:β,)}) where {T}
    FT = _beta_float_type(T)
    return -expm1(-randexp(rng, FT) / FT(d.β))
end

function MeasureBase.smf(d::Beta{(:β,)}, x::Real)
    T = float(promote_type(typeof(d.β), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return zero(T)
    x ≥ one(x) && return one(T)
    return -expm1(T(d.β) * log1p(-T(x)))
end

function MeasureBase.csmf(d::Beta{(:β,)}, x::Real)
    T = float(promote_type(typeof(d.β), typeof(x)))
    isnan(x) && return T(NaN)
    x ≤ zero(x) && return one(T)
    x ≥ one(x) && return zero(T)
    return exp(T(d.β) * log1p(-T(x)))
end

function MeasureBase.invsmf(d::Beta{(:β,)}, p::Real)
    T = float(promote_type(typeof(d.β), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return one(T)
    return -expm1(log1p(-T(p)) / T(d.β))
end

function MeasureBase.invcsmf(d::Beta{(:β,)}, q::Real)
    T = float(promote_type(typeof(d.β), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return one(T)
    isone(q) && return zero(T)
    return one(T) - T(q)^inv(T(d.β))
end

MeasureBase.preferred_stdmeasure(::Type{<:Beta{(:β,)}}) = MeasureBase.StdUniform
@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdUniform}, d::Beta{(:β,)}, x)
    MeasureBase._nan_outside(d, x, -expm1(d.β * log1p(-float(_unit(x)))))
end
@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdUniform}, d::Beta{(:β,)}, u)
    MeasureBase._nan_outside(MeasureBase.StdUniform(), u, -expm1(log1p(-MeasureBase._unit_interior(u)) / d.β))
end

Statistics.mean(d::Beta{(:β,)}) = inv(d.β + 1)
Statistics.var(d::Beta{(:β,)}) = d.β / ((d.β + 1)^2 * (d.β + 2))
Statistics.std(d::Beta{(:β,)}) = sqrt(var(d))

distproxy(d::Beta{(:β,)}) = Dists.Beta(one(d.β), d.β)

###############################################################################
# Beta(α, β)

@inline function MeasureBase.logdensity_def(d::Beta{(:α, :β),Tuple{A,B}}, x::X) where {A,B,X}
    _x = _unit(x)
    return _xlogy(d.α - 1, _x) + _xlog1py(d.β - 1, -_x)
end

@inline function MeasureBase.basemeasure(d::Beta{(:α, :β)})
    ℓ = -logbeta(d.α, d.β)
    weightedmeasure(ℓ, LebesgueBase())
end

Base.rand(rng::AbstractRNG, T::Type, μ::Beta{(:α, :β)}) = _dist_rand(rng, T, Dists.Beta(μ.α, μ.β))

function MeasureBase.smf(d::Beta{(:α, :β)}, x::Real)
    StatsFuns.betacdf(d.α, d.β, x)
end

function MeasureBase.csmf(d::Beta{(:α, :β)}, x::Real)
    StatsFuns.betaccdf(d.α, d.β, x)
end

function MeasureBase.invsmf(d::Beta{(:α, :β)}, p)
    StatsFuns.betainvcdf(d.α, d.β, p)
end

function MeasureBase.invcsmf(d::Beta{(:α, :β)}, q)
    StatsFuns.betainvccdf(d.α, d.β, q)
end

distproxy(d::Beta{(:α, :β)}) = Dists.Beta(d.α, d.β)

Statistics.mean(d::Beta{(:α, :β)}) = d.α / (d.α + d.β)
function Statistics.var(d::Beta{(:α, :β)})
    s = d.α + d.β
    return (d.α * d.β) / (s^2 * (s + one(s)))
end
Statistics.std(d::Beta{(:α, :β)}) = sqrt(var(d))

MeasureBase.preferred_stdmeasure(::Type{<:Beta}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::Beta{(:α, :β)}, x)
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.Beta(d.α, d.β; check_args = false),
        x,
    )
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::Beta{(:α, :β)},
    l,
)
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.Beta(d.α, d.β; check_args = false),
        l,
    )
end
