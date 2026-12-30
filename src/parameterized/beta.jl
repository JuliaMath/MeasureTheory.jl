# Beta distribution

export Beta

import StatsFuns

@parameterized Beta(α, β)

@kwstruct Beta(α, β)

@kwalias Beta [
    a => α
    alpha => α
    b => β
    beta => β
]

@inline function MeasureBase.logdensity_def(d::Beta{(:α, :β),Tuple{A,B}}, x::X) where {A,B,X}
    _x = _unit(x)
    return _xlogy(d.α - 1, _x) + _xlog1py(d.β - 1, -_x)
end

@inline function MeasureBase.basemeasure(d::Beta{(:α, :β)})
    ℓ = -logbeta(d.α, d.β)
    weightedmeasure(ℓ, LebesgueBase())
end

MeasureBase.mspace_flatsize(::Type{<:Beta}) = ()
MeasureBase.mspace_elsize(::Beta) = ()
MeasureBase.massof(::Beta) = static(1.0)

Base.rand(rng::AbstractRNG, T::Type, μ::Beta) = _dist_rand(rng, T, Dists.Beta(μ.α, μ.β))

MeasureBase.insupportof(::Beta, x) = in𝕀(x)
MeasureBase.insupportof(::Beta) = in𝕀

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
