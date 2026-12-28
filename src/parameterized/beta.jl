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

@inline function logdensity_def(d::Beta{(:α, :β),Tuple{A,B}}, x::X) where {A,B,X}
    _x = _unit(x)
    return _xlogy(d.α - 1, _x) + _xlog1py(d.β - 1, -_x)
end

@inline function MeasureBase.basemeasure(d::Beta{(:α, :β)})
    ℓ = -logbeta(d.α, d.β)
    weightedmeasure(ℓ, LebesgueBase())
end

MeasureBase.mspace_flatsize(::Type{<:Beta}) = ()
MeasureBase.mspace_elsize(::Type{<:Beta}) = ()
massof(::Beta) = static(1.0)

Base.rand(rng::AbstractRNG, T::Type, μ::Beta) = _dist_rand(rng, T, Dists.Beta(μ.α, μ.β))

insupportof(::Beta, x) = in𝕀(x)
insupportof(::Beta) = in𝕀

function smf(d::Beta{(:α, :β)}, x::Real)
    StatsFuns.betacdf(d.α, d.β, x)
end

function invsmf(d::Beta{(:α, :β)}, p)
    StatsFuns.betainvcdf(d.α, d.β, p)
end

proxy(d::Beta{(:α, :β)}) = Dists.Beta(d.α, d.β)
