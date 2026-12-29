# BetaPrime distribution
# Some code based on https://github.com/JuliaStats/Distributions.jl/blob/master/src/univariate/continuous/betaprime.jl

export BetaPrime

@parameterized BetaPrime(α, β)

@kwstruct BetaPrime(α, β)

@kwalias BetaPrime [
    a => α
    alpha => α
    b => β
    beta => β
    betaPrime => β
]

function MeasureBase.logdensity_def(d::BetaPrime{(:α, :β)}, x::Real)
    α = d.α
    β = d.β
    _x = _pos(x)
    return _xlogy(α - 1, _x) - (α + β) * log1p(_x) - logbeta(α, β)
end
MeasureBase.logdensity_def(::BetaPrime, ::Any) = -Inf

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

MeasureBase.basemeasure(d::BetaPrime{(:α, :β)}) = LebesgueBase()

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::BetaPrime) where {T}
    rand(rng, T, Gamma(μ.α)) / rand(rng, T, Gamma(μ.β))
end

MeasureBase.insupportof(::BetaPrime, x) = _ispos_real(x)

function MeasureBase.smf(d::BetaPrime{(:α, :β)}, x::Real)
    smf(Beta(d.α, d.β), zval(BetaPrime, x))
end

function MeasureBase.invsmf(d::BetaPrime{(:α, :β)}, p)
    xval(BetaPrime, invsmf(Beta(d.α, d.β), p))
end

distproxy(d::BetaPrime{(:α, :β)}) = Dists.BetaPrime(d.α, d.β)

MeasureBase.preferred_stdmeasure(::Type{<:BetaPrime}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::BetaPrime{(:α, :β)},
    x,
)
    MeasureBase.transport_to_std(
        MeasureBase.StdLogistic,
        Dists.BetaPrime(d.α, d.β; check_args = false),
        x,
    )
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::BetaPrime{(:α, :β)},
    l,
)
    MeasureBase.transport_from_std(
        MeasureBase.StdLogistic,
        Dists.BetaPrime(d.α, d.β; check_args = false),
        l,
    )
end
