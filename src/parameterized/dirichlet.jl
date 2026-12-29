# Dirichlet distribution
using MeasureBase: StdSimplex

export Dirichlet

using FillArrays

@parameterized Dirichlet(α)

MeasureBase.mspace_ndims(::Type{<:Dirichlet}) = 1
MeasureBase.mspace_flatsize(d::Dirichlet{(:α,)}) = (length(d.α),)
MeasureBase.mspace_elsize(d::Dirichlet{(:α,)}) = (length(d.α),)
MeasureBase.massof(::Dirichlet) = static(1.0)

@inline function MeasureBase.basemeasure(μ::Dirichlet{(:α,)})
    α = μ.α
    # TODO: We can make this traverse α only once. Is that faster?
    logw = loggamma(sum(α)) - sum(loggamma, α)
    return WeightedMeasure(logw, Lebesgue(StdSimplex(length(α))))
end

@kwstruct Dirichlet(α)

Dirichlet(k::Integer, α) = Dirichlet(Fill(α, k))

@inline function MeasureBase.logdensity_def(d::Dirichlet{(:α,)}, x)
    (isempty(d.α) || isempty(x)) && return 0.0
    mapreduce(
        ((αj, xj),) -> _xlogy(αj - 1, _nonneg(xj)),
        MeasureBase._add_logdensities,
        zip(d.α, x),
    )
end

Base.rand(rng::AbstractRNG, T::Type, μ::Dirichlet) = _dist_rand(rng, T, Dists.Dirichlet(μ.α))

function MeasureBase.testvalue(::Type{T}, d::Dirichlet{(:α,)}) where {T}
    n = length(d.α)
    Fill(inv(convert(T, n)), n)
end

@inline function MeasureBase.insupportof(d::Dirichlet{(:α,)}, x)
    x isa AbstractVector && x ∈ StdSimplex(length(d.α))
end

as(μ::Dirichlet) = TV.UnitSimplex(length(μ.α))

distproxy(d::Dirichlet{(:α,)}) = Dists.Dirichlet(d.α)
