# Dirichlet distribution
using MeasureBase: StdSimplex

export Dirichlet

using FillArrays

@parameterized Dirichlet(α)

MeasureBase.mspace_ndims(::Type{<:Dirichlet}) = 1
MeasureBase.mspace_flatsize(d::Dirichlet{(:α,)}) = (length(d.α),)
MeasureBase.mspace_elsize(d::Dirichlet{(:α,)}) = (length(d.α),)
massof(::Dirichlet) = static(1.0)

@inline function basemeasure(μ::Dirichlet{(:α,)})
    α = μ.α
    # TODO: We can make this traverse α only once. Is that faster?
    logw = loggamma(sum(α)) - sum(loggamma, α)
    return WeightedMeasure(logw, Lebesgue(StdSimplex(length(α))))
end

@kwstruct Dirichlet(α)

Dirichlet(k::Integer, α) = Dirichlet(Fill(α, k))

@inline function logdensity_def(d::Dirichlet{(:α,)}, x)
    sum(zip(d.α, x)) do (αj, xj)
        xlogy(αj - 1, xj)
    end

    # `mapreduce` is slow for this case
    # mapreduce(+, d.α, x) do αj, xj
    #     xlogy(αj - 1, xj)
    # end
end

Base.rand(rng::AbstractRNG, T::Type, μ::Dirichlet) = _dist_rand(rng, T, Dists.Dirichlet(μ.α))

function testvalue(::Type{T}, d::Dirichlet{(:α,)}) where {T}
    n = length(d.α)
    Fill(inv(convert(T, n)), n)
end

@inline function insupportof(d::Dirichlet{(:α,)}, x)
    x isa AbstractVector && x ∈ StdSimplex(length(d.α))
end

as(μ::Dirichlet) = TV.UnitSimplex(length(μ.α))
