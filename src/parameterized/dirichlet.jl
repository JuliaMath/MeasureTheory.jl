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

@inline MeasureBase.getdof(d::Dirichlet{(:α,)}) = max(length(d.α) - 1, 0)
@inline MeasureBase.fast_dof(d::Dirichlet{(:α,)}) = MeasureBase.getdof(d)
MeasureBase.preferred_stdmeasure(::Type{<:Dirichlet}) = MeasureBase.StdLogistic

@inline _dirichlet_dist_for_transport(d::Dirichlet{(:α,)}) =
    Dists.Dirichlet(collect(float.(d.α)); check_args = false)

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::Dirichlet{(:α,)},
    x::AbstractVector,
)
    length(x) == length(d.α) || MeasureBase._throw_size_mismatch()
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, _dirichlet_dist_for_transport(d), x)
end

@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::Dirichlet{(:α,)},
    l::AbstractVector,
)
    length(l) == MeasureBase.getdof(d) || MeasureBase._throw_std_length_mismatch()
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, _dirichlet_dist_for_transport(d), l)
end

@inline function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::Dirichlet{(:α,)},
    X::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    ndims(X) >= 1 && size(X, 1) == length(d.α) || MeasureBase._throw_size_mismatch()
    L = MeasureBase.batched_transport_to_std(
        MeasureBase.StdLogistic,
        _dirichlet_dist_for_transport(d),
        X,
    )
    return S === MeasureBase.StdLogistic ? L :
           MeasureBase.stdconvert(S, MeasureBase.StdLogistic, L)
end

@inline function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::Dirichlet{(:α,)},
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    ndims(Z) >= 1 && size(Z, 1) == MeasureBase.getdof(d) ||
        MeasureBase._throw_std_length_mismatch()
    L = S === MeasureBase.StdLogistic ? Z :
        MeasureBase.stdconvert(MeasureBase.StdLogistic, S, Z)
    MeasureBase.batched_transport_from_std(
        MeasureBase.StdLogistic,
        _dirichlet_dist_for_transport(d),
        L,
    )
end
