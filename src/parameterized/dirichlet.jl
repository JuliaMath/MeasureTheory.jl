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

function MeasureBase.batched_logdensity_def(d::Dirichlet{(:α,)}, X::AbstractArray)
    k = length(d.α)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    T = float(promote_type(eltype(d.α), eltype(X)))
    bc = Broadcast.instantiate(
        Broadcast.broadcasted((a, x) -> _xlogy(a - 1, _nonneg(x)), d.α, X),
    )
    return MeasureBase._sum_leading_logd(bc, static(1); init = zero(T))
end

function MeasureBase.batched_logdensityof_impl(d::Dirichlet{(:α,)}, X::AbstractArray)
    k = length(d.α)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    α = d.α
    logw = isempty(α) ? zero(float(eltype(α))) : loggamma(sum(α)) - sum(loggamma, α)
    ℓ = MeasureBase.batched_logdensity_def(d, X) .+ logw
    ins = MeasureBase._in_stdsimplex(X)
    return ifelse.(ins, ℓ, oftype.(ℓ, -Inf))
end

function _log_gamma_draw(rng::AbstractRNG, a::T) where {T<:AbstractFloat}
    d = a - one(T) / 3
    c = inv(sqrt(9 * d))
    while true
        z = randn(rng, T)
        v = (1 + c * z)^3
        v > 0 || continue
        u = rand(rng, T)
        if u < 1 - z^4 * (T(331) / T(10000)) || log(u) < z^2 / 2 + d - d * v + d * log(v)
            return log(d) + log(v)
        end
    end
end

function _dirichlet_rand!(x::AbstractVector{T}, rng::AbstractRNG, α::AbstractVector) where {T}
    isempty(x) && return x
    W = float(promote_type(T, eltype(α), Float32))
    k, key_k = 0, W(Inf)
    @inbounds for i in eachindex(x, α)
        a = convert(W, α[i])
        if a < 1
            e = randexp(rng, W)
            xi = _log_gamma_draw(rng, 1 + a) - e / a
            x[i] = convert(T, xi)
            if x[i] == -Inf
                key = log(e) - log(a)
                key < key_k && ((k, key_k) = (i, key))
            end
        else
            x[i] = convert(T, _log_gamma_draw(rng, a))
        end
    end
    m = maximum(x)
    if isfinite(m)
        x .= exp.(x .- m)
        x ./= sum(x)
    else
        x .= eachindex(x) .== k
    end
    return x
end

function _dirichlet_rand!(x::AbstractVector{T}, ::ConstantRNG, α::AbstractVector) where {T}
    isempty(x) && return x
    return fill!(x, inv(convert(T, length(α))))
end

@inline function _check_dirichlet_alpha(α::AbstractVector)
    all(>(0), α) || throw(DomainError(α, "Dirichlet concentration parameters α must be positive"))
    return nothing
end

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::Dirichlet{(:α,)}) where {T}
    _check_dirichlet_alpha(μ.α)
    FT = T <: AbstractFloat ? T : Float64
    x = Vector{FT}(undef, length(μ.α))
    return _dirichlet_rand!(x, rng, μ.α)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    μ::Dirichlet{(:α,)},
    sz::MeasureBase.SizeLike,
)
    MeasureBase._on_host(ctx) || return MeasureBase._rand_default(ctx, μ, sz)
    _check_dirichlet_alpha(μ.α)
    T = MeasureBase.get_precision(ctx)
    sz_ns = MeasureBase.asnonstatic(sz)
    sz_ns === () && return _dirichlet_rand!(Vector{T}(undef, length(μ.α)), MeasureBase.get_rng(ctx), μ.α)
    X = Array{T}(undef, length(μ.α), sz_ns...)
    Xc = reshape(X, length(μ.α), :)
    rng = MeasureBase.get_rng(ctx)
    @inbounds for j in axes(Xc, 2)
        _dirichlet_rand!(@view(Xc[:, j]), rng, μ.α)
    end
    return X
end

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
