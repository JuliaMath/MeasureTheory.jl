# Dirichlet distribution
using MeasureBase: StdSimplex

export Dirichlet

using FillArrays

@parameterized Dirichlet(α)

@doc """
    Dirichlet(α::AbstractVector)
    Dirichlet(k::Integer, α::Real)
    Dirichlet(μ = μ, ν = ν)

Dirichlet distribution on the `(k - 1)`-dimensional unit simplex `StdSimplex(k)`
with positive concentration vector `α` (symmetric `Fill(α, k)`, or simplex mean
vector `μ ∈ StdSimplex(k)` and total concentration `ν > 0` with `α = μ .* ν`),
density `∏_j x_j^(α_j - 1) / B(α)` relative to `Lebesgue(StdSimplex(k))`,
and conjugate conditioning `Dirichlet(...) | stat` with [`CategoricalSuffStat`](@ref).

Keyword aliases: `df` / `nu` / `κ` / `kappa` → `ν`.
""" Dirichlet

@kwstruct Dirichlet(α)
@kwstruct Dirichlet(μ, ν)

@kwalias Dirichlet [
    df    => ν
    nu    => ν
    κ     => ν
    kappa => ν
]

Dirichlet(k::Integer, α) = Dirichlet(Fill(α, k))

@inline _dirichlet_len(d::Dirichlet{(:α,)}) = length(d.α)
@inline _dirichlet_len(d::Dirichlet{(:μ, :ν)}) = length(d.μ)

@inline _dirichlet_alpha(d::Dirichlet{(:α,)}) = d.α
@inline _dirichlet_alpha(d::Dirichlet{(:μ, :ν)}) = (d.μ ./ sum(d.μ)) .* d.ν
MeasureBase.mspace_ndims(::Type{<:Dirichlet}) = 1
MeasureBase.mspace_flatsize(d::Dirichlet) = (_dirichlet_len(d),)
MeasureBase.mspace_elsize(d::Dirichlet) = (_dirichlet_len(d),)
MeasureBase.massof(::Dirichlet) = static(1.0)

@inline function MeasureBase.basemeasure(μ::Dirichlet)
    α = _dirichlet_alpha(μ)
    logw = loggamma(sum(α)) - sum(loggamma, α)
    return WeightedMeasure(logw, Lebesgue(StdSimplex(length(α))))
end

@inline function MeasureBase.logdensity_def(d::Dirichlet, x)
    α = _dirichlet_alpha(d)
    (isempty(α) || isempty(x)) && return 0.0
    mapreduce(
        ((αj, xj),) -> _xlogy(αj - 1, _nonneg(xj)),
        MeasureBase._add_logdensities,
        zip(α, x),
    )
end

function MeasureBase.batched_logdensity_def(d::Dirichlet, X::AbstractArray)
    α = _dirichlet_alpha(d)
    k = length(α)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    T = float(promote_type(eltype(α), eltype(X)))
    bc = Broadcast.instantiate(
        Broadcast.broadcasted((a, x) -> _xlogy(a - 1, _nonneg(x)), α, X),
    )
    return MeasureBase._sum_leading_logd(bc, static(1); init = zero(T))
end

function MeasureBase.batched_logdensityof_impl(d::Dirichlet, X::AbstractArray)
    α = _dirichlet_alpha(d)
    k = length(α)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    logw = isempty(α) ? zero(float(eltype(α))) : loggamma(sum(α)) - sum(loggamma, α)
    ℓ = MeasureBase.batched_logdensity_def(d, X) .+ logw
    ins = MeasureBase._in_stdsimplex(X)
    return ifelse.(ins, ℓ, oftype.(ℓ, -Inf))
end

function _dirichlet_rand!(x::AbstractVector{T}, rng::AbstractRNG, α::AbstractVector) where {T}
    isempty(x) && return x
    W = float(promote_type(T, eltype(α), Float32))
    k, key_k = 0, W(Inf)
    @inbounds for i in eachindex(x, α)
        a = convert(W, α[i])
        if a < 1
            e = randexp(rng, W)
            xi = log(_gamma_draw(rng, 1 + a)) - e / a
            x[i] = convert(T, xi)
            if x[i] == -Inf
                key = log(e) - log(a)
                key < key_k && ((k, key_k) = (i, key))
            end
        else
            x[i] = convert(T, log(_gamma_draw(rng, a)))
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

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::Dirichlet) where {T}
    α = _dirichlet_alpha(μ)
    _check_dirichlet_alpha(α)
    FT = T <: AbstractFloat ? T : Float64
    x = Vector{FT}(undef, length(α))
    return _dirichlet_rand!(x, rng, α)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    μ::Dirichlet,
    sz::MeasureBase.SizeLike,
)
    MeasureBase._on_host(ctx) || return MeasureBase._rand_default(ctx, μ, sz)
    α = _dirichlet_alpha(μ)
    _check_dirichlet_alpha(α)
    T = MeasureBase.get_precision(ctx)
    sz_ns = MeasureBase.asnonstatic(sz)
    sz_ns === () && return _dirichlet_rand!(Vector{T}(undef, length(α)), MeasureBase.get_rng(ctx), α)
    X = Array{T}(undef, length(α), sz_ns...)
    Xc = reshape(X, length(α), :)
    rng = MeasureBase.get_rng(ctx)
    @inbounds for j in axes(Xc, 2)
        _dirichlet_rand!(@view(Xc[:, j]), rng, α)
    end
    return X
end

function MeasureBase.testvalue(::Type{T}, d::Dirichlet) where {T}
    n = _dirichlet_len(d)
    Fill(inv(convert(T, n)), n)
end

@inline _dirichlet_valid_params(d::Dirichlet{(:α,)}) = all(_ispos_real ∘ _primal_val, d.α)
@inline _dirichlet_valid_params(d::Dirichlet{(:μ, :ν)}) =
    _ispos_real(_primal_val(d.ν)) && all(_ispos_real ∘ _primal_val, d.μ)

@inline function MeasureBase.insupportof(d::Dirichlet, x)
    _dirichlet_valid_params(d) && x isa AbstractVector && x ∈ StdSimplex(_dirichlet_len(d))
end

Statistics.mean(d::Dirichlet{(:α,)}) = d.α ./ sum(d.α)
Statistics.mean(d::Dirichlet{(:μ, :ν)}) = d.μ ./ sum(d.μ)

function Statistics.var(d::Dirichlet)
    α = _dirichlet_alpha(d)
    α0 = sum(α)
    p = α ./ α0
    return p .* (one(eltype(p)) .- p) ./ (α0 + one(α0))
end

Statistics.std(d::Dirichlet) = sqrt.(var(d))

function Statistics.cov(d::Dirichlet)
    α = _dirichlet_alpha(d)
    α0 = sum(α)
    p = α ./ α0
    denom = inv(α0 + one(α0))
    dp = denom .* p
    return Diagonal(dp) - dp * transpose(p)
end

@inline MeasureBase.getdof(d::Dirichlet) = max(_dirichlet_len(d) - 1, 0)
@inline MeasureBase.fast_dof(d::Dirichlet) = MeasureBase.getdof(d)
MeasureBase.preferred_stdmeasure(::Type{<:Dirichlet}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::Dirichlet,
    x::AbstractVector,
)
    length(x) == _dirichlet_len(d) || MeasureBase._throw_size_mismatch()
    return _dirichlet_to_stdlogistic_vec(_dirichlet_alpha(d), x)
end

@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::Dirichlet,
    l::AbstractVector,
)
    length(l) == MeasureBase.getdof(d) || MeasureBase._throw_std_length_mismatch()
    return _dirichlet_from_stdlogistic_vec(_dirichlet_alpha(d), l)
end

@inline function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::Dirichlet,
    X::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    ndims(X) >= 1 && size(X, 1) == _dirichlet_len(d) || MeasureBase._throw_size_mismatch()
    L = _dirichlet_batched_to_stdlogistic(_dirichlet_alpha(d), X)
    return S === MeasureBase.StdLogistic ? L :
           MeasureBase.stdconvert(S, MeasureBase.StdLogistic, L)
end

@inline function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::Dirichlet,
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    ndims(Z) >= 1 && size(Z, 1) == MeasureBase.getdof(d) ||
        MeasureBase._throw_std_length_mismatch()
    L = S === MeasureBase.StdLogistic ? Z :
        MeasureBase.stdconvert(MeasureBase.StdLogistic, S, Z)
    return _dirichlet_batched_from_stdlogistic(_dirichlet_alpha(d), L)
end
