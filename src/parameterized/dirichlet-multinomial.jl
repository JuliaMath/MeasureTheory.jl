# DirichletMultinomial compound count distribution

export DirichletMultinomial

using FillArrays

@parameterized DirichletMultinomial(n, α)

@doc """
    DirichletMultinomial(n, α::AbstractVector)
    DirichletMultinomial(n::Integer, k::Integer, α::Real)
    DirichletMultinomial(n = n, μ = μ, ν = ν)

Dirichlet-multinomial compound count distribution over `k`-element non-negative
integer count vectors summing to `n ≥ 0`, obtained by integrating
`p ~ Dirichlet(α)` out of `Multinomial(n, p)`.

Supports concentration vector `(n, α)`, symmetric `(n, k, α)`, and simplex-mean /
concentration `(n, μ, ν)` (`α = (μ ./ sum(μ)) .* ν`, aliases `df` / `nu` / `κ` / `kappa` → `ν`).
""" DirichletMultinomial

@kwstruct DirichletMultinomial(n, α)
@kwstruct DirichletMultinomial(n, μ, ν)

@kwalias DirichletMultinomial [
    df    => ν
    nu    => ν
    κ     => ν
    kappa => ν
]

function DirichletMultinomial(n::Integer, k::Integer, α::Real)
    (!(n isa Bool) && !(k isa Bool) && k >= 0) ||
        throw(ArgumentError("DirichletMultinomial(n, k, α) requires non-Bool integers with k >= 0"))
    return DirichletMultinomial((n = n, α = Fill(α, Int(k))))
end

@inline _dirmult_len(d::DirichletMultinomial{(:n, :α)}) = length(d.α)
@inline _dirmult_len(d::DirichletMultinomial{(:n, :μ, :ν)}) = length(d.μ)

@inline _dirmult_alpha(d::DirichletMultinomial{(:n, :α)}) = d.α
@inline _dirmult_alpha(d::DirichletMultinomial{(:n, :μ, :ν)}) = (d.μ ./ sum(d.μ)) .* d.ν

@inline _dirmult_valid_params(d::DirichletMultinomial{(:n, :α)}) =
    !(d.n isa Bool) && _isnonneg_int(d.n) && all(_ispos_real, d.α)
@inline _dirmult_valid_params(d::DirichletMultinomial{(:n, :μ, :ν)}) =
    !(d.n isa Bool) && _isnonneg_int(d.n) && _ispos_real(d.ν) && all(_ispos_real, d.μ)

MeasureBase.mspace_ndims(::Type{<:DirichletMultinomial}) = 1
MeasureBase.mspace_flatsize(d::DirichletMultinomial) = (_dirmult_len(d),)
MeasureBase.mspace_elsize(d::DirichletMultinomial) = (_dirmult_len(d),)
MeasureBase.massof(::DirichletMultinomial) = static(1.0)
MeasureBase.basemeasure(d::DirichletMultinomial) = Counting()^_dirmult_len(d)

@inline function MeasureBase.insupportof(d::DirichletMultinomial, x)
    x isa AbstractVector || return false
    length(x) == _dirmult_len(d) || return false
    _dirmult_valid_params(d) || return false
    all(_isnonneg_int, x) || return false
    return sum(x) == d.n
end

@inline function MeasureBase.logdensity_def(d::DirichletMultinomial, x)
    α = _dirmult_alpha(d)
    Base.require_one_based_indexing(α, x)
    T = float(promote_type(typeof(d.n), eltype(α), eltype(x)))
    isempty(α) && return d.n == 0 ? zero(T) : oftype(zero(T), -Inf)
    n_s = _nonneg(d.n)
    α0 = sum(_pos, α)
    s = T(loggamma(n_s + 1)) + T(loggamma(α0)) - T(loggamma(n_s + α0))
    @inbounds for j in Base.OneTo(min(length(x), length(α)))
        xj = _nonneg(x[j])
        αj = _pos(α[j])
        s += T(loggamma(xj + αj)) - T(loggamma(αj)) - T(loggamma(xj + 1))
    end
    return convert(T, s)
end

@inline function _dirmult_cell_logd(αj, xj)
    xn = _nonneg(xj)
    αp = _pos(αj)
    return loggamma(xn + αp) - loggamma(αp) - loggamma(xn + 1)
end

function MeasureBase.batched_logdensity_def(d::DirichletMultinomial, X::AbstractArray)
    α = _dirmult_alpha(d)
    k = length(α)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    T = float(promote_type(typeof(d.n), eltype(α), eltype(X)))
    if k == 0
        v0 = d.n == 0 ? zero(T) : oftype(zero(T), -Inf)
        out = fill(v0, Base.tail(size(X)))
        return X isa AbstractVector ? only(out) : out
    end
    n_s = _nonneg(d.n)
    α0 = sum(_pos, α)
    c0 = T(loggamma(n_s + 1) + loggamma(α0) - loggamma(n_s + α0))
    bc = Broadcast.instantiate(Broadcast.broadcasted(_dirmult_cell_logd, α, X))
    return MeasureBase._sum_leading_logd(bc, static(1); init = zero(T)) .+ c0
end

function MeasureBase.batched_logdensityof_impl(d::DirichletMultinomial, X::AbstractArray)
    k = _dirmult_len(d)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    ℓ = MeasureBase.batched_logdensity_def(d, X)
    if !_dirmult_valid_params(d)
        return X isa AbstractVector ? oftype(ℓ, -Inf) : fill(oftype(first(ℓ), -Inf), Base.tail(size(X)))
    end
    ins = _multinomial_batch_insupport(d.n, X)
    return ifelse.(ins, ℓ, oftype.(ℓ, -Inf))
end

function MeasureBase.testvalue(::Type{T}, d::DirichletMultinomial) where {T}
    α = _dirmult_alpha(d)
    l = length(α)
    nd = Static.dynamic(d.n)
    x = zeros(typeof(nd), l)
    l > 0 && (x[argmax(α)] = nd)
    return x
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::DirichletMultinomial) where {T}
    _dirmult_valid_params(d) ||
        throw(DomainError(paramsof(d), "Invalid DirichletMultinomial parameters"))
    rng isa ConstantRNG && return testvalue(T, d)
    α = _dirmult_alpha(d)
    if isempty(α)
        d.n == 0 || throw(DomainError(d.n, "Empty DirichletMultinomial requires n == 0"))
        return Int[]
    end
    p = rand(rng, Float64, Dirichlet(α))
    return rand(rng, T, Multinomial(round(Int, d.n), p))
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::DirichletMultinomial,
    sz::MeasureBase.SizeLike,
)
    _dirmult_valid_params(d) ||
        throw(DomainError(paramsof(d), "Invalid DirichletMultinomial parameters"))
    MeasureBase._on_host(ctx) || return MeasureBase._rand_default(ctx, d, sz)
    rng = MeasureBase.get_rng(ctx)
    sz_ns = MeasureBase.asnonstatic(sz)
    if rng isa ConstantRNG
        return MeasureBase._const_batch(ctx, testvalue(Float64, d), sz)
    end
    sz_ns === () && return rand(rng, Float64, d)
    α = _dirmult_alpha(d)
    k = length(α)
    ni = round(Int, d.n)
    if k == 0
        ni == 0 || throw(DomainError(d.n, "Empty DirichletMultinomial requires n == 0"))
        return zeros(Int, 0, sz_ns...)
    end
    n_draws = prod(sz_ns)
    n_draws == 0 && return Array{Int}(undef, k, sz_ns...)
    out = Array{Int}(undef, k, sz_ns...)
    oc = reshape(out, k, :)
    p_buf = Vector{Float64}(undef, k)
    _check_dirichlet_alpha(α)
    @inbounds for j in axes(oc, 2)
        _dirichlet_rand!(p_buf, rng, α)
        _rand_multinomial!(@view(oc[:, j]), rng, ni, p_buf)
    end
    return out
end

function Statistics.mean(d::DirichletMultinomial)
    α = _dirmult_alpha(d)
    return (d.n / sum(α)) .* α
end

function Statistics.var(d::DirichletMultinomial)
    α = _dirmult_alpha(d)
    α0 = sum(α)
    p = α ./ α0
    c = (d.n + α0) / (one(α0) + α0)
    return (d.n * c) .* p .* (one(eltype(p)) .- p)
end
Statistics.std(d::DirichletMultinomial) = sqrt.(var(d))

function Statistics.cov(d::DirichletMultinomial)
    α = _dirmult_alpha(d)
    α0 = sum(α)
    p = α ./ α0
    scale = d.n * (d.n + α0) / (one(α0) + α0)
    sp = scale .* p
    return Diagonal(sp) - sp * transpose(p)
end
