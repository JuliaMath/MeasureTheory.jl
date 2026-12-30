# Multinomial distribution

export Multinomial

@parameterized Multinomial(n, p)

@doc """
    Multinomial(n, p)
    Multinomial(; n, p)
    Multinomial(; n, logp)

Multinomial distribution over `k`-element non-negative integer count vectors
`x` summing to integer `n ≥ 0`, given `n` independent trials with category
probability vector `p` (`p_j ≥ 0`, `sum(p) == 1`) or unnormalized log-weight
vector `logp` of length `k`.
""" Multinomial

@inline _multinom_len(d::Multinomial{(:n, :p)}) = length(d.p)
@inline _multinom_len(d::Multinomial{(:n, :logp)}) = length(d.logp)
MeasureBase.mspace_ndims(::Type{<:Multinomial}) = 1
MeasureBase.mspace_flatsize(d::Multinomial) = (_multinom_len(d),)
MeasureBase.mspace_elsize(d::Multinomial) = (_multinom_len(d),)
MeasureBase.massof(::Multinomial) = static(1.0)

MeasureBase.basemeasure(d::Multinomial) = Counting()^_multinom_len(d)

@inline function MeasureBase.insupportof(d::Multinomial, x)
    x isa AbstractVector || return false
    length(x) == _multinom_len(d) || return false
    all(_isnonneg_int, x) || return false
    sum(x) == d.n || return false
    return true
end

@kwstruct Multinomial(n, p)
@kwstruct Multinomial(n, logp)

@inline function MeasureBase.logdensity_def(d::Multinomial{(:n, :p)}, x)
    p = d.p
    s = float(loggamma(d.n + 1))
    @inbounds for j in Base.OneTo(min(length(x), length(p)))
        xj = _nonneg(x[j])
        s += _xlogy(xj, p[j]) - loggamma(xj + 1)
    end
    return s
end

@inline function MeasureBase.logdensity_def(d::Multinomial{(:n, :logp)}, x)
    lp = d.logp
    Base.require_one_based_indexing(lp)
    T = float(promote_type(typeof(d.n), eltype(lp), eltype(x)))
    isempty(lp) && return d.n == 0 ? zero(T) : oftype(zero(T), -Inf)
    lse = LogExpFunctions.logsumexp(lp)
    !isfinite(lse) && return oftype(zero(T), -Inf)
    s = T(loggamma(d.n + 1))
    @inbounds for j in Base.OneTo(min(length(x), length(lp)))
        xj = _nonneg(x[j])
        s += _mul_logp(xj, lp[j] - lse) - loggamma(xj + 1)
    end
    return s
end

@inline function _multinomial_cell_logd(pj, xj)
    xn = _nonneg(xj)
    return _xlogy(xn, pj) - loggamma(xn + 1)
end

@inline function _multinomial_cell_logit_logd(lpj, xj)
    xn = _nonneg(xj)
    return _mul_logp(xn, lpj) - loggamma(xn + 1)
end

@inline _multinomial_valid_count(x, n) =
    isfinite(x) & isinteger(x) & (x >= zero(x)) & (x <= n)

@inline _multinomial_sat_add(a::UInt, b::UInt) = min(a, typemax(UInt) - b) + b
Base.reduce_empty(::typeof(_multinomial_sat_add), ::Type{UInt}) = UInt(0)

function _multinomial_batch_insupport(n, X::AbstractVector)
    (0 <= n <= typemax(Int) && isinteger(n)) || return false
    return all(_isnonneg_int, X) && sum(X) == n
end

function _multinomial_batch_insupport(n, X::AbstractArray)
    if !(0 <= n <= typemax(Int) && isinteger(n))
        return fill(false, Base.tail(size(X)))
    end
    ni = trunc(Int, n)
    un = UInt(ni)
    counts = map(X) do x
        ok = _multinomial_valid_count(x, ni)
        ok ? UInt(trunc(Int, x)) : typemax(UInt)
    end
    totals = reduce(_multinomial_sat_add, counts; dims = 1, init = UInt(0))
    return reshape(totals .== un, Base.tail(size(X)))
end

function MeasureBase.batched_logdensity_def(d::Multinomial{(:n, :p)}, X::AbstractArray)
    k = length(d.p)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    logn_fact = float(loggamma(d.n + 1))
    T = float(promote_type(typeof(logn_fact), eltype(d.p), eltype(X)))
    bc = Broadcast.instantiate(Broadcast.broadcasted(_multinomial_cell_logd, d.p, X))
    return MeasureBase._sum_leading_logd(bc, static(1); init = zero(T)) .+ T(logn_fact)
end

function MeasureBase.batched_logdensity_def(d::Multinomial{(:n, :logp)}, X::AbstractArray)
    lp = d.logp
    Base.require_one_based_indexing(lp)
    k = length(lp)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    logn_fact = float(loggamma(d.n + 1))
    T = float(promote_type(typeof(logn_fact), eltype(lp), eltype(X)))
    if k == 0
        out = fill(d.n == 0 ? zero(T) : oftype(zero(T), -Inf), Base.tail(size(X)))
        return X isa AbstractVector ? only(out) : out
    end
    lse = LogExpFunctions.logsumexp(lp)
    if !isfinite(lse)
        out = fill(oftype(zero(T), -Inf), Base.tail(size(X)))
        return X isa AbstractVector ? only(out) : out
    end
    lp_norm = lp .- lse
    bc = Broadcast.instantiate(Broadcast.broadcasted(_multinomial_cell_logit_logd, lp_norm, X))
    return MeasureBase._sum_leading_logd(bc, static(1); init = zero(T)) .+ T(logn_fact)
end

function MeasureBase.batched_logdensityof_impl(d::Multinomial, X::AbstractArray)
    k = _multinom_len(d)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    ℓ = MeasureBase.batched_logdensity_def(d, X)
    ins = _multinomial_batch_insupport(d.n, X)
    return ifelse.(ins, ℓ, oftype.(ℓ, -Inf))
end

function _multinomial_norm_probs(d::Multinomial{(:n, :p)})
    p = d.p
    tot = sum(p)
    return [float(v) / tot for v in p]
end

function _multinomial_norm_probs(d::Multinomial{(:n, :logp)})
    lp = d.logp
    any(isnan, lp) && throw(DomainError(lp, "Multinomial logp cannot contain NaN"))
    any(v -> isinf(v) && !signbit(v), lp) &&
        throw(DomainError(lp, "Multinomial logp cannot contain +Inf"))
    lse = LogExpFunctions.logsumexp(lp)
    isfinite(lse) || throw(DomainError(lp, "Multinomial logp cannot be all -Inf"))
    p = [exp(v - lse) for v in lp]
    tot = sum(p)
    return [v / tot for v in p]
end

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::Multinomial) where {T}
    (_isnonneg_int(μ.n) && μ.n <= typemax(Int)) ||
        throw(DomainError(μ.n, "Multinomial requires integer n ≥ 0"))
    rng isa ConstantRNG && return testvalue(T, μ)
    probs = _multinomial_norm_probs(μ)
    out = Vector{Int}(undef, length(probs))
    return _rand_multinomial!(out, rng, trunc(Int, μ.n), probs)
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::Multinomial,
    sz::MeasureBase.SizeLike,
)
    (_isnonneg_int(d.n) && d.n <= typemax(Int)) ||
        throw(DomainError(d.n, "Multinomial requires integer n ≥ 0"))
    rng = MeasureBase.get_rng(ctx)
    sz_ns = MeasureBase.asnonstatic(sz)
    if rng isa ConstantRNG
        return MeasureBase._const_batch(ctx, testvalue(Float64, d), sz)
    end
    sz_ns === () && return rand(rng, Int, d)
    probs = _multinomial_norm_probs(d)
    n_draws = prod(sz_ns)
    k = length(probs)
    n_draws == 0 && return Array{Int}(undef, k, sz_ns...)
    ni = trunc(Int, d.n)
    out = Array{Int}(undef, k, sz_ns...)
    oc = reshape(out, k, :)
    @inbounds for j in axes(oc, 2)
        _rand_multinomial!(@view(oc[:, j]), rng, ni, probs)
    end
    return out
end

function MeasureBase.testvalue(::Type{T}, d::Multinomial{(:n, :p)}) where {T}
    l = length(d.p)
    nd = Static.dynamic(d.n)
    x = zeros(typeof(nd), l)
    l > 0 && (x[argmax(d.p)] = nd)
    return x
end

function MeasureBase.testvalue(::Type{T}, d::Multinomial{(:n, :logp)}) where {T}
    l = length(d.logp)
    nd = Static.dynamic(d.n)
    x = zeros(typeof(nd), l)
    l > 0 && (x[argmax(d.logp)] = nd)
    return x
end

function _multinom_probs_ad(d::Multinomial{(:n, :p)})
    tot = sum(d.p)
    return d.p ./ tot
end

function _multinom_probs_ad(d::Multinomial{(:n, :logp)})
    lse = LogExpFunctions.logsumexp(d.logp)
    return exp.(d.logp .- lse)
end

Statistics.mean(d::Multinomial) = d.n .* _multinom_probs_ad(d)

function Statistics.var(d::Multinomial)
    p = _multinom_probs_ad(d)
    return d.n .* p .* (one(eltype(p)) .- p)
end

Statistics.std(d::Multinomial) = sqrt.(var(d))

function Statistics.cov(d::Multinomial)
    p = _multinom_probs_ad(d)
    np = d.n .* p
    return Diagonal(np) - np * transpose(p)
end
