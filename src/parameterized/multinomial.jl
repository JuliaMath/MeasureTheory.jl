# Multinomial distribution

export Multinomial

@parameterized Multinomial(n, p)

MeasureBase.mspace_ndims(::Type{<:Multinomial}) = 1
MeasureBase.mspace_flatsize(d::Multinomial{(:n, :p)}) = (length(d.p),)
MeasureBase.mspace_elsize(d::Multinomial{(:n, :p)}) = (length(d.p),)
MeasureBase.massof(::Multinomial) = static(1.0)

MeasureBase.basemeasure(d::Multinomial{(:n, :p)}) = Counting()^length(d.p)

@inline function MeasureBase.insupportof(d::Multinomial{(:n, :p)}, x)
    x isa AbstractVector || return false
    length(x) == length(d.p) || return false
    all(_isnonneg_int, x) || return false
    sum(x) == d.n || return false
    return true
end

@kwstruct Multinomial(n, p)

@inline function MeasureBase.logdensity_def(d::Multinomial{(:n, :p)}, x)
    p = d.p
    s = float(loggamma(d.n + 1))
    @inbounds for j in Base.OneTo(min(length(x), length(p)))
        xj = _nonneg(x[j])
        s += _xlogy(xj, p[j]) - loggamma(xj + 1)
    end
    return s
end

@inline function _multinomial_cell_logd(pj, xj)
    xn = _nonneg(xj)
    return _xlogy(xn, pj) - loggamma(xn + 1)
end

@inline _multinomial_valid_count(x, n) =
    isfinite(x) & isinteger(x) & (x >= zero(x)) & (x <= n)

@inline _multinomial_sat_add(a::UInt, b::UInt) = min(a, typemax(UInt) - b) + b
Base.reduce_empty(::typeof(_multinomial_sat_add), ::Type{UInt}) = UInt(0)

function _multinomial_batch_insupport(n, X::AbstractVector)
    (n >= 0 && isinteger(n)) || return false
    return all(_isnonneg_int, X) && sum(X) == n
end

function _multinomial_batch_insupport(n, X::AbstractArray)
    if !(n >= 0 && isinteger(n))
        return fill(false, Base.tail(size(X)))
    end
    un = UInt(Integer(n))
    counts = map(X) do x
        ok = _multinomial_valid_count(x, n)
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

function MeasureBase.batched_logdensityof_impl(d::Multinomial{(:n, :p)}, X::AbstractArray)
    k = length(d.p)
    ndims(X) >= 1 && size(X, 1) == k || MeasureBase._throw_size_mismatch()
    ℓ = MeasureBase.batched_logdensity_def(d, X)
    ins = _multinomial_batch_insupport(d.n, X)
    return ifelse.(ins, ℓ, oftype.(ℓ, -Inf))
end

function Base.rand(rng::AbstractRNG, T::Type, μ::Multinomial)
    _dist_rand(rng, T, Dists.Multinomial(μ.n, μ.p))
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::Multinomial{(:n, :p)},
    sz::MeasureBase.SizeLike,
)
    rng = MeasureBase.get_rng(ctx)
    sz_ns = MeasureBase.asnonstatic(sz)
    if rng isa ConstantRNG
        return MeasureBase._const_batch(ctx, testvalue(Float64, d), sz)
    end
    dist = Dists.Multinomial(d.n, d.p)
    sz_ns === () && return rand(rng, dist)
    n_draws = prod(sz_ns)
    n_draws == 0 && return Array{Int}(undef, length(d.p), sz_ns...)
    return reshape(rand(rng, dist, n_draws), length(d.p), sz_ns...)
end

distproxy(d::Multinomial{(:n, :p)}) = Dists.Multinomial(d.n, d.p)

function MeasureBase.testvalue(::Type{T}, d::Multinomial{(:n, :p)}) where {T}
    l = length(d.p)
    x = zeros(typeof(d.n), l)
    l > 0 && (x[argmax(d.p)] = d.n)
    return x
end
