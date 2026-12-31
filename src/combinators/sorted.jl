export Sorted

"""
    Sorted(μ::AbstractMeasure, n::Integer)

`n` independent draws from `μ` in increasing order. For the measure of just one of them, like the largest, use
[`OrderStatistic`](@ref).

If `μ` is continuous, each sorted vector can come from `n!` different orders, so its density is `factorial(n)` times
that of `μ^n`.

```jldoctest
julia> d = Sorted(Normal(), 3);

julia> densityof(d, [-0.4, 0.1, 1.7]) ≈ 6 * densityof(Normal()^3, [-0.4, 0.1, 1.7])
true

julia> logdensityof(d, [0.1, -0.4, 1.7])
-Inf
```
"""
struct Sorted{M} <: AbstractMeasure
    μ::M
    n::Int

    function Sorted{M}(μ::M, n::Integer) where {M}
        (!(n isa Bool) && n >= 0) ||
            throw(ArgumentError("Sorted requires a non-negative integer length n, got $n"))
        _check_scalar_measure(:Sorted, μ)
        return new{M}(μ, Int(n))
    end
end

Pretty.tile(d::Sorted) = Pretty.list_layout([Pretty.tile(d.μ), Pretty.tile(d.n)]; prefix = :Sorted)

Sorted(μ::M, n::Integer) where {M} = Sorted{M}(μ, n)

# The log of the number of orders that ties have in common
@inline function _sorted_tie_logfact(x::AbstractVector)
    acc, run = 0.0, 1
    isempty(x) && return acc
    prev = first(x)
    for xi in Iterators.drop(x, 1)
        # `log(2) + log(3) + …`, one factor for each tie
        run = xi == prev ? run + 1 : 1
        run > 1 && (acc += log(run))
        prev = xi
    end
    return acc
end

function MeasureBase.logdensity_def(s::Sorted, x::AbstractVector)
    logdensity_def(s.μ^s.n, x) + loggamma(s.n + 1) - _sorted_tie_logfact(x)
end
@inline MeasureBase.logdensityof_impl(d::Sorted, x) = _checked_logdensityof(d, x)
@inline is_variate(d::Sorted, x) = _fits_space(d, x)
describe_variate(d::Sorted) = _describe_space(d)
MeasureBase.basemeasure(s::Sorted) = basemeasure(s.μ)^s.n

MeasureBase.massof(s::Sorted) = massof(s.μ^s.n)

function MeasureBase.insupportof(s::Sorted, x)
    x isa AbstractVector && length(x) == s.n && issorted(x) && all(insupportof(s.μ), x)
end

function MeasureBase.testvalue(::Type{T}, s::Sorted) where {T}
    FT = T <: AbstractFloat ? T : Float64
    if MeasureBase.preferred_stdmeasure(typeof(s)) === MeasureBase.StdExponential
        s.n == 0 && return FT[]
        cand = MeasureBase.transport_from_std(MeasureBase.StdExponential, s, ones(FT, s.n))
        if all(insupportof(s.μ), cand) && issorted(cand; lt = <)
            return _convert_realtype(T, cand)
        end
    end
    x0 = testvalue(T, s.μ)
    if s.n > 1 && x0 isa AbstractFloat && !_has_atoms(s.μ)
        x0f = FT(x0)
        for step in (one(FT), inv(FT(2 * s.n)), FT(1 // 1024))
            cand = FT[x0f + (i - 1) * step for i in 1:s.n]
            if all(insupportof(s.μ), cand) && issorted(cand; lt = <)
                return _convert_realtype(T, cand)
            end
        end
    end
    return fill(x0, s.n)
end

MeasureBase.mspace_ndims(::Type{<:Sorted}) = 1
MeasureBase.mspace_flatsize(d::Sorted) = (d.n,)
MeasureBase.mspace_elsize(d::Sorted) = (d.n,)

MeasureBase.Adapt.adapt_structure(to, d::Sorted) =
    Sorted(MeasureBase.Adapt.adapt(to, d.μ), d.n)

# The same for each column of `X`
function _sorted_batch_ties(X::AbstractArray, ::Type{R}) where {R<:Real}
    MeasureBase._is_host_array(X) && return _sorted_tie_logfacts(X, R)
    # Ties are rare, so look for them on the device before copying
    any(selectdim(X, 1, 1:(size(X, 1) - 1)) .== selectdim(X, 1, 2:size(X, 1))) || return zero(R)
    ties = _sorted_tie_logfacts(Array(X), R)
    return ties isa AbstractArray ? copyto!(similar(X, R, size(ties)), ties) : ties
end
_sorted_tie_logfacts(x::AbstractVector, ::Type{R}) where {R} = R(_sorted_tie_logfact(x))
function _sorted_tie_logfacts(X::AbstractArray, ::Type{R}) where {R}
    size(X, 1) <= 1 && return FillArrays.Zeros{R}(Base.tail(size(X)))
    columns = reshape(X, size(X, 1), :)
    return reshape(R[_sorted_tie_logfact(@view(columns[:, j])) for j in axes(columns, 2)], Base.tail(size(X)))
end

# Which columns of `X` are sorted. These keep the first dimension, except for a single vector.
@inline _sorted_columns(x::AbstractVector) = issorted(x)
_sorted_columns(X::AbstractArray) = all(selectdim(X, 1, 1:(size(X, 1) - 1)) .<= selectdim(X, 1, 2:size(X, 1)); dims = 1)
@inline _all_in_columns(f::F, x::AbstractVector) where {F} = all(f, x)
_all_in_columns(f::F, X::AbstractArray) where {F} = all(f, X; dims = 1)

function MeasureBase.batched_logdensity_def(s::Sorted, X::AbstractArray)
    n = s.n
    ndims(X) >= 1 && size(X, 1) == n || MeasureBase._throw_size_mismatch()
    ℓ_base = MeasureBase.batched_logdensity_def(s.μ^n, X)
    R = float(eltype(ℓ_base))
    logfact = R(loggamma(n + 1))
    ties = _sorted_batch_ties(X, R)
    return (ℓ_base .+ logfact) .- ties
end

function MeasureBase.batched_logdensityof_impl(s::Sorted, X::AbstractArray)
    n = s.n
    ndims(X) >= 1 && size(X, 1) == n || MeasureBase._throw_size_mismatch()
    ℓ_parent = MeasureBase.batched_logdensityof_impl(s.μ^n, X)
    R = float(eltype(ℓ_parent))
    logfact = R(loggamma(n + 1))
    ties = _sorted_batch_ties(X, R)
    ℓ = (ℓ_parent .+ logfact) .- ties
    ord = _drop_first_dim(_sorted_columns(X))
    return ifelse.(ord, ℓ, oftype.(ℓ, -Inf))
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::Sorted)
    MeasureBase.batched_rand_impl(ctx, d, ())
end

function MeasureBase.batched_rand_impl(
    ctx::MeasureBase.GenContext,
    d::Sorted,
    sz::MeasureBase.SizeLike,
)
    if MeasureBase.get_rng(ctx) isa ConstantRNG
        tv = testvalue(MeasureBase.get_precision(ctx), d)
        return MeasureBase._const_batch(ctx, tv, sz)
    end
    sz_ns = MeasureBase.asnonstatic(sz)
    X = MeasureBase.batched_rand_impl(ctx, d.μ, (d.n, sz_ns...))
    (d.n <= 1 || X isa FillArrays.AbstractFill) && return X
    if sz_ns === ()
        return X isa Array ? sort!(X) : sort(X)
    end
    if X isa Array
        prod(sz_ns) == 0 && return X
        sort!(reshape(X, d.n, :); dims = 1)
        return X
    end
    prod(sz_ns) == 0 && return X
    return reshape(sort(reshape(X, d.n, :); dims = 1), size(X))
end

@inline MeasureBase.getdof(d::Sorted) = d.n * MeasureBase.getdof(d.μ)
@inline MeasureBase.fast_dof(d::Sorted) = d.n * MeasureBase.fast_dof(d.μ)

@inline function MeasureBase.preferred_stdmeasure(::Type{Sorted{M}}) where {M}
    if MeasureBase.mspace_ndims(M) === 0 &&
       MeasureBase.preferred_stdmeasure(M) <: MeasureBase.StdMeasure
        return MeasureBase.StdExponential
    end
    return MeasureBase.NoStdTransport{Sorted{M}}
end

# Transport (Rényi 1953): if `H(x) = -log(P(X > x))`, the values of `H` are sorted draws from an exponential distribution, and
# the distances between those are independent. This uses the tails and not the transport of the parent, which can decrease.

@inline _sorted_hazard(μ, x) = _sorted_hazard(_log_tails(μ, x), insupportof(μ, x))
@inline _sorted_hazard(::MeasureBase.NoSMF, _) = throw(ArgumentError("the transport of a Sorted measure needs `smf`"))
@inline _sorted_hazard((lp, lq)::Tuple, supported) = supported == true ? -lq : oftype(lq, NaN)
@inline _from_sorted_hazard(μ, h) = _from_log_tails(μ, _log1mexp(-h), -h)

function MeasureBase.batched_transport_to_std(::Type{S}, d::Sorted, X::AbstractArray) where {S<:MeasureBase.StdMeasure}
    _check_sorted_transport(d)
    ndims(X) ≥ 1 && size(X, 1) == d.n || MeasureBase._throw_size_mismatch()
    H = broadcast(Base.Fix1(_sorted_hazard, d.μ), X)
    ok = _sorted_columns(X) .& _all_in_columns(!isnan, H)
    E = _sorted_spacing.(ok, d.n:-1:1, d.n, H, circshift(H, 1))
    return S === MeasureBase.StdExponential ? E : MeasureBase.stdconvert(S, MeasureBase.StdExponential, E)
end

function MeasureBase.batched_transport_from_std(::Type{S}, d::Sorted, Z::AbstractArray) where {S<:MeasureBase.StdMeasure}
    _check_sorted_transport(d)
    ndims(Z) ≥ 1 && size(Z, 1) == d.n || MeasureBase._throw_std_length_mismatch()
    E = S === MeasureBase.StdExponential ? Z : MeasureBase.stdconvert(MeasureBase.StdExponential, S, Z)
    H = cumsum(_nan_unless.(_all_in_columns(≥(0), E), E ./ (d.n:-1:1)); dims = 1)
    return broadcast(Base.Fix1(_from_sorted_hazard, d.μ), H)
end

MeasureBase.transport_to_std(S::Type{MeasureBase.StdExponential}, d::Sorted, x::AbstractVector) = MeasureBase.batched_transport_to_std(S, d, x)
MeasureBase.transport_from_std(S::Type{MeasureBase.StdExponential}, d::Sorted, z::AbstractVector) = MeasureBase.batched_transport_from_std(S, d, z)

# Of `k` draws that are left, the next one has the hazard `h`. `max`, because rounding can change the order of ties.
@inline _sorted_spacing(ok, k, n, h, previous) = _nan_unless(ok, k * (k == n ? h : max(h - previous, zero(h))))
_check_sorted_transport(d) = MeasureBase.preferred_stdmeasure(typeof(d)) === MeasureBase.StdExponential ||
    throw(ArgumentError("There's no transport for `$d`, because there's none for `$(d.μ)`"))
