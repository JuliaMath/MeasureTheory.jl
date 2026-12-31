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
        MeasureBase.mspace_elsize(μ) === () ||
            throw(ArgumentError("Sorted requires a scalar measure, got $(nameof(typeof(μ)))"))
        return new{M}(μ, Int(n))
    end
end

Pretty.tile(d::Sorted) = Pretty.list_layout([Pretty.tile(d.μ), Pretty.tile(d.n)]; prefix = :Sorted)

Sorted(μ::M, n::Integer) where {M} = Sorted{M}(μ, n)

@inline function _sorted_tie_logfact(x::AbstractVector)
    n = length(x)
    n ≤ 1 && return 0.0
    acc = 0.0
    run = 1
    @inbounds for i in 2:n
        if x[i] == x[i - 1]
            run += 1
        else
            run > 1 && (acc += loggamma(run + 1))
            run = 1
        end
    end
    run > 1 && (acc += loggamma(run + 1))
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

# The log of the number of orders that ties have in common, for each column of `X`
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

@inline _sorted_batch_mask(X::AbstractVector) = issorted(X)
function _sorted_batch_mask(X::AbstractArray)
    n = size(X, 1)
    n <= 1 && return true
    ord = all(selectdim(X, 1, 1:(n - 1)) .<= selectdim(X, 1, 2:n); dims = 1)
    return reshape(ord, Base.tail(size(X)))
end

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
    ord = _sorted_batch_mask(X)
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

function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdExponential},
    d::Sorted,
    x::AbstractVector,
)
    n = d.n
    length(x) == n || MeasureBase._throw_size_mismatch()
    E = map(xi -> MeasureBase.transport_to_std(MeasureBase.StdExponential, d.μ, xi), x)
    T = float(eltype(E))
    insupportof(d, x) || return fill(T(NaN), n)
    out = similar(E, T, n)
    n == 0 && return out
    out[1] = n * E[1]
    @inbounds for i in 2:n
        out[i] = (n - i + 1) * max(zero(T), E[i] - E[i - 1])
    end
    return out
end

function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdExponential},
    d::Sorted,
    e::AbstractVector,
)
    n = d.n
    length(e) == n || MeasureBase._throw_std_length_mismatch()
    if n == 0
        x0 = MeasureBase.transport_from_std(
            MeasureBase.StdExponential,
            d.μ,
            zero(float(eltype(e))),
        )
        return similar(e, float(typeof(x0)), 0)
    end
    valid = all(ei -> !isnan(ei) && ei ≥ zero(ei), e)
    acc = float(e[1]) / n
    x1 = MeasureBase.transport_from_std(MeasureBase.StdExponential, d.μ, acc)
    T = float(typeof(x1))
    valid || return fill(T(NaN), n)
    out = Vector{T}(undef, n)
    out[1] = x1
    @inbounds for i in 2:n
        acc += float(e[i]) / (n - i + 1)
        out[i] = MeasureBase.transport_from_std(MeasureBase.StdExponential, d.μ, acc)
    end
    return out
end

function MeasureBase.batched_transport_to_std(
    ::Type{S},
    d::Sorted,
    X::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    if MeasureBase.preferred_stdmeasure(typeof(d)) !== MeasureBase.StdExponential
        throw(ArgumentError("Measures of type $(typeof(d)) have no transport via standard measures"))
    end
    if X isa AbstractVector
        e = MeasureBase.transport_to_std(MeasureBase.StdExponential, d, X)
        return S === MeasureBase.StdExponential ? e :
               MeasureBase.stdconvert(S, MeasureBase.StdExponential, e)
    end
    n = d.n
    ndims(X) >= 1 && size(X, 1) == n || MeasureBase._throw_size_mismatch()
    E = broadcast(
        xi -> MeasureBase.transport_to_std(MeasureBase.StdExponential, d.μ, xi),
        X,
    )
    T = float(eltype(E))
    trail = Base.tail(size(X))
    n == 0 && return similar(E, T, 0, trail...)
    Ec = reshape(E, n, :)
    out = similar(E, T, size(Ec))
    if n == 1
        out .= Ec
    else
        selectdim(out, 1, 1) .= n .* selectdim(Ec, 1, 1)
        for i in 2:n
            selectdim(out, 1, i) .=
                (n - i + 1) .* max.(zero(T), selectdim(Ec, 1, i) .- selectdim(Ec, 1, i - 1))
        end
    end
    ord = reshape(_sorted_batch_mask(X), 1, size(Ec, 2))
    any_nan = any(isnan.(Ec); dims = 1)
    bad = (.!ord) .| any_nan
    out .= ifelse.(bad, T(NaN), out)
    res = reshape(out, n, trail...)
    return S === MeasureBase.StdExponential ? res :
           MeasureBase.stdconvert(S, MeasureBase.StdExponential, res)
end

function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::Sorted,
    Z::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    if MeasureBase.preferred_stdmeasure(typeof(d)) !== MeasureBase.StdExponential
        throw(ArgumentError("Measures of type $(typeof(d)) have no transport via standard measures"))
    end
    if Z isa AbstractVector
        e = S === MeasureBase.StdExponential ? Z :
            MeasureBase.stdconvert(MeasureBase.StdExponential, S, Z)
        return MeasureBase.transport_from_std(MeasureBase.StdExponential, d, e)
    end
    n = d.n
    ndims(Z) >= 1 && size(Z, 1) == n || MeasureBase._throw_std_length_mismatch()
    E = S === MeasureBase.StdExponential ? Z :
        MeasureBase.stdconvert(MeasureBase.StdExponential, S, Z)
    TE = float(eltype(E))
    trail = Base.tail(size(E))
    if n == 0
        x0 = MeasureBase.transport_from_std(MeasureBase.StdExponential, d.μ, zero(TE))
        return similar(E, float(typeof(x0)), 0, trail...)
    end
    Ec = reshape(E, n, :)
    valid = all((.!isnan.(Ec)) .& (Ec .>= zero(TE)); dims = 1)
    acc = similar(E, TE, size(Ec))
    selectdim(acc, 1, 1) .= selectdim(Ec, 1, 1) ./ n
    for i in 2:n
        selectdim(acc, 1, i) .=
            selectdim(acc, 1, i - 1) .+ selectdim(Ec, 1, i) ./ (n - i + 1)
    end
    acc_safe = ifelse.(valid, acc, zero(TE))
    Yc = broadcast(
        ei -> MeasureBase.transport_from_std(MeasureBase.StdExponential, d.μ, ei),
        acc_safe,
    )
    TY = float(eltype(Yc))
    Yc_out = ifelse.(valid, Yc, TY(NaN))
    return reshape(Yc_out, n, trail...)
end
