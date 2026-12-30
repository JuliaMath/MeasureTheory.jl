# abstract type AbstractOrderedVector{T} <: AbstractVector{T} end

# struct OrderedVector{T} <: AbstractOrderedVector{T}
#     data::Vector{T}
# end

# as(::Type{OrderedVector}, transformation::TV.AbstractTransform, dim::Int) =
#     Ordered(transformation, dim)

export Ordered
struct Ordered{T<:TV.AbstractTransform} <: TV.VectorTransform
    transformation::T
    dim::Int
end

TV.dimension(t::Ordered) = t.dim

addlogjac(ℓ, Δℓ) = ℓ + Δℓ
addlogjac(::TV.NoLogJac, Δℓ) = TV.NoLogJac()

using MappedArrays

const OrderedΔx = -8.0

function _in_tv_codomain(t::Ordered, y)
    y isa AbstractVector && length(y) == t.dim || return false
    for i in eachindex(y)
        _in_tv_codomain(t.transformation, y[i]) || return false
        i > firstindex(y) && !(y[i-1] < y[i]) && return false
    end
    return true
end

_tv_default_varsize(f::TVTransform{<:Ordered}) = (f.t.dim,)

# See https://mc-stan.org/docs/2_27/reference-manual/ordered-vector.html
function TV.transform_with(flag::TV.LogJacFlag, t::Ordered, x_in, index::T) where {T}
    transformation, len = (t.transformation, t.dim)
    @assert TV.dimension(transformation) == 1
    FT = float(eltype(x_in))
    if len == 0
        return (similar(x_in, FT, 0), TV.logjac_zero(flag, FT), index)
    end

    (lo_raw, hi_raw) = bounds(transformation)
    lo = lo_raw isa Real && !(lo_raw isa AbstractFloat) ? FT(lo_raw) : (lo_raw isa Float64 && FT === Float32 ? FT(lo_raw) : lo_raw)
    hi = hi_raw isa Real && !(hi_raw isa AbstractFloat) ? FT(hi_raw) : (hi_raw isa Float64 && FT === Float32 ? FT(hi_raw) : hi_raw)

    Δx = oftype(zero(FT), OrderedΔx)
    f_shift = Base.Fix2(+, Δx)
    Tx = typeof(zero(eltype(x_in)) + Δx)
    x = MappedArrays.ReadonlyMappedArray{Tx,ndims(x_in),typeof(x_in),typeof(f_shift)}(f_shift, x_in)

    (y1, ℓ, _) = TV.transform_with(flag, as(Real, lo, hi), x, index)
    y = similar(x_in, typeof(y1), len)
    @inbounds y[1] = y1
    index += 1

    @inbounds for i in 2:len
        if hi isa Real && !(y[i-1] < hi)
            y[i] = y[i-1]
            Δℓ = flag isa TV.LogJac ? oftype(float(y1), -Inf) : TV.NoLogJac()
        else
            (y[i], Δℓ, _) = TV.transform_with(flag, as(Real, y[i-1], hi), x, index)
        end
        ℓ = addlogjac(ℓ, Δℓ)
        index += 1
    end

    return (y, ℓ, index)
end

TV.inverse_eltype(t::Ordered, ::Type{T}) where {T<:AbstractVector} = float(eltype(T))
TV.inverse_eltype(t::Ordered, y::AbstractVector) = float(eltype(y))

Ordered(n::Int) = Ordered(asℝ, n)

function TV.inverse_at!(x::AbstractVector, index, t::Ordered, y::AbstractVector)
    length(y) == t.dim || throw(DimensionMismatch("expected length $(t.dim), got $(length(y))"))
    t.dim == 0 && return index
    (lo, hi) = bounds(t.transformation)
    Δx = convert(eltype(x), OrderedΔx)

    @inbounds x[index] = TV.inverse(as(Real, lo, hi), y[1]) - Δx
    index += 1

    @inbounds for i in 2:length(y)
        x[index] = TV.inverse(as(Real, y[i-1], hi), y[i]) - Δx
        index += 1
    end
    return index
end

export Sorted

"""
    Sorted(μ, n::Int)

Joint distribution of `n` i.i.d. draws from a univariate measure `μ` sorted in
nondecreasing order `x[1] ≤ x[2] ≤ … ≤ x[n]`. For the marginal distribution of
a single rank `r`, see [`OrderStatistic`](@ref).
"""
struct Sorted{M} <: AbstractMeasure
    μ::M
    n::Int
end

@inline function _sorted_tie_logfact(x::AbstractVector)
    n = length(x)
    n ≤ 1 && return 0.0
    acc = 0.0
    run = 1
    @inbounds for i in 2:n
        if x[i] == x[i-1]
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
MeasureBase.logdensity_def(::Sorted, x) = _neg_inf(x)
MeasureBase.basemeasure(s::Sorted) = basemeasure(s.μ)^s.n
MeasureBase.massof(s::Sorted) = massof(s.μ)^s.n
function MeasureBase.insupportof(s::Sorted, x)
    x isa AbstractVector && length(x) == s.n && issorted(x) && all(insupportof(s.μ), x)
end
function MeasureBase.testvalue(::Type{T}, s::Sorted) where {T}
    if applicable(as, s.μ)
        tr = as(s)
        if tr isa TV.AbstractTransform
            FT = T <: AbstractFloat ? T : Float64
            return _convert_realtype(T, TV.transform(tr, zeros(FT, TV.dimension(tr))))
        end
    end
    return fill(testvalue(T, s.μ), s.n)
end

as(s::Sorted) = Ordered(as(s.μ), s.n)

MeasureBase.mspace_ndims(::Type{<:Sorted}) = 1
MeasureBase.mspace_flatsize(d::Sorted) = (d.n,)
MeasureBase.mspace_elsize(d::Sorted) = (d.n,)

MeasureBase.Adapt.adapt_structure(to, d::Sorted) =
    Sorted(MeasureBase.Adapt.adapt(to, d.μ), d.n)

function _sorted_batch_ties(X::AbstractVector, ::Type{R}) where {R<:Real}
    return R(_sorted_tie_logfact(X))
end

function _sorted_batch_ties(X::AbstractArray, ::Type{R}) where {R<:Real}
    n = size(X, 1)
    if n <= 1
        return FillArrays.Zeros{R}(Base.tail(size(X)))
    end
    if MeasureBase._is_host_array(X)
        Xc = reshape(X, n, :)
        ties = R[R(_sorted_tie_logfact(@view(Xc[:, j]))) for j in axes(Xc, 2)]
        return reshape(ties, Base.tail(size(X)))
    end
    eq_adj = selectdim(X, 1, 1:(n - 1)) .== selectdim(X, 1, 2:n)
    any(eq_adj) || return zero(R)
    Xc_host = Array(reshape(X, n, :))
    ties = R[R(_sorted_tie_logfact(@view(Xc_host[:, j]))) for j in axes(Xc_host, 2)]
    out = similar(X, R, Base.tail(size(X)))
    copyto!(out, reshape(ties, Base.tail(size(X))))
    return out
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
    R = float(MeasureBase._logd_realtype(eltype(ℓ_base)))
    c = R(loggamma(n + 1))
    ties = _sorted_batch_ties(X, R)
    return ℓ_base .+ c .- ties
end

function MeasureBase.batched_logdensityof_impl(s::Sorted, X::AbstractArray)
    n = s.n
    ndims(X) >= 1 && size(X, 1) == n || MeasureBase._throw_size_mismatch()
    ℓ_base = MeasureBase.batched_logdensityof_impl(s.μ^n, X)
    R = float(MeasureBase._logd_realtype(eltype(ℓ_base)))
    c = R(loggamma(n + 1))
    ties = _sorted_batch_ties(X, R)
    ℓ = ℓ_base .+ c .- ties
    mask = _sorted_batch_mask(X)
    return ifelse.(mask, ℓ, oftype.(ℓ, -Inf))
end

function Random.rand!(rng::AbstractRNG, d::Sorted, x::AbstractArray)
    for i in eachindex(x)
        x[i] = rand(rng, d.μ)
    end
    sort!(x)
    return x
end

Random.rand!(d::Sorted, x::AbstractArray) = rand!(Random.default_rng(), d, x)

function Base.rand(rng::AbstractRNG, T::Type, d::Sorted)
    x = [rand(rng, T, d.μ) for _ in 1:d.n]
    sort!(x)
    return x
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
    E_ord = broadcast(
        xi -> MeasureBase.transport_to_std(MeasureBase.StdExponential, d.μ, xi),
        X,
    )
    T = float(eltype(E_ord))
    out = similar(E_ord, T, size(X))
    if n > 0
        Xc = reshape(X, n, :)
        Ec = reshape(E_ord, n, :)
        Oc = reshape(out, n, :)
        Oc[1, :] .= n .* @view(Ec[1, :])
        @inbounds for i in 2:n
            Oc[i, :] .= (n - i + 1) .* max.(zero(T), @view(Ec[i, :]) .- @view(Ec[i - 1, :]))
        end
        @inbounds for j in axes(Xc, 2)
            if !insupportof(d, @view(Xc[:, j]))
                Oc[:, j] .= T(NaN)
            end
        end
    end
    return S === MeasureBase.StdExponential ? out :
           MeasureBase.stdconvert(S, MeasureBase.StdExponential, out)
end

function MeasureBase.batched_transport_from_std(
    ::Type{S},
    d::Sorted,
    U::AbstractArray,
) where {S<:MeasureBase.StdMeasure}
    if MeasureBase.preferred_stdmeasure(typeof(d)) !== MeasureBase.StdExponential
        throw(ArgumentError("Measures of type $(typeof(d)) have no transport via standard measures"))
    end
    Z = S === MeasureBase.StdExponential ? U :
        MeasureBase.stdconvert(MeasureBase.StdExponential, S, U)
    Z isa AbstractVector &&
        return MeasureBase.transport_from_std(MeasureBase.StdExponential, d, Z)
    n = d.n
    ndims(Z) >= 1 && size(Z, 1) == n || MeasureBase._throw_std_length_mismatch()
    Zc = reshape(Z, n, :)
    TZ = float(eltype(Z))
    Ec = Matrix{TZ}(undef, size(Zc))
    if n > 0
        Ec[1, :] .= @view(Zc[1, :]) ./ n
        @inbounds for i in 2:n
            Ec[i, :] .= @view(Ec[i - 1, :]) .+ @view(Zc[i, :]) ./ (n - i + 1)
        end
        @inbounds for j in axes(Zc, 2)
            col = @view(Zc[:, j])
            if !all(ei -> !isnan(ei) && ei ≥ zero(ei), col)
                Ec[:, j] .= TZ(NaN)
            end
        end
    end
    E_shaped = reshape(Ec, size(Z))
    return broadcast(
        ei -> MeasureBase.transport_from_std(MeasureBase.StdExponential, d.μ, ei),
        E_shaped,
    )
end

# logdensity_def(d, rand(d))

# TV.transform_with(TV.LogJac(), Ordered(asℝ, 4), zeros(4), 1)
# TV.transform_with(TV.LogJac(), Ordered(asℝ, 4), randn(4), 1)

# d = Pushforward(Ordered(10), Normal()^10, false)
# logdensity_def(Lebesgue(ℝ)^10, rand(d))
