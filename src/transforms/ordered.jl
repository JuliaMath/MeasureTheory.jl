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

MeasureBase.mspace_ndims(::Type{<:Pushforward{<:CallableTransform{<:Ordered}}}) = 1
MeasureBase.mspace_flatsize(d::Pushforward{<:CallableTransform{<:Ordered}}) = (d.f.x.dim,)
MeasureBase.mspace_elsize(d::Pushforward{<:CallableTransform{<:Ordered}}) = (d.f.x.dim,)

function MeasureBase.basemeasure(
    pf::Pushforward{TV.CallableTransform{T},<:MeasureBase.PowerMeasure{LebesgueBase},False},
) where {T<:Ordered}
    LebesgueBase()^pf.f.x.dim
end
function MeasureBase.basemeasure(
    pb::Pullback{TV.CallableTransform{T},<:MeasureBase.PowerMeasure{LebesgueBase},False},
) where {T<:Ordered}
    LebesgueBase()^pb.f.x.dim
end
function MeasureBase.basemeasure(
    pf::Pushforward{TV.CallableTransform{T},<:MeasureBase.PowerMeasure{Lebesgue{typeof(ℝ)}},False},
) where {T<:Ordered}
    Lebesgue(ℝ)^pf.f.x.dim
end
function MeasureBase.basemeasure(
    pb::Pullback{TV.CallableTransform{T},<:MeasureBase.PowerMeasure{Lebesgue{typeof(ℝ)}},False},
) where {T<:Ordered}
    Lebesgue(ℝ)^pb.f.x.dim
end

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
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, d))
end

# logdensity_def(d, rand(d))

# TV.transform_with(TV.LogJac(), Ordered(asℝ, 4), zeros(4), 1)
# TV.transform_with(TV.LogJac(), Ordered(asℝ, 4), randn(4), 1)

# d = Pushforward(Ordered(10), Normal()^10, false)
# logdensity_def(Lebesgue(ℝ)^10, rand(d))
