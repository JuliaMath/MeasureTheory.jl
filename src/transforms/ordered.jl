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

bounds(::TV.Identity) = (-TV.∞, TV.∞)
bounds(::TV.TVExp) = (0.0, TV.∞)
bounds(::TV.TVLogistic) = (0.0, 1.0)
@static if isdefined(TV, :TVSoftPlus)
    bounds(::TV.TVSoftPlus) = (0.0, TV.∞)
end
@static if isdefined(TV, :TVCauchy)
    bounds(::TV.TVCauchy) = (0.0, 1.0)
end
@static if isdefined(TV, :TVInterval)
    bounds(t::TV.TVInterval) = (t.left, t.right)
end

_shift_bound(s, ::TV.Infinity{pos}) where {pos} = TV.Infinity{pos}()
_shift_bound(s, x::Real) = x + s

_scale_bound(c, ::TV.Infinity{pos}) where {pos} = TV.Infinity{pos == (c > 0)}()
_scale_bound(c, x::Real) = c * x

_neg_bound(::TV.Infinity{pos}) where {pos} = TV.Infinity{!pos}()
_neg_bound(x::Real) = -x

_apply_bound(t::TV.TVShift, (lo, hi)) = (_shift_bound(t.shift, lo), _shift_bound(t.shift, hi))
function _apply_bound(t::TV.TVScale, (lo, hi))
    a, b = _scale_bound(t.scale, lo), _scale_bound(t.scale, hi)
    return t.scale ≥ 0 ? (a, b) : (b, a)
end
_apply_bound(::TV.TVNeg, (lo, hi)) = (_neg_bound(hi), _neg_bound(lo))

function bounds(t::TV.CompositeScalarTransform)
    ts = t.transforms
    return foldr(_apply_bound, Base.front(ts); init = bounds(last(ts)))
end

const OrderedΔx = -8.0

# See https://mc-stan.org/docs/2_27/reference-manual/ordered-vector.html
function TV.transform_with(flag::TV.LogJacFlag, t::Ordered, x, index::T) where {T}
    transformation, len = (t.transformation, t.dim)
    @assert TV.dimension(transformation) == 1
    y = similar(x, len)

    (lo, hi) = bounds(transformation)

    f_shift = Base.Fix2(+, OrderedΔx)
    Tx = typeof(zero(eltype(x)) + OrderedΔx)
    x = MappedArrays.ReadonlyMappedArray{Tx,ndims(x),typeof(x),typeof(f_shift)}(f_shift, x)

    @inbounds (y[1], ℓ, _) = TV.transform_with(flag, as(Real, lo, hi), x, index)
    index += 1

    @inbounds for i in 2:len
        (y[i], Δℓ, _) = TV.transform_with(flag, as(Real, y[i-1], hi), x, index)
        ℓ = addlogjac(ℓ, Δℓ)
        index += 1
    end

    return (y, ℓ, index)
end

TV.inverse_eltype(t::Ordered, ::Type{T}) where {T<:AbstractVector} = float(eltype(T))
TV.inverse_eltype(t::Ordered, y::AbstractVector) = float(eltype(y))

Ordered(n::Int) = Ordered(asℝ, n)

function TV.inverse_at!(x::AbstractVector, index, t::Ordered, y::AbstractVector)
    (lo, hi) = bounds(t.transformation)

    @inbounds x[index] = TV.inverse(as(Real, lo, hi), y[1]) - OrderedΔx
    index += 1

    @inbounds for i in 2:length(y)
        x[index] = TV.inverse(as(Real, y[i-1], hi), y[i]) - OrderedΔx
        index += 1
    end
    return index
end

export Sorted
struct Sorted{M} <: AbstractMeasure
    μ::M
    n::Int
end

MeasureBase.logdensity_def(s::Sorted, x) = logdensity_def(s.μ^s.n, x) + loggamma(s.n + 1)
MeasureBase.basemeasure(s::Sorted) = basemeasure(s.μ)^s.n
MeasureBase.massof(s::Sorted) = massof(s.μ)^s.n
function MeasureBase.insupportof(s::Sorted, x)
    x isa AbstractVector && length(x) == s.n && issorted(x) && all(insupportof(s.μ), x)
end
MeasureBase.testvalue(::Type{T}, s::Sorted) where {T} = fill(testvalue(T, s.μ), s.n)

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
