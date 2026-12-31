export asparams

"""
    asparams(M::Type[, fixed::NamedTuple])
    asparams(μ[, fixed::NamedTuple])
    asparams(M_or_μ, name::Symbol)

A transform from real numbers to the parameters of a family `M`, or of the family of a measure `μ`. This needs
`import TransformVariables as TV`.

Parameters in `fixed` keep the given value. If you pass a measure, so do parameters that can't change continuously, like
the number of trials of a `Binomial`. You need to pass a measure if a parameter is an array, because only the measure
knows its size.

With a name, you get the transform for that parameter alone.

```jldoctest
julia> import TransformVariables as TV

julia> t = asparams(Normal{(:μ, :σ)})
[1:2] NamedTuple of transformations
  [1:1] :μ → asℝ
  [2:2] :σ → asℝ₊

julia> TV.transform(t, [1.5, 0.0])
(μ = 1.5, σ = 1.0)

julia> asparams(Binomial(10, 0.4), :p)
as𝕀 (dimension 1)
```
"""
function asparams end

###############################################################################
# What every `MeasureFamily` has in common

# Measures can be variates too, for example of `pushfwd(Normal, prior)`
@inline MeasureBase.convert_realtype(::Type{T}, d::MeasureFamily) where {T<:Real} = d

function MeasureBase.Adapt.adapt_structure(to, d::P) where {P<:MeasureFamily}
    return constructorof(P)(map(x -> _adapt_param(to, x), paramsof(d)))
end

_adapt_param(to, x) = MeasureBase.Adapt.adapt(to, x)
_adapt_param(to, C::Cholesky) =
    Cholesky(MeasureBase.Adapt.adapt(to, getfield(C, :factors)), getfield(C, :uplo), getfield(C, :info))

@inline MeasureBase.logdensityof_impl(d::MeasureFamily, x) = _checked_logdensityof(d, x)
@inline is_variate(d::MeasureFamily, x) = _fits_space(d, x)
describe_variate(d::MeasureFamily) = _describe_space(d)

###############################################################################
# Families of measures on the numbers

@inline MeasureBase.mspace_flatsize(::Type{<:ScalarFamily}) = ()
@inline MeasureBase.mspace_elsize(::ScalarFamily) = ()

"""
    PreparedLogDensity(d)

The log-density of `d` as a function. The base measure contains the normalizing constant, which often takes most of the
time, so it's computed only once.
"""
struct PreparedLogDensity{D,B} <: Function
    d::D
    base::B
end

@inline PreparedLogDensity(d::ScalarFamily) = PreparedLogDensity(d, basemeasure(d))

@inline function (f::PreparedLogDensity)(x)
    ℓ = logdensity_def(f.d, x) + MeasureBase.logdensityof_impl(f.base, x)
    return MeasureBase._checksupport(insupportof(f.d, x), convert(_numtype(f.d, x), ℓ))
end

@inline _logdensityof_variate(d::ScalarFamily, x) = PreparedLogDensity(d)(x)

# Batch reductions use positions. Iterating a lazy broadcast with offset axes
# can ask its axes for index 1, even when the first axis starts elsewhere.
# A view over plain ranges gives one-based positions without copying the data.
@inline function _positional_batch(X)
    Base.has_offset_axes(X) || return X
    return view(X, map(ax -> first(ax):last(ax), axes(X))...)
end

@inline MeasureBase.batched_logdensityof_impl(d::ScalarFamily, X::AbstractArray{<:Real}) =
    Broadcast.instantiate(Broadcast.broadcasted(PreparedLogDensity(d), _positional_batch(X)))

# Shared flat-batch column helpers for 1D array-variate measures `(k, batch_dims...)`
@inline _mv_as_columns(x::AbstractVecOrMat) = x
@inline _mv_as_columns(X::AbstractArray) =
    reshape(X, (size(X, 1), prod(Base.tail(size(X)))))

@inline _mv_from_columns(y::AbstractVector, ::AbstractVector) = y
@inline _mv_from_columns(Y::AbstractMatrix, X::AbstractMatrix) = Y
@inline _mv_from_columns(Y::AbstractMatrix, X::AbstractArray) =
    reshape(Y, (size(Y, 1), Base.tail(size(X))...))

@inline _mv_column_sums(f, z::AbstractVector) =
    sum(f, z; init = zero(float(eltype(z))))
@inline _mv_column_sums(f, Z::AbstractMatrix) =
    vec(sum(f, Z; dims = 1, init = zero(float(eltype(Z)))))

@inline _mv_column_all(f, z::AbstractVector) = all(f, z)
@inline _mv_column_all(f, Z::AbstractMatrix) = vec(all(f, Z; dims = 1))

@inline _mv_batch_results(r::Number, ::AbstractVector) = r
@inline _mv_batch_results(r::AbstractVector, ::AbstractMatrix) = r
@inline _mv_batch_results(r::AbstractVector, X::AbstractArray) =
    reshape(r, Base.tail(size(X)))

@inline _mv_masked(ℓ::Number, ins::Bool) = ifelse(ins, ℓ, oftype(ℓ, -Inf))
@inline _mv_masked(ℓ::AbstractArray, ins) = ifelse.(ins, ℓ, eltype(ℓ)(-Inf))

@inline _mv_as_row(x::Number) = x
@inline _mv_as_row(ins::AbstractVector) = reshape(ins, 1, :)
@inline _mv_nan_columns(Z::AbstractArray, ins) =
    ifelse.(_mv_as_row(ins), Z, float(eltype(Z))(NaN))
