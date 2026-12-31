export asparams

"""
    asparams(::Type{<:ParameterizedMeasure}[, constraints::NamedTuple])
    asparams(::Type{<:ParameterizedMeasure}, s::Symbol)
    asparams(μ::ParameterizedMeasure[, constraints::NamedTuple])
    asparams(μ::ParameterizedMeasure, s::Symbol)
    asparams(d::AffinePushfwd[, constraints::NamedTuple])

Construct a `TransformVariables` bijection mapping unconstrained real vectors
to the parameter space of a `ParameterizedMeasure` or `AffinePushfwd` (requires
loading `TransformVariables`, e.g. `import TransformVariables as TV`).

Passing a measure *instance* `asparams(d)` (rather than a type) is required when
parameter array dimensions live on the instance (e.g. `Dirichlet`, `Categorical`,
`Multinomial`, `DirichletMultinomial`, `MvNormal`, `MvStudentT`, `Wishart`,
`InverseWishart`, or array-parameterized `AffinePushfwd`). Use `constraints`
(e.g. `(n = 10,)` or `(k = 3,)`) to pin discrete or fixed parameters via
[`asConst`](@ref).

```julia
julia> import TransformVariables as TV

julia> asparams(Normal, :σ)
asℝ₊

julia> asparams(Normal{(:μ, :σ)})
TransformVariables.TransformTuple{@NamedTuple{μ::TransformVariables.Identity, σ::TransformVariables.TVExp}}((μ = asℝ, σ = asℝ₊), 2)
```
"""
function asparams end

###############################################################################
# What every `MeasureFamily` has in common

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::MeasureFamily)
    T = MeasureBase.get_precision(ctx)
    return _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, d))
end

# By default, MeasureBase sends draws from a standard measure through the quantile function. That's needed on
# devices, and it gives static arrays for static sizes. Otherwise, a family's own sampler is faster.
@inline MeasureBase.batched_rand_impl(ctx::MeasureBase.GenContext, d::MeasureFamily, sz::MeasureBase.SizeLike) =
    MeasureBase._on_host(ctx) ? _rand_on_host(ctx, d, sz) : MeasureBase._rand_default(ctx, d, sz)

@inline _rand_on_host(ctx, d, sz) = MeasureBase._batched_rand_pointwise(ctx, d, sz)
@inline _rand_on_host(ctx, d, sz::MeasureBase.StaticSizeLike) = MeasureBase._rand_default(ctx, d, sz)
@inline _rand_on_host(ctx, d, ::Tuple{}) = MeasureBase.rand_impl(ctx, d)

# Measures can be variates too, for example of `pushfwd(Normal, prior)`
@inline MeasureBase.convert_realtype(::Type{T}, d::MeasureFamily) where {T<:Real} = d

function MeasureBase.Adapt.adapt_structure(to, d::P) where {P<:MeasureFamily}
    return constructorof(P)(map(x -> _adapt_param(to, x), paramsof(d)))
end

_adapt_param(to, x) = MeasureBase.Adapt.adapt(to, x)
_adapt_param(to, C::Cholesky) =
    Cholesky(MeasureBase.Adapt.adapt(to, getfield(C, :factors)), getfield(C, :uplo), getfield(C, :info))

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
