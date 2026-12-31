# `MvNormal` and `MvStudentT` are images of a standard measure under an affine map

const AffineMultivariate = Union{MvNormal,MvStudentT}

@inline function _check_param_dims(::Type{<:AffineMultivariate}, par)
    A = last(par)
    A isa UniformScaling && throw(ArgumentError("Use a matrix with a specified size, e.g. 4.0I(3) instead of 4.0I"))
    A isa Number && !haskey(par, :μ) &&
        throw(ArgumentError("a scalar scale requires a location vector μ to specify the dimension"))
    haskey(par, :μ) && par.μ isa AbstractVector || return
    # A scale maps to the variate space and an inverse scale maps out of it.
    A isa Union{AbstractMatrix,Factorization} || return
    n = size(A, haskey(par, :λ) ? 2 : 1)
    length(par.μ) == n || throw(DimensionMismatch("the location has length $(length(par.μ)), expected $n"))
    return
end

@inline _with_proxy(f::F, d::AffineMultivariate) where {F} =
    with_affine_params(par -> f(affine(par, _affine_parent(d, _source_size(par)))), paramsof(d))
@inline MeasureBase.proxy(d::AffineMultivariate) = _with_proxy(identity, d)
# The root here always carries the variate size or the affine map.
@inline _root(d::AffineMultivariate) = rootmeasure(d)
@inline _parent_logdensity(m::AffineMultivariate, z) = MeasureBase.logdensityof_impl(m, z)
supportdim(d::AffineMultivariate) = with_affine_params(_source_size, paramsof(d))
# A number as `σ` or `λ` doesn't say how long a variate is, but `μ` does
@inline _source_size(par) = (k = supportdim(par); k === () ? size(par.μ) : k)

MeasureBase.@useproxy AffineMultivariate

MeasureBase.mspace_ndims(::Type{<:AffineMultivariate}) = 1
MeasureBase.mspace_flatsize(d::AffineMultivariate) = _variate_size(paramsof(d))
MeasureBase.mspace_elsize(d::AffineMultivariate) = _variate_size(paramsof(d))

MeasureBase.preferred_stdmeasure(::Type{<:MvNormal}) = StdNormal
MeasureBase.preferred_stdmeasure(::Type{<:MvStudentT}) = StdLogistic

@inline _logdensityof_variate(d::AffineMultivariate, x) = _with_proxy(p -> _parent_logdensity(p, x), d)
@inline MeasureBase.batched_logdensity_def(d::AffineMultivariate, X::AbstractArray) =
    _with_proxy(p -> MeasureBase.batched_logdensity_def(p, X), d)
@inline MeasureBase.batched_logdensityof_impl(d::AffineMultivariate, X::AbstractArray) =
    _with_proxy(p -> MeasureBase.batched_logdensityof_impl(p, X), d)

@inline MeasureBase.transport_to_std(::Type{S}, d::AffineMultivariate, x) where {S<:StdMeasure} =
    _with_proxy(p -> transport_to_std(S, p, x), d)
@inline MeasureBase.transport_from_std(::Type{S}, d::AffineMultivariate, z) where {S<:StdMeasure} =
    _with_proxy(p -> transport_from_std(S, p, z), d)
@inline MeasureBase.batched_transport_to_std(::Type{S}, d::AffineMultivariate, X::AbstractArray) where {S<:StdMeasure} =
    _with_proxy(p -> MeasureBase.batched_transport_to_std(S, p, X), d)
@inline MeasureBase.batched_transport_from_std(::Type{S}, d::AffineMultivariate, Z::AbstractArray) where {S<:StdMeasure} =
    _with_proxy(p -> MeasureBase.batched_transport_from_std(S, p, Z), d)

MeasureBase.rand_impl(ctx::GenContext, d::AffineMultivariate) = batched_rand_impl(ctx, d, ())
function MeasureBase.batched_rand_impl(ctx::GenContext, d::AffineMultivariate, sz::MeasureBase.SizeLike)
    return with_affine_params(paramsof(d)) do par
        Z = _standard_draws(ctx, d, _source_size(par), sz)
        X = _mv_from_columns(_apply_to_draw!(par, _mv_as_columns(Z)), Z)
        _with_eltype(get_precision(ctx), X)
    end
end

_with_eltype(::Type{T}, X::AbstractArray{T}) where {T} = X
_with_eltype(::Type{T}, X) where {T} = MeasureBase.convert_realtype(T, X)

_standard_draws(ctx, ::MvNormal, k, sz) = MeasureBase._randn_bulk(ctx, (k..., MeasureBase.size_tuple(sz)...))
_standard_draws(ctx, d::MvStudentT, k, sz) = batched_rand_impl(ctx, _affine_parent(d, k), sz)

###############################################################################
# Moments: a Student's t variate has those of the normal one, scaled by the variance of `StudentT(ν)`

@inline _normal_image(d::AffineMultivariate) =
    with_affine_params(par -> affine(par, Normal()^_source_size(par)), paramsof(d))
_scale_variance(::MvNormal, V) = V
_scale_variance(d::MvStudentT, V) = (v = var(StudentT(d.ν)); isfinite(v) ? v .* V : fill(oftype(v * one(eltype(V)), v), size(V)))

Statistics.mean(d::MvNormal) = mean(_normal_image(d))
Statistics.mean(d::MvStudentT) = (m = mean(_normal_image(d)); d.ν > 1 ? m : fill(oftype(float(first(m)), NaN), size(m)))
Statistics.cov(d::AffineMultivariate) = _scale_variance(d, cov(_normal_image(d)))
Statistics.var(d::AffineMultivariate) = _scale_variance(d, var(_normal_image(d)))
Statistics.std(d::AffineMultivariate) = sqrt.(var(d))
