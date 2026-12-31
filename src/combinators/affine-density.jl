# The density, base measure and support of an affine measure
#
# If `f` maps `z` to `x`, the density of `affine(f, m)` at `x` is the one of `m` at `z`, divided by the factor by which `f`
# stretches a volume. What a volume is depends on the root measure of `m`. For Lebesgue measure on the numbers it's a
# length, and a scale `σ` stretches it by `|σ|`. An atom has no length, so its mass stays the same.
#
# A root measure can have both, like the one of a censored measure or of a vector where some coordinates are zero. So this
# depends on the point, and we count the dimensions of the root measure around `z`.

# These are the same everywhere
const _VolumeRoot = Union{LebesgueBase,MeasureBase.PowerMeasure{LebesgueBase},SubspaceLebesgue}

@inline MeasureBase.logdensityof_impl(d::AffinePushfwd, x) = _checked_logdensityof(d, x)
@inline is_variate(d::AffinePushfwd, x) = _fits_space(d, x)
describe_variate(d::AffinePushfwd) = _describe_space(d)

@inline _logdensityof_variate(d::AffinePushfwd, x) = _affine_logd(d, x, _root(parent(d)))
@inline _affine_logd(d::_ScalarAffine, x::Real, ::LebesgueBase) = first(_affine_logd_and_preimage(d, x, LebesgueBase()))
@inline function _affine_logd(d, x, r)
    ℓ, z = _affine_logd_and_preimage(d, x, r)
    _needs_subspace_check(d.f) || return ℓ
    return _primal_val(ℓ) == -Inf || _in_affine_image(d.f, z, x) ? ℓ : oftype(ℓ, -Inf)
end

# This doesn't check whether `x` is in the image of `f`
@inline function _affine_logd_and_preimage(d, x, r::_VolumeRoot)
    stretch = _log_stretch(d.f, r)
    z = _affine_pullback(d.f, x)
    return (_minus_log_stretch(_parent_logdensity(parent(d), z), stretch), z)
end
@inline function _affine_logd_and_preimage(d, x, r)
    z = _affine_preimage(d, x, r)
    ℓ = _parent_logdensity(parent(d), z)
    # Outside of the support, there's no volume to look at
    _primal_val(ℓ) > -Inf || return (ℓ, z)
    return (_minus_log_stretch(ℓ, _log_stretch(d.f, _root_at(r, parent(d), z), z)), z)
end

# Keep nested affine maps out of the recursive generic density dispatch.
@inline _parent_logdensity(m, z) = logdensityof(m, z)
@inline _parent_logdensity(m::AffinePushfwd, z) =
    is_variate(m, z) ? _affine_logd(m, z, _root(parent(m))) : _logdensityof_other(m, z)

function MeasureBase.batched_logdensityof_impl(d::AffinePushfwd, Y::AbstractArray)
    # MeasureBase sends single array variates here too. Avoid treating them
    # as a matrix of columns, especially for nested maps.
    n = MeasureBase._stream_ndims(d)
    n isa Static.StaticInteger && ndims(Y) == n && MeasureBase._is_host_array(Y) &&
        return _checked_logdensityof(d, Y)
    r = _root(parent(d))
    _has_flat_batches(d, r) || return MeasureBase._default_batched_kernel(MeasureBase.logdensityof_impl, d, Y, MeasureBase._stream_ndims(d))
    ℓ, Z = _batched_affine_logd_and_preimage(d, Y, r)
    _needs_subspace_check(d.f) || return ℓ
    return ifelse.(_drop_first_dim(_columns_in_affine_image(d.f, Z, Y)), ℓ, oftype.(ℓ, -Inf))
end
@inline _has_flat_batches(d, r) =
    r isa _VolumeRoot && all(m -> MeasureBase._stream_ndims(m) isa Static.StaticInteger, (d, parent(d)))
@inline function _batched_affine_logd_and_preimage(d, Y, r)
    stretch = _log_stretch(d.f, r)
    Z = _affine_pullback(d.f, Y)
    return (_minus_log_stretch(MeasureBase.batched_logdensityof_impl(parent(d), Z), stretch), Z)
end
@inline _minus_log_stretch(ℓ, ::StaticFloat64{0.0}) = ℓ
@inline _minus_log_stretch(ℓ, s) = MeasureBase._lazy_combine_ladj(ℓ, -s)
@inline _minus_log_stretch(ℓ::Number, ::StaticFloat64{0.0}) = ℓ
# `-Inf` stays `-Inf`, and a scale without an inverse gives that everywhere
@inline _minus_log_stretch(ℓ::Number, s) =
    ifelse(_primal_val(ℓ) == -Inf || _primal_val(s) == Inf, oftype(ℓ - s, -Inf), ℓ - s)

@inline function MeasureBase.insupportof(d::AffinePushfwd, x)
    _has_size(x, MeasureBase.mspace_elsize(d)) || return false
    z = _affine_preimage(d, x)
    insupportof(parent(d), z) || return false
    return !_needs_subspace_check(d.f) || _in_affine_image(d.f, z, x)
end

@inline _atom_logmass(d::AffinePushfwd, x) = _atom_logmass(parent(d), _affine_preimage(d, x))

###############################################################################
# Base measures

# On the line, this follows the base measures of the parent. In general, it goes to the root measure in one step, because `f`
# can stretch a part of a base measure more than another one.
@inline function MeasureBase.basemeasure(d::AffinePushfwd)
    r = _root(parent(d))
    return r isa LebesgueBase ? affine(d.f, basemeasure(parent(d))) : _image_root(d.f, r)
end
@inline MeasureBase.logdensity_def(d::AffinePushfwd, x) = _affine_logd_def(d, x, _root(parent(d)))
@inline _affine_logd_def(d, x, ::LebesgueBase) = logdensity_def(parent(d), _affine_pullback(d.f, x))
@inline _affine_logd_def(d, x, r) = first(_affine_logd_and_preimage(d, x, r))
function MeasureBase.batched_logdensity_def(d::AffinePushfwd, Y::AbstractArray)
    r = _root(parent(d))
    r isa LebesgueBase && return MeasureBase.batched_logdensity_def(parent(d), _affine_pullback(d.f, Y))
    _has_flat_batches(d, r) || return MeasureBase._default_batched_kernel(MeasureBase.logdensity_def, d, Y, MeasureBase._stream_ndims(d))
    return MeasureBase._materialize(first(_batched_affine_logd_and_preimage(d, Y, r)))
end
@inline MeasureBase.basemeasure_depth(d::AffinePushfwd) = _affine_depth(d, _root(parent(d)))
@inline _affine_depth(d, ::LebesgueBase) = invoke(MeasureBase.basemeasure_depth, Tuple{Any}, d)
# Counting measures on lattices are their own base measures
@inline _affine_depth(d, r) = _image_root(d.f, r) isa typeof(d) ? static(0) : static(1)

affine(f::AffineTransform, r::_VolumeRoot) = weightedmeasure(-_log_stretch(f, r), _image_root(f, r))
affine(f::AffineTransform, d::Dirac) = _image_root(f, d)

# The root measure of `affine(f, m)`, if `r` is the one of `m`
_image_root(f::AffineTransform, r::LebesgueBase) = r
function _image_root(f::AffineTransform, r::MeasureBase.PowerMeasure{LebesgueBase})
    _check_parent_size(f, size(r))
    # The type of the root shouldn't depend on the size of a matrix
    _is_square_by_type(f) && return r
    _needs_subspace_check(f) && _check_injective(f)
    return SubspaceLebesgue(paramsof(f))
end
function _image_root(f::AffineTransform, r::SubspaceLebesgue)
    g = AffineTransform(paramsof(r))
    σ = _scale(f, _columns(g))
    return SubspaceLebesgue((μ = f(_shift(g, zeros(eltype(σ), size(σ, 1)))), σ = σ))
end
_image_root(f::AffineTransform, J::MeasureBase.MeasureJoin) =
    MeasureBase._measure_join(map(r -> _image_root(f, r), J.roots))
function _image_root(f::AffineTransform, r::MeasureBase.AbstractProductMeasure)
    kind = MeasureBase._root_kind(r)
    kind isa MeasureBase._AtomicRoot && return AffinePushfwd(f, r)
    kind isa MeasureBase._ContinuousRoot && return _image_root(f, LebesgueBase()^_length(marginals(r)))
    _is_coordinatewise(f) || _throw_no_volume(f, r)
    return productmeasure(map(_image_root, _coordinate_maps(f, marginals(r)), marginals(r)))
end
_image_root(f::AffineTransform, r::MeasureBase.OpaqueRoot) =
    MeasureBase.OpaqueRoot((:AffinePushfwd, f, r.space), something(_affine_outsize(f), r.size), r.dof)
_image_root(f::AffineTransform, d::Dirac) = Dirac(f(d.x))
_image_root(f::AffineTransform, r) = AffinePushfwd(f, r)

# An affine measure that is a root measure has nothing but atoms, like `affine((σ = 0.1,), CountingBase())`
MeasureBase._root_kind(d::AffinePushfwd) = MeasureBase._root_kind(parent(d))
MeasureBase._atom_free(d::AffinePushfwd) = MeasureBase._atom_free(parent(d))

# The reference measure of a chain can be different at each point
@inline _root_at(r, m, z) = r
@inline _root_at(::MeasureBase.OpaqueRoot, m, z) = _root(MeasureBase.localmeasure(m, z))
function MeasureBase.localmeasure(d::AffinePushfwd, x)
    _root(parent(d)) isa MeasureBase.OpaqueRoot || return d
    return affine(d.f, MeasureBase.localmeasure(parent(d), _affine_preimage(d, x)))
end

###############################################################################
# Volumes

const _ScalarLinear = Union{
    AffineTransform{(:σ,),<:Tuple{Number}},
    AffineTransform{(:λ,),<:Tuple{Number}},
    _ScalarScale{(:μ, :σ)},
    _ScalarScale{(:μ, :λ)},
}

# The log of the factor by which `f` stretches the volume `r`
@inline _log_stretch(f::AffineTransform, ::LebesgueBase) = _log_stretch(f, 1)
@inline function _log_stretch(f::AffineTransform, r::MeasureBase.PowerMeasure{LebesgueBase})
    _check_parent_size(f, size(r))
    return _log_stretch(f, length(r))
end
@inline _check_parent_size(f, sz) = nothing
@inline _check_parent_size(f, sz::Dims) =
    size(f) === () || sz == supportdim(paramsof(f)) || _throw_parent_size(f, sz)
@noinline _throw_parent_size(f, sz) =
    throw(DimensionMismatch("an affine transform of input size $(supportdim(paramsof(f))) doesn't match a parent of size $sz"))
@inline _log_stretch(f::_ScalarLinear, r::SubspaceLebesgue) = _log_stretch(f, only(supportdim(paramsof(r))))
_log_stretch(::AffineTransform{(:μ,)}, ::SubspaceLebesgue) = static(0.0)
function _log_stretch(f::AffineTransform, r::SubspaceLebesgue)
    g = AffineTransform(paramsof(r))
    _needs_subspace_check(g) || return _log_stretch(f, size(g, 1))
    σ = _columns(g)
    return _finite_logjac(_scale(f, σ)) - logjac(σ)
end

@inline _log_stretch(::AffineTransform{(:μ,)}, dims::Integer) = static(0.0)
# A number as the scale can underflow while a model is fitted. Then there should be no density, but also no error.
@inline function _log_stretch(f::_ScalarLinear, dims::Integer)
    lj = dims * logjac(f)
    return ifelse(isfinite(lj), lj, oftype(lj, Inf))
end
@inline function _log_stretch(f::AffineTransform, dims::Integer)
    _needs_subspace_check(f) && _check_injective(f)
    return _finite_logjac(f)
end

# The same around `z`, for any root measure `r`
@inline _log_stretch(::AffineTransform{(:μ,)}, r, z) = static(0.0)
@inline function _log_stretch(f::AffineTransform, r, z)
    r isa _VolumeRoot && return _log_stretch(f, r)
    k = _dims(r, z)
    # Zero times a logarithm that isn't finite is `NaN`
    k == 0 && return f isa _ScalarLinear ? float(_log_stretch(f, 0)) : 0.0
    f isa _ScalarLinear || k == _length(z) || return _log_stretch_partly(f, r, z)
    return float(_log_stretch(f, k))
end
_log_stretch_partly(f, r, z) = _is_coordinatewise(f) && r isa MeasureBase.AbstractProductMeasure ?
    sum(map(_log_stretch, _coordinate_maps(f, z), marginals(r), z)) : _throw_no_volume(f, r)
@noinline _throw_no_volume(f, r) = throw(
    ArgumentError(
        "There's no density for `affine($f, m)`, because `m` has the root measure `$r`, and it isn't known how that changes",
    ),
)

# The number of dimensions that a root measure has around `z`. Atoms have none.
@inline function _dims(r, z)
    kind = MeasureBase._root_kind(r)
    kind isa MeasureBase._AtomicRoot && return 0
    kind isa MeasureBase._ContinuousRoot && !(r isa MeasureBase.AbstractPushforward) && return _length(z)
    return _count_dims(r, z)
end
_count_dims(r::SubspaceLebesgue, z) = only(supportdim(paramsof(r)))
_count_dims(r::MeasureBase.AbstractProductMeasure, z) =
    _length(marginals(r)) == _length(z) ? sum(map(_dims, marginals(r), z)) : _throw_no_dims(r)
# The parts with the fewest dimensions are the ones that have a density there
_count_dims(J::MeasureBase.MeasureJoin, z) = mapreduce(r -> insupportof(r, z) ? _dims(r, z) : typemax(Int), min, J.roots)
_count_dims(r, z) = _throw_no_dims(r)
@noinline _throw_no_dims(r) =
    throw(ArgumentError("There's no density for an affine transform of a measure with the root measure `$r`"))

@inline _length(z) = 1
@inline _length(z::AbstractArray) = length(z)
@inline _length(z::Tuple) = sum(map(_length, z))

function _finite_logjac(f)
    lj = logjac(f)
    isfinite(lj) || throw(ArgumentError("There's no density for an affine transform without an inverse (got the log-Jacobian $lj)"))
    return lj
end

@noinline function _check_injective(f::AffineTransform)
    (m, n) = size(f)
    m < n && throw(ArgumentError("There's no density for an affine transform from $n to $m dimensions"))
    _is_ad_dual_type(_affine_par_eltype(f)) && return nothing
    r = rank(f)
    r == n || throw(ArgumentError("There's no density for an affine transform of rank $r from $n to $m dimensions"))
    return nothing
end

# The matrix of a linear map
_columns(f::AffineTransform) = _scale(f, Matrix{_affine_par_eltype(f)}(I, supportdim(paramsof(f))..., supportdim(paramsof(f))...))

# Maps that act on each coordinate of an array or a tuple
_is_coordinatewise(::AffineTransform) = false
_is_coordinatewise(::Union{AffineTransform{(:μ,)},_ScalarLinear}) = true
_is_coordinatewise(::AffineTransform{N,<:Union{Tuple{Diagonal},Tuple{Any,Diagonal}}}) where {N} = true

_coordinate_maps(f::AffineTransform, z) = map((_, par...) -> AffineTransform(NamedTuple{keys(paramsof(f))}(par)), z, map(p -> _coordinates(p, z), values(paramsof(f)))...)
_coordinates(a::Number, z) = map(Returns(a), z)
_coordinates(a::AbstractArray, z) = a
_coordinates(a::Diagonal, z) = diag(a)

###############################################################################
# Atoms

# `f \ x`, or the atom that `f` maps to `x`. `f` rounds, so `f \ f(c)` can miss `c`. `r` is the root measure of the parent.
@inline function _affine_preimage(d::AffinePushfwd, x, r = _root(parent(d)))
    z = _affine_pullback(d.f, x)
    return _root_has_atoms(r) ? _snap(d.f, _root_at(r, parent(d), z), z, x) : z
end

# `r` is a root measure, so there's nothing to look through except for joins, products, and affine transforms
@inline _snap(f, r, z, x) = z
@inline _snap(f, r, z::Real, x) = _snap_to_atom(r, c -> _maps_to(f, c, x), z)
_snap(f, r::Dirac, z::AbstractArray, x) = _in_affine_image(f, r.x, x) ? r.x : z
_snap(f, J::MeasureBase.MeasureJoin, z::AbstractArray, x) = foldl((z, r) -> _snap(f, r, z, x), J.roots; init = z)
function _snap(f, r::MeasureBase.AbstractProductMeasure, z::Union{Tuple,AbstractArray}, x)
    _length(marginals(r)) == _length(z) || return z
    _is_coordinatewise(f) && return map(_snap, _coordinate_maps(f, z), marginals(r), z, x)
    c = map((r, z) -> _snap_to_atom(r, c -> abs(c - z) < 1e-6 * (1 + abs(z)), z), marginals(r), z)
    return _in_affine_image(f, c, x) ? c : z
end

# The atom of `r` for which `hits` is true, or `z` if there's none
@inline _snap_to_atom(r, hits::F, z) where {F} = z
@inline _snap_to_atom(r::Dirac{<:Real}, hits::F, z) where {F} = _snap_to(r.x, hits, z)
@inline _snap_to_atom(r::Union{Counting,CountingBase}, hits::F, z) where {F} = _snap_to(_nearest_count(r, _primal_val(z)), hits, z)
@inline _snap_to_atom(J::MeasureBase.MeasureJoin, hits::F, z) where {F} = _snap_to_atoms(J.roots, hits, z)
@inline _snap_to_atoms(rs, hits::F, z) where {F} = foldl((z, r) -> _snap_to_atom(r, hits, z), rs; init = z)
@inline _snap_to_atoms((r, rs...)::Tuple{Any,Vararg}, hits::F, z) where {F} = _snap_to_atoms(rs, hits, _snap_to_atom(r, hits, z))
@inline _snap_to_atoms(::Tuple{}, hits::F, z) where {F} = z
@inline function _snap_to_atom(r::AffinePushfwd, hits::F, z) where {F}
    f = r.f
    return _snap_to(f(_snap_to_atom(parent(r), hits ∘ f, _affine_pullback(f, z))), hits, z)
end
@inline _snap_to(c, hits::F, z) where {F} = hits(c) ? first(promote(c, z)) : last(promote(c, z))
@inline _nearest_count(::CountingBase, z) = round(z)
@inline _nearest_count(r, z) = MeasureBase._nearest_atom(r, z)

# Whether `f(c)` is `x`, up to rounding. Both can be rounded, and `0.1 * 3` isn't the same number as `0.3`.
@inline function _maps_to(f::AffineTransform, c, x)
    y, v = _primal_val(f(c)), _primal_val(x)
    y == v && return true
    ε = max(_eps(typeof(x)), maximum(p -> _eps(typeof(p)), values(paramsof(f))))
    return abs(y - v) ≤ 4ε * (abs(_primal_val(_scale(f, c))) + _primal_val(_affine_shift_norm(f)))
end
@inline _eps(::Type{T}) where {T} = eps(float(MeasureBase._logd_realtype(T)))

# Whether the atoms are the integers, or numbers that an affine transform maps to integers without rounding
@inline _is_counting_int_root(::Union{CountingBase,Counting}) = true
@inline _is_counting_int_root(d::Union{
    AffinePushfwd{(:μ,),<:Any,<:Tuple{Integer}},
    AffinePushfwd{(:σ,),<:Any,<:Tuple{Integer}},
    AffinePushfwd{(:μ, :σ),<:Any,<:Tuple{Integer,Integer}},
}) = _is_counting_int_root(parent(d))
@inline _is_counting_int_root(::Any) = false
@inline _is_counting_int_1d(m) = _is_counting_int_root(_root(m))
