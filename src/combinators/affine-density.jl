# The density, base measure and support of an affine measure

@inline MeasureBase.logdensity_def(d::AffinePushfwd, x::AbstractArray) =
    MeasureBase.logdensity_def(d.parent, _affine_pullback(d.f, x))

@inline function MeasureBase.logdensity_def(d::AffinePushfwd, x)
    size(d.f) === () || MeasureBase._throw_size_mismatch()
    if x isa Real && isfinite(x) && _is_counting_int_1d(d.parent)
        z = _affine_pullback(d.f, x)
        v = _primal_val(z)
        if isfinite(v) && abs(v) < Float64(typemax(Int) ÷ 2)
            k = round(Int, v)
            _primal_val(d.f(k)) == _primal_val(x) &&
                return logdensity_def(d.parent, _is_ad_dual(z) ? oftype(z, k) : k)
        end
    end
    z = x isa Real ? _affine_1d_preimage(d, x) : _affine_pullback(d.f, x)
    logdensity_def(d.parent, z)
end

const _LebesgueRoot = Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}

@inline MeasureBase.logdensityof_impl(d::AffinePushfwd, x) = _checked_logdensityof(d, x)
@inline is_variate(d::AffinePushfwd, x) = _fits_space(d, x)
describe_variate(d::AffinePushfwd) = _describe_space(d)

@inline _logdensityof_variate(d::_ScalarAffine, x::Real) = _scalar_affine_logd(d, x, _root(d.parent))
@inline _scalar_affine_logd(d, x, root) = invoke(_logdensityof_variate, Tuple{Any,Any}, d, x)
@inline _scalar_affine_logd(d, x, ::_LebesgueRoot) = logdensityof(d.parent, _affine_1d_preimage(d, x)) - logjac(d)

# The image of a Lebesgue measure on ℝⁿ
function _affine_power_lebesgue_base(f::AffineTransform, parent::MeasureBase.PowerMeasure{<:_LebesgueRoot})
    size(f) === () || size(parent) == supportdim(paramsof(f)) ||
        throw(DimensionMismatch("an affine transform of input size $(supportdim(paramsof(f))) doesn't match a parent of size $(size(parent))"))
    return _affine_lebesgue_image(f, parent)
end

_affine_lebesgue_image(f::AffineTransform{(:μ,)}, parent) = weightedmeasure(-logjac(f), parent)
_affine_lebesgue_image(f::AffineTransform{N,<:Union{_ScalarPars,Tuple{AbstractArray,Number}}}, parent) where {N} =
    weightedmeasure(-length(parent) * logjac(f), parent)
_affine_lebesgue_image(f::AffineTransform{N,<:Union{Tuple{S},Tuple{Any,S}}}, parent) where {N,S<:_StaticallySquareMat} =
    weightedmeasure(-_finite_logjac(f), parent)
function _affine_lebesgue_image(f::AffineTransform, parent)
    (m, n) = size(f)
    m < n &&
        throw(ArgumentError("AffinePushfwd basemeasure requires an injective transform (got input dimension $n > output dimension $m)"))
    lj = _finite_logjac(f)
    if m > n && !_is_ad_dual_type(_affine_par_eltype(f))
        r = rank(f)
        r == n || throw(ArgumentError("AffinePushfwd basemeasure requires full rank $n (got rank $r)"))
    end
    return weightedmeasure(-lj, SubspaceLebesgue(paramsof(f)))
end

function _finite_logjac(f::AffineTransform)
    lj = logjac(f)
    isfinite(lj) || throw(ArgumentError("AffinePushfwd basemeasure requires full rank (got logjac = $lj)"))
    return lj
end

@inline _affine_root_logweight(
    f::AffineTransform{N,<:_ScalarPars},
    ::_LebesgueRoot,
) where {N} = -Static.dynamic(logjac(f))

@inline function _affine_root_logweight(
    f::AffineTransform,
    r::MeasureBase.PowerMeasure{L},
) where {L<:Union{LebesgueBase,Lebesgue{MeasureBase.RealValues}}}
    w = _affine_power_lebesgue_base(f, r)
    return Static.dynamic(w.logweight)
end

@inline _affine_root_logweight(::AffineTransform, ::Any) = 0

function _affine_batched_lattice_preimage(f::AffineTransform, parent, Y::AbstractArray, Z::AbstractArray)
    if MeasureBase._integer_lattice(parent) && eltype(Z) <: AbstractFloat
        K = round.(Z)
        Y_img = f(K)
        if Y isa AbstractVector
            return all(Y_img .== Y) ? K : oftype.(Z, NaN)
        else
            k_nd = MeasureBase._stream_ndims(parent)
            if k_nd isa Static.StaticInteger{1}
                valid = all(Y_img .== Y; dims = 1)
                return ifelse.(valid, K, oftype.(Z, NaN))
            end
        end
    end
    return Z
end

function MeasureBase.batched_logdensity_def(d::AffinePushfwd, Y::AbstractArray)
    k = MeasureBase._stream_ndims(d)
    if k isa Static.StaticInteger{0} && _has_atoms(d.parent)
        return MeasureBase._default_batched_kernel(logdensity_def, d, Y, k)
    end
    if k isa Static.StaticInteger
        f = getfield(d, :f)
        Z = _affine_pullback(f, Y)
        return MeasureBase._batched_logdensity_def(d.parent, Z)
    end
    return MeasureBase._default_batched_kernel(logdensity_def, d, Y, k)
end

function MeasureBase.batched_logdensityof_impl(d::AffinePushfwd, Y::AbstractArray)
    k = MeasureBase._stream_ndims(d)
    if !(k isa Static.StaticInteger) ||
       !MeasureBase._has_basemeasure(typeof(d.parent)) ||
       (k isa Static.StaticInteger{0} && _has_atoms(d.parent))
        return MeasureBase._default_batched_kernel(MeasureBase.logdensityof_impl, d, Y, k)
    end
    f = getfield(d, :f)
    r = _root(d.parent)
    ladj = _affine_root_logweight(f, r)
    Z_raw = _affine_pullback(f, Y)
    Z = _affine_batched_lattice_preimage(f, d.parent, Y, Z_raw)
    ℓ_parent = MeasureBase.batched_logdensityof_impl(d.parent, Z)
    ℓ = iszero(ladj) && ladj isa Integer ? ℓ_parent : MeasureBase._lazy_combine_ladj(ℓ_parent, ladj)
    if _needs_subspace_check(f)
        ins = _batched_in_affine_image(f, Z_raw, Y)
        return ifelse.(ins, ℓ, oftype.(ℓ, -Inf))
    end
    return ℓ
end

@inline MeasureBase.basemeasure(d::AffinePushfwd) = affine(getfield(d, :f), basemeasure(d.parent))

# We can't do this until we know we're working with Lebesgue measure, since for
# example it wouldn't make sense to apply a log-Jacobian to a point measure
@inline MeasureBase.basemeasure(d::_ScalarAffine{N,<:_LebesgueRoot}) where {N} = weightedmeasure(-logjac(d), d.parent)
@inline MeasureBase.basemeasure(d::AffinePushfwd{N,<:MeasureBase.PowerMeasure{<:_LebesgueRoot}}) where {N} =
    _affine_power_lebesgue_base(getfield(d, :f), d.parent)

logjac(d::AffinePushfwd) = logjac(getfield(d, :f))

@inline function MeasureBase.insupportof(d::AffinePushfwd, x)
    _has_size(x, MeasureBase.mspace_elsize(d)) || return false
    if x isa Real && isfinite(x) && _is_counting_int_1d(d.parent)
        z1 = _primal_val(_affine_pullback(d.f, x))
        isfinite(z1) && abs(z1) < Float64(typemax(Int) ÷ 2) || return false
        k = round(Int, z1)
        return _primal_val(d.f(k)) == _primal_val(x) && insupportof(d.parent, k)
    end
    x isa Real && return insupportof(d.parent, _affine_1d_preimage(d, x))
    z = _affine_pullback(d.f, x)
    insupportof(d.parent, z) || return false
    _needs_subspace_check(d.f) && return _in_affine_image(d.f, z, x)
    return true
end

@inline _is_counting_int_root(::Union{CountingBase,Counting}) = true
@inline _is_counting_int_root(d::Union{
    AffinePushfwd{(:μ,),<:Any,<:Tuple{Integer}},
    AffinePushfwd{(:σ,),<:Any,<:Tuple{Integer}},
    AffinePushfwd{(:μ, :σ),<:Any,<:Tuple{Integer,Integer}},
}) = _is_counting_int_root(parent(d))
@inline _is_counting_int_root(::Any) = false
@inline _is_counting_int_1d(m) = _is_counting_int_root(_root(m))

###############################################################################
# Atoms
#
# `f` rounds, so `f \ f(c)` can miss `c`. That matters if `c` is an atom.

# An affine map moves atoms, but doesn't remove them
MeasureBase._atom_free(d::AffinePushfwd) = MeasureBase._atom_free(parent(d))

# The atom of `m` for which `hits` is true, or `z` if there's none
@inline _snap_to_atom(m, hits::F, z) where {F} = z
@inline _snap_to(c, hits::F, z) where {F} = c isa Real && hits(c) ? first(promote(c, z)) : last(promote(c, z))
@inline _snap_to_atom(m::Dirac{<:Real}, hits::F, z) where {F} = _snap_to(m.x, hits, z)
@inline _snap_to_atom(m::MeasureBase.AbstractWeightedMeasure, hits::F, z) where {F} =
    _snap_to_atom(MeasureBase.basemeasure(m), hits, z)
@inline _snap_to_atom(m::MeasureBase.RestrictedMeasure, hits::F, z) where {F} = _snap_to_atom(m.base, hits, z)
@inline _snap_to_atom(m::MeasureBase.SuperpositionMeasure, hits::F, z) where {F} =
    foldl((z, c) -> _snap_to_atom(c, hits, z), m.components; init = z)
@inline function _snap_to_atom(m::AffinePushfwd, hits::F, z) where {F}
    f = getfield(m, :f)
    c = _snap_to_atom(parent(m), hits ∘ f, _affine_pullback(f, z))
    return _snap_to(f(c), hits, z)
end

# Whether `f` maps `c` to `x`, in the precision of `x`
@inline function _maps_to(f::F, c, x::T) where {F,T}
    fc, v = _primal_val(f(c)), _primal_val(x)
    fc == v && return true
    T <: AbstractFloat && !_is_ad_dual(c) || return false
    return convert(T, fc) == v || convert(T, _primal_val(f(convert(T, c)))) == v
end

# `f \ x`, or the atom that `f` maps to `x`
@inline function _affine_1d_preimage(d::AffinePushfwd, x)
    f = getfield(d, :f)
    z = _affine_pullback(f, x)
    return _has_atoms(parent(d)) ? _snap_to_atom(parent(d), c -> _maps_to(f, c, x), z) : z
end
