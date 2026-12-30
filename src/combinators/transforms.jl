using TransformVariables: AbstractTransform, CallableTransform, CallableInverse

export tvtransform

"""
    tvtransform(t)

Wrap a `TransformVariables.AbstractTransform` (or `CallableTransform` /
`CallableInverse`) into a domain-safe callable compatible with
`MeasureBase.pushfwd` (`⋄`), `MeasureBase.pullbck` (`⊙`),
`InverseFunctions.inverse`, and `ChangesOfVariables.with_logabsdet_jacobian`.
"""
struct TVTransform{T<:TV.AbstractTransform} <: Function
    t::T
end

struct TVInverse{T<:TV.AbstractTransform} <: Function
    t::T
end

tvtransform(t::TV.AbstractTransform) = TVTransform(t)
tvtransform(f::TV.CallableTransform) = TVTransform(f.x)
tvtransform(f::TV.CallableInverse) = TVInverse(f.x)
tvtransform(f::Union{TVTransform,TVInverse}) = f

Base.:(==)(a::TVTransform, b::TVTransform) = a.t == b.t
Base.isequal(a::TVTransform, b::TVTransform) = isequal(a.t, b.t)
Base.hash(a::TVTransform, h::UInt) = hash(a.t, hash(:TVTransform, h))

Base.:(==)(a::TVInverse, b::TVInverse) = a.t == b.t
Base.isequal(a::TVInverse, b::TVInverse) = isequal(a.t, b.t)
Base.hash(a::TVInverse, h::UInt) = hash(a.t, hash(:TVInverse, h))

Pretty.tile(f::TVTransform) = Pretty.list_layout([Pretty.tile(f.t)]; prefix = :tvtransform)
Pretty.tile(f::TVInverse) = Pretty.list_layout([Pretty.tile(TVTransform(f.t))]; prefix = :inverse)

(f::TVTransform)(x) = TV.transform(f.t, x)
(finv::TVInverse)(y) = TV.inverse(finv.t, y)

InverseFunctions.inverse(f::TVTransform) = TVInverse(f.t)
InverseFunctions.inverse(finv::TVInverse) = TVTransform(finv.t)

function ChangesOfVariables.with_logabsdet_jacobian(f::TVTransform, x)
    return TV.transform_and_logjac(f.t, x)
end

function ChangesOfVariables.with_logabsdet_jacobian(finv::TVInverse, y)
    x = TV.inverse(finv.t, y)
    _, logJ = TV.transform_and_logjac(finv.t, x)
    return (x, -logJ)
end

bounds(::TV.Identity) = (-TV.∞, TV.∞)
bounds(::TV.TVExp) = (0.0, TV.∞)
bounds(::TV.TVLogistic) = (0.0, 1.0)
bounds(::Union{TV.TVShift,TV.TVScale,TV.TVNeg}) = (-TV.∞, TV.∞)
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

_eval_scalar_bound(::TV.Identity, x) = x
_eval_scalar_bound(::TV.TVExp, ::TV.Infinity{false}) = 0.0
_eval_scalar_bound(::TV.TVExp, ::TV.Infinity{true}) = TV.∞
_eval_scalar_bound(::TV.TVExp, x::Real) = exp(x)
_eval_scalar_bound(::TV.TVLogistic, ::TV.Infinity{false}) = 0.0
_eval_scalar_bound(::TV.TVLogistic, ::TV.Infinity{true}) = 1.0
_eval_scalar_bound(::TV.TVLogistic, x::Real) = logistic(x)
@static if isdefined(TV, :TVSoftPlus)
    _eval_scalar_bound(::TV.TVSoftPlus, ::TV.Infinity{false}) = 0.0
    _eval_scalar_bound(::TV.TVSoftPlus, ::TV.Infinity{true}) = TV.∞
    _eval_scalar_bound(::TV.TVSoftPlus, x::Real) = LogExpFunctions.log1pexp(x)
end

_apply_bound(t::TV.TVShift, (lo, hi)) = (_shift_bound(t.shift, lo), _shift_bound(t.shift, hi))
function _apply_bound(t::TV.TVScale, (lo, hi))
    a, b = _scale_bound(t.scale, lo), _scale_bound(t.scale, hi)
    return t.scale ≥ 0 ? (a, b) : (b, a)
end
_apply_bound(::TV.TVNeg, (lo, hi)) = (_neg_bound(hi), _neg_bound(lo))
function _apply_bound(t::TV.ScalarTransform, (lo, hi))
    a, b = _eval_scalar_bound(t, lo), _eval_scalar_bound(t, hi)
    return (a, b)
end

function bounds(t::TV.CompositeScalarTransform)
    ts = t.transforms
    return foldr(_apply_bound, Base.front(ts); init = bounds(last(ts)))
end

function _max_tv_lo(p_lo, lo::Real)
    isnan(lo) && throw(ArgumentError("Truncation lower bound cannot be NaN"))
    lo == -Inf && return p_lo
    lo == Inf && return TV.∞
    p_lo isa TV.Infinity{false} && return lo
    p_lo isa TV.Infinity{true} && return TV.∞
    return max(p_lo, lo)
end

function _min_tv_hi(p_hi, hi::Real)
    isnan(hi) && throw(ArgumentError("Truncation upper bound cannot be NaN"))
    hi == Inf && return p_hi
    hi == -Inf && return -TV.∞
    p_hi isa TV.Infinity{true} && return hi
    p_hi isa TV.Infinity{false} && return -TV.∞
    return min(p_hi, hi)
end

function _intersect_scalar_bounds(t_parent::TV.ScalarTransform, lo::Real, hi::Real)
    lo_d, hi_d = Static.dynamic(lo), Static.dynamic(hi)
    p_lo, p_hi = bounds(t_parent)
    eff_lo = _max_tv_lo(p_lo, lo_d)
    eff_hi = _min_tv_hi(p_hi, hi_d)
    if eff_lo isa TV.Infinity{true} || eff_hi isa TV.Infinity{false} ||
       (eff_lo isa Real && eff_hi isa Real && !(eff_lo < eff_hi))
        throw(ArgumentError("Truncated interval [$lo, $hi] has empty interior in parent support"))
    end
    eff_lo isa TV.Infinity{false} && eff_hi isa TV.Infinity{true} && return asℝ
    eff_lo isa Real && iszero(eff_lo) && eff_hi isa TV.Infinity{true} && return asℝ₊
    eff_lo isa Real && iszero(eff_lo) && eff_hi isa Real && isone(eff_hi) && return as𝕀
    return as(Real, eff_lo, eff_hi)
end

function as(d::MeasureBase.TruncatedMeasure)
    return _intersect_scalar_bounds(as(d.parent), d.lo, d.hi)
end

function as(
    d::MeasureBase.RestrictedMeasure{
        <:Base.Fix2{typeof(in),<:MeasureBase.IntervalSets.AbstractInterval},
    },
)
    iv = d.predicate.x
    lo = MeasureBase.IntervalSets.leftendpoint(iv)
    hi = MeasureBase.IntervalSets.rightendpoint(iv)
    return _intersect_scalar_bounds(as(d.base), lo, hi)
end

_above_lo(y::Real, ::TV.Infinity{false}) = true
_above_lo(y::Real, ::TV.Infinity{true}) = false
_above_lo(y::Real, lo::Real) = y > lo

_below_hi(y::Real, ::TV.Infinity{true}) = true
_below_hi(y::Real, ::TV.Infinity{false}) = false
_below_hi(y::Real, hi::Real) = y < hi

function _in_tv_codomain(t::TV.ScalarTransform, y)
    y isa Real && isfinite(y) || return false
    lo, hi = bounds(t)
    return _above_lo(y, lo) && _below_hi(y, hi)
end

function _in_tv_codomain(t::TV.ArrayTransformation, y)
    y isa AbstractArray && size(y) == t.dims || return false
    return all(yi -> _in_tv_codomain(t.inner_transformation, yi), y)
end

function _in_tv_codomain(t::TV.UnitSimplex, y)
    y isa AbstractVector && length(y) == t.n || return false
    all(yi -> yi isa Real && isfinite(yi) && zero(yi) < yi < one(yi), y) || return false
    T = float(eltype(y))
    return isapprox(sum(y), one(T); atol = sqrt(eps(T)))
end

function _in_tv_codomain(t::TV.TransformTuple{<:Tuple}, y)
    y isa Tuple && length(y) == length(t.transformations) || return false
    return all(map(_in_tv_codomain, t.transformations, y))
end

function _in_tv_codomain(t::TV.TransformTuple{<:NamedTuple{N}}, y) where {N}
    y isa NamedTuple{N} || return false
    return all(map(_in_tv_codomain, values(t.transformations), values(y)))
end

_in_tv_codomain(t::AsConst, y) = y == t.value
_in_tv_codomain(::TV.AbstractTransform, y) = true

_in_tv_domain(::TV.ScalarTransform, x) = _isfinite_real(x)
function _in_tv_domain(t::TV.VectorTransform, x)
    x isa AbstractVector && length(x) == TV.dimension(t) && all(_isfinite_real, x)
end
_in_tv_domain(::TV.AbstractTransform, x) = true

@inline _in_tv_image(f::TVTransform, y) = _in_tv_codomain(f.t, y)
@inline _in_tv_image(f::TVInverse, x) = _in_tv_domain(f.t, x)

_tv_default_varsize(::TVTransform{<:TV.ScalarTransform}) = ()
_tv_default_varsize(f::TVTransform{<:TV.ArrayTransformation{<:TV.ScalarTransform}}) = f.t.dims
_tv_default_varsize(f::TVTransform{<:TV.UnitSimplex}) = (f.t.n,)
_tv_default_varsize(::TVTransform) = nothing

_tv_default_varsize(::TVInverse{<:TV.ScalarTransform}) = ()
_tv_default_varsize(f::TVInverse{<:TV.VectorTransform}) = (TV.dimension(f.t),)
_tv_default_varsize(::TVInverse) = nothing

@inline function MeasureBase.pushfwd(
    f::Union{TVTransform,TVInverse},
    μ;
    varsize = _tv_default_varsize(f),
)
    MeasureBase._pushfwd_impl(
        f,
        asmeasure(μ),
        MeasureBase.AdaptRootMeasure(),
        MeasureBase._declared_varsize(varsize),
    )
end

@inline function MeasureBase.pushfwd(
    f::Union{TVTransform,TVInverse},
    μ,
    style::MeasureBase.PushFwdStyle;
    varsize = _tv_default_varsize(f),
)
    MeasureBase._pushfwd_impl(
        f,
        asmeasure(μ),
        style,
        MeasureBase._declared_varsize(varsize),
    )
end

# UnitSimplex maps ℝ^(n-1) onto StdSimplex(n) with Jacobian relative to coordinate Lebesgue measure on the simplex.
@inline function MeasureBase.basemeasure(
    ν::MeasureBase.PushforwardMeasure{
        <:TVTransform{<:TV.UnitSimplex},
        <:TVInverse{<:TV.UnitSimplex},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    Lebesgue(MeasureBase.StdSimplex(ν.f.t.n))
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVTransform{<:TV.UnitSimplex},
        <:TVInverse{<:TV.UnitSimplex},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(true)

@inline function MeasureBase._pushfwd_style(
    style::MeasureBase.AdaptRootMeasure,
    f::TVInverse{<:TV.UnitSimplex},
    μ,
)
    r = MeasureBase._pushfwd_root(μ)
    r isa MeasureBase._NoAmbientVolume && return MeasureBase._style_for_root(style, r)
    r isa MeasureBase._LocalRootMeasure && return MeasureBase._LocalRootMeasure()
    expected = Lebesgue(MeasureBase.StdSimplex(f.t.n))
    return MeasureBase._equal_roots(rootmeasure(μ), expected) ?
           style :
           MeasureBase.PushfwdRootMeasure()
end

@inline function MeasureBase.basemeasure(
    μ::MeasureBase.PushforwardMeasure{
        <:TVInverse{<:TV.UnitSimplex},
        <:TVTransform{<:TV.UnitSimplex},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M}
    LebesgueBase()^TV.dimension(μ.f.t)
end

@inline MeasureBase._pushfwd_root(
    ::MeasureBase.PushforwardMeasure{
        <:TVInverse{<:TV.UnitSimplex},
        <:TVTransform{<:TV.UnitSimplex},
        M,
        MeasureBase.AdaptRootMeasure,
    },
) where {M} = static(false)

const _TVPushfwdPair{M,S} = Union{
    MeasureBase.PushforwardMeasure{<:TVTransform,<:TVInverse,M,S},
    MeasureBase.PushforwardMeasure{<:TVInverse,<:TVTransform,M,S},
}

for S in (
    MeasureBase.AdaptRootMeasure,
    MeasureBase.PushfwdRootMeasure,
    MeasureBase._LocalRootMeasure,
)
    @eval @inline function MeasureBase.insupportof(ν::_TVPushfwdPair{M,$S}, y) where {M}
        _in_tv_image(ν.f, y) || return false
        return insupportof(ν.origin, ν.finv(y))
    end
end

@inline function MeasureBase._relative_support(
    ν::_TVPushfwdPair{M,S},
    y,
) where {M,S<:MeasureBase.PushFwdStyle}
    _in_tv_image(ν.f, y) || return false
    return MeasureBase._relative_support(ν.origin, ν.finv(y))
end

@inline function MeasureBase.localmeasure(
    ν::_TVPushfwdPair{M,S},
    y,
) where {M,S<:Union{MeasureBase.AdaptRootMeasure,MeasureBase.PushfwdRootMeasure}}
    _in_tv_image(ν.f, y) || return ν
    return MeasureBase._local_pushfwd(
        ν,
        MeasureBase.localmeasure(ν.origin, MeasureBase._pushfwd_preimage(ν, y)),
        ν.style,
    )
end

@inline function MeasureBase.localmeasure(
    ν::_TVPushfwdPair{M,MeasureBase._LocalRootMeasure},
    y,
) where {M}
    x = _in_tv_image(ν.f, y) ? MeasureBase._pushfwd_preimage(ν, y) : testvalue(ν.origin)
    return MeasureBase._local_pushfwd(ν, MeasureBase.localmeasure(ν.origin, x), ν.style)
end

@inline function MeasureBase.logdensityof_impl(
    ν::_TVPushfwdPair{M,MeasureBase._LocalRootMeasure},
    y,
) where {M}
    _in_tv_image(ν.f, y) || return _neg_inf(y)
    return logdensityof(MeasureBase.localmeasure(ν, y), y)
end

@inline function MeasureBase.logdensityof_impl(
    ν::_TVPushfwdPair{M,MeasureBase.AdaptRootMeasure},
    y,
) where {M}
    _in_tv_image(ν.f, y) || return _neg_inf(y)
    x, inv_ladj = ChangesOfVariables.with_logabsdet_jacobian(ν.finv, y)
    return MeasureBase._combine_logd_with_ladj(logdensityof(ν.origin, x), inv_ladj)
end

@inline function MeasureBase.logdensity_def(
    ν::_TVPushfwdPair{M,MeasureBase.AdaptRootMeasure},
    y,
) where {M}
    return MeasureBase.logdensityof_impl(ν, y)
end

@inline function MeasureBase.logdensityof_impl(
    ν::_TVPushfwdPair{M,MeasureBase.PushfwdRootMeasure},
    y,
) where {M}
    _in_tv_image(ν.f, y) || return _neg_inf(y)
    return logdensityof(ν.origin, ν.finv(y))
end

@inline function MeasureBase.logdensity_def(
    ν::_TVPushfwdPair{LebesgueBase,MeasureBase.PushfwdRootMeasure},
    y,
)
    return zero(MeasureBase._logd_numtype(y))
end

@inline function MeasureBase.logdensity_def(
    ν::_TVPushfwdPair{<:MeasureBase.PowerMeasure{LebesgueBase},MeasureBase.PushfwdRootMeasure},
    y,
)
    return zero(MeasureBase._logd_numtype(y))
end

@inline function MeasureBase.logdensity_def(
    ν::_TVPushfwdPair{M,MeasureBase.PushfwdRootMeasure},
    y,
) where {M}
    _in_tv_image(ν.f, y) || return _neg_inf(y)
    return logdensity_def(ν.origin, ν.finv(y))
end

@inline function _tv_nan_std(ν, y)
    T = float(MeasureBase._logd_numtype(y))
    MeasureBase.mspace_ndims(typeof(ν)) === 0 && return T(NaN)
    return fill(T(NaN), MeasureBase.getdof(ν))
end

@inline function MeasureBase.transport_to_std(
    ::Type{S},
    ν::_TVPushfwdPair{M,Style},
    y,
) where {S<:MeasureBase.StdMeasure,M,Style<:MeasureBase.PushFwdStyle}
    _in_tv_image(ν.f, y) || return _tv_nan_std(ν, y)
    return MeasureBase.transport_to_std(S, ν.origin, ν.finv(y))
end

function as(ν::MeasureBase.PushforwardMeasure{<:TVTransform,<:TVInverse})
    t_inner = as(ν.origin)
    if t_inner isa TV.Identity ||
       (t_inner isa TV.ArrayTransformation && t_inner.inner_transformation isa TV.Identity)
        return ν.f.t
    elseif ν.f.t isa TV.ScalarTransform && t_inner isa TV.ScalarTransform
        return ν.f.t ∘ t_inner
    end
    error("as not implemented for PushforwardMeasure with inner transform $(typeof(t_inner))")
end

function as(μ::MeasureBase.PushforwardMeasure{<:TVInverse,<:TVTransform})
    as(μ.origin) == μ.f.t &&
        return TV.dimension(μ.f.t) == 1 ? asℝ : as(Array, TV.dimension(μ.f.t))
    error("as not implemented for Pullback with target transform $(typeof(as(μ.origin)))")
end

function as(ν::MeasureBase.PushforwardMeasure{<:TV.CallableTransform})
    t_inner = as(ν.origin)
    if t_inner isa TV.Identity ||
       (t_inner isa TV.ArrayTransformation && t_inner.inner_transformation isa TV.Identity)
        return ν.f.x
    elseif ν.f.x isa TV.ScalarTransform && t_inner isa TV.ScalarTransform
        return ν.f.x ∘ t_inner
    end
    error("as not implemented for PushforwardMeasure with inner transform $(typeof(t_inner))")
end

as(ν::MeasureBase.PushforwardMeasure) = ν.f ∘ as(ν.origin)

as(::Lebesgue) = asℝ

# TODO: Make this work for affine embeddings
as(d::AffinePushfwd) = _as_affine(_firstval(d))

_firstval(d::AffinePushfwd) = first(values(getfield(getfield(d, :f), :par)))
_as_affine(x::Real) = asℝ
_as_affine(x::Union{AbstractArray,Factorization}) = as(Vector, size(x, 1))

_to_pushfwd_style(::True) = MeasureBase.AdaptRootMeasure()
_to_pushfwd_style(::False) = MeasureBase.PushfwdRootMeasure()
_to_pushfwd_style(b::Bool) = b ? MeasureBase.AdaptRootMeasure() : MeasureBase.PushfwdRootMeasure()
_to_pushfwd_style(s::MeasureBase.PushFwdStyle) = s

_as_pushfwd_map(t::TV.AbstractTransform) = tvtransform(t)
_as_pushfwd_map(f::TV.CallableTransform) = tvtransform(f.x)
_as_pushfwd_map(f::TV.CallableInverse) = TVInverse(f.x)
_as_pushfwd_map(f) = f

@deprecate Pushforward(f, μ) pushfwd(_as_pushfwd_map(f), μ)
@deprecate Pushforward(f, μ, logjac) pushfwd(_as_pushfwd_map(f), μ, _to_pushfwd_style(logjac))

@deprecate Pullback(f, ν) pullbck(_as_pushfwd_map(f), ν)
@deprecate Pullback(f, ν, logjac) pullbck(_as_pushfwd_map(f), ν, _to_pushfwd_style(logjac))
