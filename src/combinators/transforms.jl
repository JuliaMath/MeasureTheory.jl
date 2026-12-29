using TransformVariables: AbstractTransform, CallableTransform, CallableInverse

export Pushforward
export Pullback

_inv(f::CallableTransform) = TV.inverse(f.x)
_inv(f) = inverse(f)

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

_in_tv_codomain(::TV.AbstractTransform, y) = true

_in_tv_domain(::TV.ScalarTransform, x) = _isfinite_real(x)
function _in_tv_domain(t::TV.VectorTransform, x)
    x isa AbstractVector && length(x) == TV.dimension(t) && all(_isfinite_real, x)
end
_in_tv_domain(::TV.AbstractTransform, x) = true

struct Pushforward{F,M,L} <: AbstractMeasure
    f::F
    μ::M
    logjac::L
end

Base.:(==)(a::Pushforward, b::Pushforward) = a.f == b.f && a.μ == b.μ && a.logjac == b.logjac
function Base.isequal(a::Pushforward, b::Pushforward)
    isequal(a.f, b.f) && isequal(a.μ, b.μ) && isequal(a.logjac, b.logjac)
end

function MeasureBase.insupportof(d::Pushforward{<:CallableTransform}, x)
    _in_tv_codomain(d.f.x, x) || return false
    return insupportof(d.μ, _inv(d.f)(x))
end
MeasureBase.insupportof(d::Pushforward, x) = insupportof(d.μ, _inv(d.f)(x))

MeasureBase.massof(d::Pushforward) = massof(d.μ)

MeasureBase.mspace_flatsize(::Type{<:Pushforward{<:CallableTransform{<:TV.ScalarTransform}}}) = ()
MeasureBase.mspace_elsize(::Pushforward{<:CallableTransform{<:TV.ScalarTransform}}) = ()
MeasureBase.mspace_ndims(::Type{<:Pushforward{<:CallableTransform{<:TV.ScalarTransform}}}) = 0

function MeasureBase.mspace_ndims(
    ::Type{<:Pushforward{<:CallableTransform{<:TV.ArrayTransformation{T,N}}}},
) where {T<:TV.ScalarTransform,N}
    N
end
function MeasureBase.mspace_flatsize(
    d::Pushforward{<:CallableTransform{<:TV.ArrayTransformation{<:TV.ScalarTransform}}},
)
    d.f.x.dims
end
function MeasureBase.mspace_elsize(
    d::Pushforward{<:CallableTransform{<:TV.ArrayTransformation{<:TV.ScalarTransform}}},
)
    d.f.x.dims
end

MeasureBase.mspace_ndims(::Type{<:Pushforward{<:CallableTransform{<:TV.UnitSimplex}}}) = 1
MeasureBase.mspace_flatsize(d::Pushforward{<:CallableTransform{<:TV.UnitSimplex}}) = (d.f.x.n,)
MeasureBase.mspace_elsize(d::Pushforward{<:CallableTransform{<:TV.UnitSimplex}}) = (d.f.x.n,)

Pushforward(f, μ) = Pushforward(f, μ, True())

function Pretty.tile(pf::Pushforward{<:TV.CallableTransform})
    Pretty.list_layout(Pretty.tile.([pf.f.x, pf.μ, pf.logjac]); prefix = :Pushforward)
end

function Pretty.tile(pf::Pushforward)
    Pretty.list_layout(Pretty.tile.([pf.f, pf.μ, pf.logjac]); prefix = :Pushforward)
end
struct Pullback{F,M,L} <: AbstractMeasure
    f::F
    ν::M
    logjac::L
end

Base.:(==)(a::Pullback, b::Pullback) = a.f == b.f && a.ν == b.ν && a.logjac == b.logjac
function Base.isequal(a::Pullback, b::Pullback)
    isequal(a.f, b.f) && isequal(a.ν, b.ν) && isequal(a.logjac, b.logjac)
end

Pullback(f, ν) = Pullback(f, ν, True())

function MeasureBase.insupportof(d::Pullback{<:CallableTransform}, x)
    _in_tv_domain(d.f.x, x) || return false
    return insupportof(d.ν, d.f(x))
end
MeasureBase.insupportof(d::Pullback, x) = insupportof(d.ν, d.f(x))

MeasureBase.massof(d::Pullback{<:CallableTransform,M,True}) where {M} = massof(d.ν)
MeasureBase.mspace_flatsize(::Type{<:Pullback{<:CallableTransform{<:TV.ScalarTransform}}}) = ()
MeasureBase.mspace_elsize(::Pullback{<:CallableTransform{<:TV.ScalarTransform}}) = ()
MeasureBase.mspace_ndims(::Type{<:Pullback{<:CallableTransform{<:TV.ScalarTransform}}}) = 0
MeasureBase.mspace_ndims(::Type{<:Pullback{<:CallableTransform{<:TV.VectorTransform}}}) = 1
function MeasureBase.mspace_flatsize(d::Pullback{<:CallableTransform{<:TV.VectorTransform}})
    (TV.dimension(d.f.x),)
end
function MeasureBase.mspace_elsize(d::Pullback{<:CallableTransform{<:TV.VectorTransform}})
    (TV.dimension(d.f.x),)
end

function Pretty.tile(pf::Pullback{<:TV.CallableTransform})
    Pretty.list_layout(Pretty.tile.([pf.f.x, pf.ν, pf.logjac]); prefix = :Pullback)
end

function Pretty.tile(pf::Pullback)
    Pretty.list_layout(Pretty.tile.([pf.f, pf.ν, pf.logjac]); prefix = :Pullback)
end

@inline function MeasureBase.logdensity_def(pb::Pullback{F,M,True}, x) where {F<:CallableTransform,M}
    f = pb.f
    _in_tv_domain(f.x, x) || return _neg_inf(x)
    ν = pb.ν
    y, logJ = TV.transform_and_logjac(f.x, x)
    return logdensity_def(ν, y) + logJ
end

@inline function MeasureBase.logdensity_def(pb::Pullback{F,M,False}, x) where {F<:CallableTransform,M}
    f = pb.f
    _in_tv_domain(f.x, x) || return _neg_inf(x)
    ν = pb.ν
    y = f(x)
    return logdensity_def(ν, y)
end

@inline function MeasureBase.logdensity_def(pf::Pushforward{F,M,True}, y) where {F<:CallableTransform,M}
    f = pf.f
    _in_tv_codomain(f.x, y) || return _neg_inf(y)
    μ = pf.μ
    x = TV.inverse(f.x)(y)
    _, logJ = TV.transform_and_logjac(f.x, x)
    return logdensity_def(μ, x) - logJ
end

@inline function MeasureBase.logdensity_def(
    pf::Pushforward{F,LebesgueBase,False},
    y,
) where {F<:CallableTransform}
    return 0.0
end

@inline function MeasureBase.logdensity_def(
    pf::Pushforward{F,<:MeasureBase.PowerMeasure{LebesgueBase},False},
    y,
) where {F<:CallableTransform}
    return 0.0
end

@inline function MeasureBase.logdensity_def(
    pf::Pushforward{F,M,False},
    y,
) where {F<:CallableTransform,M}
    f = pf.f
    _in_tv_codomain(f.x, y) || return _neg_inf(y)
    μ = pf.μ
    x = TV.inverse(f.x)(y)
    return logdensity_def(μ, x)
end

Pullback(f::AbstractTransform, ν, logjac = True()) = Pullback(TV.transform(f), ν, logjac)

function Pushforward(f::AbstractTransform, ν, logjac = True())
    Pushforward(TV.transform(f), ν, logjac)
end

Pullback(f::CallableInverse, ν, logjac = True()) = Pushforward(TV.transform(f.x), ν, logjac)

Pushforward(f::CallableInverse, ν, logjac = True()) = Pullback(TV.transform(f.x), ν, logjac)

Base.rand(rng::AbstractRNG, T::Type, ν::Pushforward) = ν.f(rand(rng, T, ν.μ))

Base.rand(rng::AbstractRNG, T::Type, μ::Pullback) = _inv(μ.f)(rand(rng, T, μ.ν))

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, ν::Pushforward)
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, ν))
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, μ::Pullback)
    T = MeasureBase.get_precision(ctx)
    _convert_realtype(T, rand(MeasureBase.get_rng(ctx), T, μ))
end

MeasureBase.testvalue(::Type{T}, ν::Pushforward) where {T} = _convert_realtype(T, ν.f(testvalue(T, ν.μ)))

MeasureBase.testvalue(::Type{T}, μ::Pullback) where {T} = _convert_realtype(T, _inv(μ.f)(testvalue(T, μ.ν)))

MeasureBase.basemeasure(μ::Pullback) = Pullback(μ.f, basemeasure(μ.ν), False())

MeasureBase.basemeasure(ν::Pushforward) = Pushforward(ν.f, basemeasure(ν.μ), False())

function as(ν::Pushforward{<:CallableTransform})
    t_inner = as(ν.μ)
    if t_inner isa TV.Identity ||
       (t_inner isa TV.ArrayTransformation && t_inner.inner_transformation isa TV.Identity)
        return ν.f.x
    elseif ν.f.x isa TV.ScalarTransform && t_inner isa TV.ScalarTransform
        return ν.f.x ∘ t_inner
    end
    error("as not implemented for Pushforward with inner transform $(typeof(t_inner))")
end

as(ν::Pushforward) = ν.f ∘ as(ν.μ)

function as(μ::Pullback{<:CallableTransform})
    as(μ.ν) == μ.f.x && return TV.dimension(μ.f.x) == 1 ? asℝ : as(Array, TV.dimension(μ.f.x))
    error("as not implemented for Pullback with target transform $(typeof(as(μ.ν)))")
end

as(μ::Pullback) = _inv(μ.f) ∘ as(μ.ν)

as(::Lebesgue) = asℝ

# TODO: Make this work for affine embeddings
as(d::AffinePushfwd) = _as_affine(_firstval(d))

_firstval(d::AffinePushfwd) = first(values(getfield(getfield(d, :f), :par)))
_as_affine(x::Real) = asℝ
_as_affine(x::Union{AbstractArray,Factorization}) = as(Vector, size(x, 1))

function MeasureBase.basemeasure(
    ::Pushforward{TV.CallableTransform{T},Lebesgue{typeof(ℝ)},False},
) where {T<:TV.ScalarTransform}
    Lebesgue(ℝ)
end
function MeasureBase.basemeasure(
    ::Pullback{TV.CallableTransform{T},Lebesgue{typeof(ℝ)},False},
) where {T<:TV.ScalarTransform}
    Lebesgue(ℝ)
end
function MeasureBase.basemeasure(
    ::Pushforward{TV.CallableTransform{T},LebesgueBase,False},
) where {T<:TV.ScalarTransform}
    LebesgueBase()
end
function MeasureBase.basemeasure(
    ::Pullback{TV.CallableTransform{T},LebesgueBase,False},
) where {T<:TV.ScalarTransform}
    LebesgueBase()
end
function MeasureBase.basemeasure(
    pf::Pushforward{TV.CallableTransform{T},<:MeasureBase.PowerMeasure{LebesgueBase},False},
) where {T<:TV.ArrayTransformation{<:TV.ScalarTransform}}
    LebesgueBase()^pf.f.x.dims
end
function MeasureBase.basemeasure(
    pb::Pullback{TV.CallableTransform{T},<:MeasureBase.PowerMeasure{LebesgueBase},False},
) where {T<:TV.ArrayTransformation{<:TV.ScalarTransform}}
    LebesgueBase()^pb.f.x.dims
end
function MeasureBase.basemeasure(
    pf::Pushforward{TV.CallableTransform{T},<:MeasureBase.PowerMeasure{Lebesgue{typeof(ℝ)}},False},
) where {T<:TV.ArrayTransformation{<:TV.ScalarTransform}}
    Lebesgue(ℝ)^pf.f.x.dims
end
function MeasureBase.basemeasure(
    pb::Pullback{TV.CallableTransform{T},<:MeasureBase.PowerMeasure{Lebesgue{typeof(ℝ)}},False},
) where {T<:TV.ArrayTransformation{<:TV.ScalarTransform}}
    Lebesgue(ℝ)^pb.f.x.dims
end
# t = as𝕀
# μ = Normal()
# ν = Pushforward(t, μ)
# x = rand(μ)
# julia> logdensity_def(μ, x) ≈ logdensity_def(Pushforward(inverse(t), ν), x)
# true
