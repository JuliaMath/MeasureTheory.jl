using TransformVariables: AbstractTransform, CallableTransform, CallableInverse

export Pushforward
export Pullback

_inv(f::CallableTransform) = TV.inverse(f.x)
_inv(f) = inverse(f)

struct Pushforward{F,M,L} <: AbstractMeasure
    f::F
    μ::M
    logjac::L
end

Base.:(==)(a::Pushforward, b::Pushforward) = a.f == b.f && a.μ == b.μ && a.logjac == b.logjac
function Base.isequal(a::Pushforward, b::Pushforward)
    isequal(a.f, b.f) && isequal(a.μ, b.μ) && isequal(a.logjac, b.logjac)
end

MeasureBase.insupportof(d::Pushforward, x) = insupportof(d.μ, _inv(d.f)(x))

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

MeasureBase.insupportof(d::Pullback, x) = insupportof(d.ν, d.f(x))

function Pretty.tile(pf::Pullback{<:TV.CallableTransform})
    Pretty.list_layout(Pretty.tile.([pf.f.x, pf.ν, pf.logjac]); prefix = :Pullback)
end

function Pretty.tile(pf::Pullback)
    Pretty.list_layout(Pretty.tile.([pf.f, pf.ν, pf.logjac]); prefix = :Pullback)
end

@inline function MeasureBase.logdensity_def(pb::Pullback{F,M,True}, x) where {F<:CallableTransform,M}
    f = pb.f
    ν = pb.ν
    y, logJ = TV.transform_and_logjac(f.x, x)
    return logdensity_def(ν, y) + logJ
end

@inline function MeasureBase.logdensity_def(pb::Pullback{F,M,False}, x) where {F<:CallableTransform,M}
    f = pb.f
    ν = pb.ν
    y = f(x)
    return logdensity_def(ν, y)
end

@inline function MeasureBase.logdensity_def(pf::Pushforward{F,M,True}, y) where {F<:CallableTransform,M}
    f = pf.f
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

as(ν::Pushforward) = ν.f ∘ as(ν.μ)

as(μ::Pullback) = _inv(μ.f) ∘ as(μ.ν)

as(::Lebesgue) = asℝ

# TODO: Make this work for affine embeddings
as(d::AffinePushfwd) = _as_affine(_firstval(d))

_firstval(d::AffinePushfwd) = first(values(getfield(getfield(d, :f), :par)))
_as_affine(x::Real) = asℝ
_as_affine(x::AbstractArray) = as(Vector, size(x, 1))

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
# t = as𝕀
# μ = Normal()
# ν = Pushforward(t, μ)
# x = rand(μ)
# julia> logdensity_def(μ, x) ≈ logdensity_def(Pushforward(inverse(t), ν), x)
# true
