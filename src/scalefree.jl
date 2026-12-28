export ScaleFree
using MeasureBase: LebesgueBase
struct ScaleFree <: AbstractMeasure end

MeasureBase.mspace_flatsize(::Type{ScaleFree}) = ()

MeasureBase.insupportof(::ScaleFree, x) = x > zero(x)

@inline MeasureBase.logdensity_def(::ScaleFree, x) = inv(x)
@inline MeasureBase.basemeasure(::ScaleFree) = LebesgueBase()

MeasureBase.testvalue(::Type{T}, d::ScaleFree) where {T} = one(T)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::ScaleFree) where {T}
    one(T)
end

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, d::ScaleFree)
    rand(MeasureBase.get_rng(ctx), MeasureBase.get_precision(ctx), d)
end
