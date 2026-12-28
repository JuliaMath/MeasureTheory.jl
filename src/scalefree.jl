export ScaleFree
using MeasureBase: LebesgueBase
struct ScaleFree <: AbstractMeasure end

MeasureBase.mspace_flatsize(::Type{ScaleFree}) = ()
MeasureBase.mspace_elsize(::Type{ScaleFree}) = ()
MeasureBase.massof(::ScaleFree) = static(Inf)

MeasureBase.insupportof(::ScaleFree, x) = _ispos_real(x)

@inline MeasureBase.logdensity_def(::ScaleFree, x) = -log(_pos(x))
@inline MeasureBase.basemeasure(::ScaleFree) = LebesgueBase()

MeasureBase.testvalue(::Type{T}, ::ScaleFree) where {T} = one(T)
