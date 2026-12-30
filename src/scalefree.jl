export ScaleFree
using MeasureBase: LebesgueBase

"""
    ScaleFree()

Improper Jeffreys scale-invariant prior on `(0, ∞)` with density `1 / x`
relative to Lebesgue measure (`logdensityof(ScaleFree(), x) == -log(x)` for
`x > 0`, `massof(ScaleFree()) == Inf`).
"""
struct ScaleFree <: AbstractMeasure end

MeasureBase.mspace_flatsize(::Type{ScaleFree}) = ()
MeasureBase.mspace_elsize(::ScaleFree) = ()
MeasureBase.massof(::ScaleFree) = static(Inf)

MeasureBase.insupportof(::ScaleFree, x) = _ispos_real(x)

@inline MeasureBase.logdensity_def(::ScaleFree, x) = -log(_pos(x))
@inline MeasureBase.basemeasure(::ScaleFree) = LebesgueBase()

MeasureBase.testvalue(::Type{T}, ::ScaleFree) where {T} = one(T)
