export ScaledInvChiSq
using MeasureTheory: @parameterized
using KeywordCalls: @kwstruct
using MeasureBase: paramsof

@parameterized ScaledInvChiSq(ν, s²)

@kwstruct ScaledInvChiSq(ν, s²)

MeasureBase.mspace_flatsize(::Type{<:ScaledInvChiSq}) = ()
MeasureBase.mspace_elsize(::ScaledInvChiSq) = ()
MeasureBase.massof(::ScaledInvChiSq) = static(1.0)
MeasureBase.basemeasure(::ScaledInvChiSq) = LebesgueBase()

function MeasureBase.insupportof(d::ScaledInvChiSq, x)
    _ispos_real(x)
end

function distproxy(d::ScaledInvChiSq{(:ν, :s²)})
    pars = paramsof(d)
    halfν = pars.ν / 2
    s² = pars.s²
    α = halfν
    β = halfν * s²
    return Dists.InverseGamma(α, β; check_args = false)
end

@inline function MeasureBase.logdensity_def(d::ScaledInvChiSq{(:ν, :s²)}, x)
    halfν = d.ν / 2
    s² = d.s²
    x isa Real && x == Inf && return oftype(float(halfν * s² * x), -Inf)
    _x = _pos(x)
    return halfν * (log(halfν) + log(s²)) - loggamma(halfν) - (halfν + 1) * log(_x) -
           (halfν * s²) / _x
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::ScaledInvChiSq) where {T}
    return _dist_rand(rng, T, distproxy(d))
end

MeasureBase.preferred_stdmeasure(::Type{<:ScaledInvChiSq}) = MeasureBase.StdLogistic

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::ScaledInvChiSq, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, distproxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::ScaledInvChiSq, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, distproxy(d), l)
