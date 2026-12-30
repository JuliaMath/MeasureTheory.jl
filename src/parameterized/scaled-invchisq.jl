export ScaledInvChiSq
using MeasureTheory: @parameterized
using KeywordCalls: @kwstruct
using MeasureBase: paramsof

@parameterized ScaledInvChiSq(ν, s²)

@kwstruct ScaledInvChiSq(ν, s²)

@kwalias ScaledInvChiSq [
    df => ν
    nu => ν
]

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

function Statistics.mean(d::ScaledInvChiSq{(:ν, :s²)})
    T = float(promote_type(typeof(d.ν), typeof(d.s²)))
    ν, s² = T(d.ν), T(d.s²)
    return ν > 2 ? (ν * s²) / (ν - 2) : T(Inf)
end

function Statistics.var(d::ScaledInvChiSq{(:ν, :s²)})
    T = float(promote_type(typeof(d.ν), typeof(d.s²)))
    ν, s² = T(d.ν), T(d.s²)
    return ν > 4 ? 2 * (ν * s²)^2 / ((ν - 2)^2 * (ν - 4)) : T(Inf)
end
Statistics.std(d::ScaledInvChiSq) = sqrt(var(d))

MeasureBase.smf(d::ScaledInvChiSq{(:ν, :s²)}, x::Real) =
    smf(InverseGamma(d.ν / 2, (d.ν / 2) * d.s²), x)
MeasureBase.csmf(d::ScaledInvChiSq{(:ν, :s²)}, x::Real) =
    MeasureBase.csmf(InverseGamma(d.ν / 2, (d.ν / 2) * d.s²), x)
MeasureBase.invsmf(d::ScaledInvChiSq{(:ν, :s²)}, p::Real) =
    invsmf(InverseGamma(d.ν / 2, (d.ν / 2) * d.s²), p)
MeasureBase.invcsmf(d::ScaledInvChiSq{(:ν, :s²)}, q::Real) =
    MeasureBase.invcsmf(InverseGamma(d.ν / 2, (d.ν / 2) * d.s²), q)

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
