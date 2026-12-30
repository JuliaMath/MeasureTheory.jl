export ScaledInvChiSq
using MeasureTheory: @parameterized
using KeywordCalls: @kwstruct
using MeasureBase: paramsof

@parameterized ScaledInvChiSq(ν, s²)

@doc """
    ScaledInvChiSq(ν, s²)
    ScaledInvChiSq(; ν, s²)

Scaled inverse-chi-squared distribution on `(0, ∞)` with degrees of freedom
`ν > 0` and scale parameter `s² > 0` (equivalent to
`InverseGamma(k = ν / 2, σ = ν * s² / 2)`).
Keyword aliases: `df` / `nu` → `ν`.
""" ScaledInvChiSq

@kwstruct ScaledInvChiSq(ν, s²)

@kwalias ScaledInvChiSq [
    df => ν
    nu => ν
]

MeasureBase.mspace_flatsize(::Type{<:ScaledInvChiSq}) = ()
MeasureBase.mspace_elsize(::ScaledInvChiSq) = ()
MeasureBase.massof(::ScaledInvChiSq) = static(1.0)
MeasureBase.basemeasure(::ScaledInvChiSq) = LebesgueBase()

function MeasureBase.insupportof(::ScaledInvChiSq, x)
    _ispos_real(x)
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
MeasureBase.logsmf(d::ScaledInvChiSq{(:ν, :s²)}, x::Real) =
    MeasureBase.logsmf(InverseGamma(d.ν / 2, (d.ν / 2) * d.s²), x)
MeasureBase.logcsmf(d::ScaledInvChiSq{(:ν, :s²)}, x::Real) =
    MeasureBase.logcsmf(InverseGamma(d.ν / 2, (d.ν / 2) * d.s²), x)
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
    halfν = d.ν / 2
    return _rand_invgamma(rng, T, halfν, halfν * d.s²)
end

MeasureBase.preferred_stdmeasure(::Type{<:ScaledInvChiSq}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::ScaledInvChiSq,
    x,
)
    halfν = d.ν / 2
    return MeasureBase._nan_outside(d, x, _invgamma_to_stdlogistic(halfν, halfν * d.s², x))
end
@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::ScaledInvChiSq,
    l,
)
    halfν = d.ν / 2
    return _invgamma_from_stdlogistic(halfν, halfν * d.s², l)
end
