export ScaledInvChiSq
using MeasureTheory: @parameterized
using KeywordCalls: @kwstruct
using MeasureBase: paramsof

@parameterized ScaledInvChiSq(ν, s²)

@kwstruct ScaledInvChiSq(ν, s²)

MeasureBase.mspace_flatsize(::Type{<:ScaledInvChiSq}) = ()
MeasureBase.mspace_elsize(::Type{<:ScaledInvChiSq}) = ()
MeasureBase.massof(::ScaledInvChiSq) = static(1.0)
MeasureBase.basemeasure(::ScaledInvChiSq) = LebesgueBase()

function MeasureBase.insupportof(d::ScaledInvChiSq, x)
    _ispos_real(x)
end

function MeasureBase.proxy(d::ScaledInvChiSq{(:ν, :s²)})
    pars = paramsof(d)
    halfν = pars.ν / 2
    s² = pars.s²
    α = halfν
    β = halfν * s²
    return Dists.InverseGamma(α, β; check_args = false)
end

MeasureBase.logdensity_def(d::ScaledInvChiSq{(:ν, :s²)}, x) = Dists.logpdf(proxy(d), _pos(x))

function Base.rand(rng::AbstractRNG, ::Type{T}, d::ScaledInvChiSq) where {T}
    return _dist_rand(rng, T, proxy(d))
end
