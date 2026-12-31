# Gumbel distribution

export Gumbel

@parameterized Gumbel(μ, β) <: ScalarFamily

@doc """
    Gumbel()
    Gumbel(μ, β)
    Gumbel(; kwargs...)

Gumbel (Type-I extreme value) distribution on `ℝ` with standard log-density
`-x - exp(-x)` (`Gumbel()`) and optional location `μ` and scale `β > 0`
parameterizations `(μ,)`, `(β,)`, or `(μ, β)`.
""" Gumbel

@kwstruct Gumbel()
@kwstruct Gumbel(μ)
@kwstruct Gumbel(β)
@kwstruct Gumbel(μ, β)

MeasureBase.preferred_stdmeasure(::Type{<:Gumbel}) = StdExponential

const AffineGumbel = Union{Gumbel{(:μ,)},Gumbel{(:β,)},Gumbel{(:μ, :β)}}
MeasureBase.proxy(d::Gumbel{(:μ,)}) = affine((μ = d.μ,), Gumbel())
MeasureBase.proxy(d::Gumbel{(:β,)}) = affine((σ = d.β,), Gumbel())
MeasureBase.proxy(d::Gumbel{(:μ, :β)}) = affine((μ = d.μ, σ = d.β), Gumbel())
@delegate AffineGumbel

MeasureBase.massof(::Gumbel{()}) = static(1.0)
MeasureBase.insupportof(::Gumbel, x) = _isfinite_real(x)
MeasureBase.basemeasure(::Gumbel{()}) = LebesgueBase()
@inline function MeasureBase.logdensity_def(::Gumbel{()}, x)
    _x = float(x)
    return -exp(-_x) - _x
end

scaleof(d::Union{Gumbel{(:β,)},Gumbel{(:μ, :β)}}) = Scale(d.β)
standard_moments(::Gumbel) = (Base.MathConstants.eulergamma, π^2 / 6, π / sqrt(6))

# exp(-X) is standard exponential
cdfrule(::Gumbel{()}) = ReversedImageOf(StdExponential())
@inline tosource(::Gumbel{()}, x) = exp(-x)
@inline fromsource(::Gumbel{()}, z) = -log(z)
@inline logtosource(::Gumbel{()}, x) = -x
@inline fromlogsource(::Gumbel{()}, lz) = -lz
