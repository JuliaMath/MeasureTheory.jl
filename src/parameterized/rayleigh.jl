# Rayleigh distribution on (0, ∞)

export Rayleigh

@parameterized Rayleigh(σ) <: ScalarFamily

@doc """
    Rayleigh()
    Rayleigh(σ)
    Rayleigh(; kwargs...)

Rayleigh distribution on `(0, ∞)` with scale `σ > 0` (or inverse-scale `λ = 1/σ > 0`,
default `σ = 1`) and density `(x / σ²) exp(-x² / (2 σ²))`.
Keyword aliases: `scale` / `sigma` → `σ`, `rate` → `λ`.
""" Rayleigh

@kwstruct Rayleigh()
@kwstruct Rayleigh(σ)
@kwstruct Rayleigh(λ)

@kwalias Rayleigh [
    scale => σ
    sigma => σ
    rate  => λ
]

MeasureBase.massof(::Rayleigh) = static(1.0)
MeasureBase.insupportof(::Rayleigh, x) = _ispos_real(x)
valid_params(d::Rayleigh) = valid_scale(scaleof(d))

MeasureBase.basemeasure(::Rayleigh{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::Rayleigh) = weightedmeasure(-2 * logscale(scaleof(d)), LebesgueBase())
@inline MeasureBase.logdensity_def(d::Rayleigh, x) = (_x = _pos(x); log(_x) - unscaled(scaleof(d), _x)^2 / 2)

Statistics.mean(d::Rayleigh) = scaled(scaleof(d), sqrt(_numtype(d)(π) / 2))
Statistics.var(d::Rayleigh) = std(d)^2
Statistics.std(d::Rayleigh) = scaled(scaleof(d), sqrt(2 - _numtype(d)(π) / 2))

MeasureBase.preferred_stdmeasure(::Type{<:Rayleigh}) = StdExponential
support_ends(::Rayleigh) = (0, Inf)
cdfrule(::Rayleigh) = ImageOf(StdExponential())
@inline tosource(d::Rayleigh, x) = unscaled(scaleof(d), max(x, zero(x)))^2 / 2
@inline fromsource(d::Rayleigh, z) = scaled(scaleof(d), sqrt(2 * z))
@inline logtosource(d::Rayleigh, x) = 2 * log(unscaled(scaleof(d), max(x, zero(x)))) - logtwo
@inline fromlogsource(d::Rayleigh, lz) = scaled(scaleof(d), exp((lz + logtwo) / 2))
