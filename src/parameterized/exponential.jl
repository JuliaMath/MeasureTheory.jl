
# Exponential distribution

export Exponential

@parameterized Exponential(β) <: ScalarFamily

@doc """
    Exponential()
    Exponential(β)
    Exponential(; kwargs...)

Exponential distribution on `[0, ∞)` supporting five parameterizations:

- `Exponential()`: unit scale/rate (`β = λ = 1`)
- `Exponential(β)` / `Exponential(β = β)`: scale (mean) `β > 0`, density `exp(-x/β) / β`
- `Exponential(logβ = logβ)`: log-scale `logβ ∈ ℝ`
- `Exponential(λ = λ)`: rate `λ > 0`, density `λ exp(-λ x)`
- `Exponential(logλ = logλ)`: log-rate `logλ ∈ ℝ`
""" Exponential

@kwstruct Exponential()
@kwstruct Exponential(β)
@kwstruct Exponential(logβ)
@kwstruct Exponential(λ)
@kwstruct Exponential(logλ)

MeasureBase.massof(::Exponential) = static(1.0)
MeasureBase.insupportof(::Exponential, x) = _isnonneg_real(x)

scaleof(d::Exponential{(:β,)}) = Scale(d.β)
scaleof(d::Exponential{(:logβ,)}) = LogScale(d.logβ)
@inline shapeof(::Exponential) = 1
valid_params(d::Exponential) = valid_scale(scaleof(d))

MeasureBase.basemeasure(::Exponential{()}) = LebesgueBase()
@inline MeasureBase.basemeasure(d::Exponential) = weightedmeasure(-logscale(scaleof(d)), LebesgueBase())
@inline MeasureBase.logdensity_def(d::Exponential, x) = -unscaled(scaleof(d), float(x))

Statistics.mean(d::Exponential) = float(scalevalue(scaleof(d)))
Statistics.var(d::Exponential) = std(d)^2
Statistics.std(d::Exponential) = mean(d)

MeasureBase.preferred_stdmeasure(::Type{<:Exponential}) = StdExponential
cdfrule(::Exponential) = ImageOf(StdExponential())
support_ends(::Exponential) = (0, Inf)
@inline tosource(d::Exponential, x) = unscaled(scaleof(d), max(x, zero(x)))
@inline fromsource(d::Exponential, z) = scaled(scaleof(d), z)
@inline logtosource(d::Exponential, x) = log(max(x, zero(x))) - logscale(scaleof(d))
@inline fromlogsource(d::Exponential, lz) = exp(lz + logscale(scaleof(d)))
