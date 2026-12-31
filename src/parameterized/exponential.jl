
# Exponential distribution

export Exponential

@parameterized Exponential(β)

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

MeasureBase.mspace_flatsize(::Type{<:Exponential}) = ()
MeasureBase.mspace_elsize(::Exponential) = ()
MeasureBase.massof(::Exponential) = static(1.0)
MeasureBase.insupportof(::Exponential, x) = _isnonneg_real(x)
MeasureBase.basemeasure(::Exponential) = LebesgueBase()

@kwstruct Exponential()

@inline function MeasureBase.logdensity_def(d::Exponential{()}, x)
    return -x
end

Base.rand(rng::AbstractRNG, ::Type{T}, μ::Exponential{()}) where {T} = randexp(rng, T)

##########################
# Scale β

@kwstruct Exponential(β)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Exponential{(:β,)}) where {T}
    randexp(rng, T) * d.β
end

@inline function MeasureBase.logdensity_def(d::Exponential{(:β,)}, x)
    z = x / d.β
    return logdensity_def(Exponential(), z) - log(d.β)
end

##########################
# Log-Scale logβ

@kwstruct Exponential(logβ)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Exponential{(:logβ,)}) where {T}
    randexp(rng, T) * exp(d.logβ)
end

@inline function MeasureBase.logdensity_def(d::Exponential{(:logβ,)}, x)
    z = _mul_nonneg_rate(x, exp(-d.logβ))
    return logdensity_def(Exponential(), z) - d.logβ
end

##########################
# Rate λ

@kwstruct Exponential(λ)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Exponential{(:λ,)}) where {T}
    randexp(rng, T) / d.λ
end

@inline function MeasureBase.logdensity_def(d::Exponential{(:λ,)}, x)
    z = x * d.λ
    return logdensity_def(Exponential(), z) + log(d.λ)
end

##########################
# Log-Rate logλ

@kwstruct Exponential(logλ)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Exponential{(:logλ,)}) where {T}
    randexp(rng, T) * exp(-d.logλ)
end

@inline function MeasureBase.logdensity_def(d::Exponential{(:logλ,)}, x)
    z = _mul_nonneg_rate(x, exp(d.logλ))
    return logdensity_def(Exponential(), z) + d.logλ
end

Statistics.mean(::Exponential{()}) = 1.0
Statistics.var(::Exponential{()}) = 1.0
Statistics.std(::Exponential{()}) = 1.0

Statistics.mean(d::Exponential{(:β,)}) = d.β
Statistics.var(d::Exponential{(:β,)}) = d.β^2
Statistics.std(d::Exponential{(:β,)}) = d.β

Statistics.mean(d::Exponential{(:logβ,)}) = exp(d.logβ)
Statistics.var(d::Exponential{(:logβ,)}) = exp(2 * d.logβ)
Statistics.std(d::Exponential{(:logβ,)}) = exp(d.logβ)

Statistics.mean(d::Exponential{(:λ,)}) = inv(d.λ)
Statistics.var(d::Exponential{(:λ,)}) = inv(d.λ^2)
Statistics.std(d::Exponential{(:λ,)}) = inv(d.λ)

Statistics.mean(d::Exponential{(:logλ,)}) = exp(-d.logλ)
Statistics.var(d::Exponential{(:logλ,)}) = exp(-2 * d.logλ)
Statistics.std(d::Exponential{(:logλ,)}) = exp(-d.logλ)

MeasureBase.smf(::Exponential{()}, x) = smf(StdExponential(), x)
MeasureBase.csmf(::Exponential{()}, x) = MeasureBase.csmf(StdExponential(), x)
MeasureBase.invsmf(::Exponential{()}, p) = invsmf(StdExponential(), p)
MeasureBase.invcsmf(::Exponential{()}, q) = MeasureBase.invcsmf(StdExponential(), q)

MeasureBase.smf(d::Exponential{(:β,)}, x) = smf(StdExponential(), x / d.β)
MeasureBase.csmf(d::Exponential{(:β,)}, x) = MeasureBase.csmf(StdExponential(), x / d.β)
MeasureBase.invsmf(d::Exponential{(:β,)}, p) = invsmf(StdExponential(), p) * d.β
MeasureBase.invcsmf(d::Exponential{(:β,)}, q) = MeasureBase.invcsmf(StdExponential(), q) * d.β

MeasureBase.smf(d::Exponential{(:logβ,)}, x) = smf(StdExponential(), _mul_nonneg_rate(x, exp(-d.logβ)))
MeasureBase.csmf(d::Exponential{(:logβ,)}, x) = MeasureBase.csmf(StdExponential(), _mul_nonneg_rate(x, exp(-d.logβ)))
MeasureBase.invsmf(d::Exponential{(:logβ,)}, p) = invsmf(StdExponential(), p) * exp(d.logβ)
MeasureBase.invcsmf(d::Exponential{(:logβ,)}, q) = MeasureBase.invcsmf(StdExponential(), q) * exp(d.logβ)

MeasureBase.smf(d::Exponential{(:λ,)}, x) = smf(StdExponential(), x * d.λ)
MeasureBase.csmf(d::Exponential{(:λ,)}, x) = MeasureBase.csmf(StdExponential(), x * d.λ)
MeasureBase.invsmf(d::Exponential{(:λ,)}, p) = invsmf(StdExponential(), p) / d.λ
MeasureBase.invcsmf(d::Exponential{(:λ,)}, q) = MeasureBase.invcsmf(StdExponential(), q) / d.λ

MeasureBase.smf(d::Exponential{(:logλ,)}, x) = smf(StdExponential(), _mul_nonneg_rate(x, exp(d.logλ)))
MeasureBase.csmf(d::Exponential{(:logλ,)}, x) = MeasureBase.csmf(StdExponential(), _mul_nonneg_rate(x, exp(d.logλ)))
MeasureBase.invsmf(d::Exponential{(:logλ,)}, p) = invsmf(StdExponential(), p) * exp(-d.logλ)
MeasureBase.invcsmf(d::Exponential{(:logλ,)}, q) = MeasureBase.invcsmf(StdExponential(), q) * exp(-d.logλ)

MeasureBase.preferred_stdmeasure(::Type{<:Exponential}) = MeasureBase.StdExponential

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Exponential{()}, x) =
    MeasureBase._nan_outside(d, x, float(x))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, ::Exponential{()}, z) =
    MeasureBase._nan_outside(MeasureBase.StdExponential(), z, float(z))

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Exponential{(:β,)}, x) =
    MeasureBase._nan_outside(d, x, float(x / d.β))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, d::Exponential{(:β,)}, z) =
    MeasureBase._nan_outside(MeasureBase.StdExponential(), z, float(z * d.β))

@inline MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdExponential},
    d::Exponential{(:logβ,)},
    x,
) = MeasureBase._nan_outside(d, x, float(_mul_nonneg_rate(x, exp(-d.logβ))))
@inline MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdExponential},
    d::Exponential{(:logβ,)},
    z,
) = MeasureBase._nan_outside(MeasureBase.StdExponential(), z, float(z * exp(d.logβ)))

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdExponential}, d::Exponential{(:λ,)}, x) =
    MeasureBase._nan_outside(d, x, float(x * d.λ))
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdExponential}, d::Exponential{(:λ,)}, z) =
    MeasureBase._nan_outside(MeasureBase.StdExponential(), z, float(z / d.λ))

@inline MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdExponential},
    d::Exponential{(:logλ,)},
    x,
) = MeasureBase._nan_outside(d, x, float(_mul_nonneg_rate(x, exp(d.logλ))))
@inline MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdExponential},
    d::Exponential{(:logλ,)},
    z,
) = MeasureBase._nan_outside(MeasureBase.StdExponential(), z, float(z * exp(-d.logλ)))
