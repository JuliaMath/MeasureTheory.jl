
# Exponential distribution

export Exponential

@parameterized Exponential(β)

MeasureBase.mspace_flatsize(::Type{<:Exponential}) = ()
MeasureBase.mspace_elsize(::Type{<:Exponential}) = ()
MeasureBase.massof(::Exponential) = static(1.0)
MeasureBase.insupportof(::Exponential, x) = _isnonneg_real(x)
MeasureBase.basemeasure(::Exponential) = LebesgueBase()

@kwstruct Exponential()

@inline function MeasureBase.logdensity_def(d::Exponential{()}, x)
    return -x
end

Base.rand(rng::AbstractRNG, T::Type, μ::Exponential{()}) = randexp(rng, T)

##########################
# Scale β

@kwstruct Exponential(β)

function Base.rand(rng::AbstractRNG, T::Type, d::Exponential{(:β,)})
    randexp(rng, T) * d.β
end

@inline function MeasureBase.logdensity_def(d::Exponential{(:β,)}, x)
    z = x / d.β
    return logdensity_def(Exponential(), z) - log(d.β)
end

MeasureBase.proxy(d::Exponential{(:β,)}) = Dists.Exponential(d.β)

##########################
# Log-Scale logβ

@kwstruct Exponential(logβ)

function Base.rand(rng::AbstractRNG, T::Type, d::Exponential{(:logβ,)})
    randexp(rng, T) * exp(d.logβ)
end

@inline function MeasureBase.logdensity_def(d::Exponential{(:logβ,)}, x)
    z = x * exp(-d.logβ)
    return logdensity_def(Exponential(), z) - d.logβ
end

MeasureBase.proxy(d::Exponential{(:logβ,)}) = Dists.Exponential(exp(d.logβ))

##########################
# Rate λ

@kwstruct Exponential(λ)

function Base.rand(rng::AbstractRNG, T::Type, d::Exponential{(:λ,)})
    randexp(rng, T) / d.λ
end

@inline function MeasureBase.logdensity_def(d::Exponential{(:λ,)}, x)
    z = x * d.λ
    return logdensity_def(Exponential(), z) + log(d.λ)
end

MeasureBase.proxy(d::Exponential{(:λ,)}) = Dists.Exponential(1 / d.λ)

##########################
# Log-Rate logλ

@kwstruct Exponential(logλ)

function Base.rand(rng::AbstractRNG, T::Type, d::Exponential{(:logλ,)})
    randexp(rng, T) * exp(-d.logλ)
end

@inline function MeasureBase.logdensity_def(d::Exponential{(:logλ,)}, x)
    z = x * exp(d.logλ)
    return logdensity_def(Exponential(), z) + d.logλ
end

MeasureBase.proxy(d::Exponential{(:logλ,)}) = Dists.Exponential(exp(-d.logλ))

mean(::Exponential{()}) = 1.0
var(::Exponential{()}) = 1.0
std(::Exponential{()}) = 1.0

mean(d::Exponential{(:β,)}) = d.β
var(d::Exponential{(:β,)}) = d.β^2
std(d::Exponential{(:β,)}) = d.β

mean(d::Exponential{(:logβ,)}) = exp(d.logβ)
var(d::Exponential{(:logβ,)}) = exp(2 * d.logβ)
std(d::Exponential{(:logβ,)}) = exp(d.logβ)

mean(d::Exponential{(:λ,)}) = inv(d.λ)
var(d::Exponential{(:λ,)}) = inv(d.λ^2)
std(d::Exponential{(:λ,)}) = inv(d.λ)

mean(d::Exponential{(:logλ,)}) = exp(-d.logλ)
var(d::Exponential{(:logλ,)}) = exp(-2 * d.logλ)
std(d::Exponential{(:logλ,)}) = exp(-d.logλ)

MeasureBase.smf(::Exponential{()}, x) = smf(StdExponential(), x)

MeasureBase.invsmf(::Exponential{()}, p) = invsmf(StdExponential(), p)
