
# Uniform distribution

export Uniform

@parameterized Uniform()
@kwstruct Uniform()
@kwstruct Uniform(a, b)

###############################################################################
# Standard Uniform

MeasureBase.mspace_flatsize(::Type{<:Uniform}) = ()
MeasureBase.mspace_elsize(::Type{<:Uniform}) = ()
massof(::Uniform) = static(1.0)

insupportof(::Uniform{()}) = in𝕀
insupportof(::Uniform{()}, x) = in𝕀(x)

@inline basemeasure(::Uniform{()}) = LebesgueBase()

logdensity_def(d::Uniform{()}, x) = 0.0

Base.rand(rng::AbstractRNG, T::Type, μ::Uniform{()}) = rand(rng, T)

###############################################################################
# Uniform

Uniform(a, b) = Uniform((a = a, b = b))

proxy(d::Uniform{(:a, :b)}) = affine((μ = d.a, σ = d.b - d.a), Uniform())
@useproxy Uniform{(:a, :b)}
Base.rand(rng::Random.AbstractRNG, ::Type{T}, μ::Uniform) where {T} = rand(rng, T, proxy(μ))

mean(::Uniform{()}) = 0.5
var(::Uniform{()}) = 1 / 12
std(::Uniform{()}) = sqrt(1 / 12)
mean(d::Uniform) = mean(proxy(d))
var(d::Uniform) = var(proxy(d))
std(d::Uniform) = std(proxy(d))

smf(::Uniform{()}, x) = smf(StdUniform(), x)
invsmf(::Uniform{()}, p) = invsmf(StdUniform(), p)

proxy(::Uniform{()}) = Dists.Uniform()
