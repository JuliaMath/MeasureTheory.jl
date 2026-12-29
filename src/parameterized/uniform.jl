
# Uniform distribution

export Uniform

@parameterized Uniform(a, b)
@kwstruct Uniform()
@kwstruct Uniform(a, b)

###############################################################################
# Standard Uniform

MeasureBase.mspace_flatsize(::Type{<:Uniform}) = ()
MeasureBase.mspace_elsize(::Type{<:Uniform}) = ()
MeasureBase.massof(::Uniform) = static(1.0)

MeasureBase.insupportof(::Uniform{()}) = in𝕀
MeasureBase.insupportof(::Uniform{()}, x) = in𝕀(x)

@inline MeasureBase.basemeasure(::Uniform{()}) = LebesgueBase()

MeasureBase.logdensity_def(d::Uniform{()}, x) = 0.0

Base.rand(rng::AbstractRNG, T::Type, μ::Uniform{()}) = rand(rng, T)

###############################################################################
# Uniform

MeasureBase.proxy(d::Uniform{(:a, :b)}) = affine((μ = d.a, σ = d.b - d.a), Uniform())
@useproxy Uniform{(:a, :b)}
Base.rand(rng::Random.AbstractRNG, ::Type{T}, μ::Uniform) where {T} = rand(rng, T, proxy(μ))

mean(::Uniform{()}) = 0.5
var(::Uniform{()}) = 1 / 12
std(::Uniform{()}) = sqrt(1 / 12)
mean(d::Uniform) = mean(proxy(d))
var(d::Uniform) = var(proxy(d))
std(d::Uniform) = std(proxy(d))

MeasureBase.smf(::Uniform{()}, x) = smf(StdUniform(), x)
MeasureBase.invsmf(::Uniform{()}, p) = invsmf(StdUniform(), p)

MeasureBase.proxy(::Uniform{()}) = Dists.Uniform()
