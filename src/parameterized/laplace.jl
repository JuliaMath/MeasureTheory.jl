
# Laplace distribution

export Laplace

@parameterized Laplace()

@kwstruct Laplace()
@kwstruct Laplace(μ)
@kwstruct Laplace(σ)
@kwstruct Laplace(μ, σ)
@kwstruct Laplace(λ)
@kwstruct Laplace(μ, λ)

MeasureBase.mspace_flatsize(::Type{<:Laplace}) = ()
MeasureBase.mspace_elsize(::Type{<:Laplace}) = ()
massof(::Laplace) = static(1.0)

for N in AFFINEPARS
    @eval begin
        proxy(d::Laplace{$N}) = affine(paramsof(d), Laplace())
        @useproxy Laplace{$N}
    end
end

insupportof(::Laplace, x) = _isfinite_real(x)

@inline function logdensity_def(d::Laplace{()}, x)
    return -abs(x)
end

Laplace(μ, σ) = Laplace((μ = μ, σ = σ))

basemeasure(::Laplace{()}) = WeightedMeasure(static(-logtwo), LebesgueBase())

# @affinepars Laplace

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::Laplace{()}) where {T}
    sign = rand(rng, Bool)
    absx = randexp(rng, T)
    sign == true ? absx : -absx
end

Base.rand(rng::AbstractRNG, ::Type{T}, μ::Laplace) where {T} = Base.rand(rng, T, proxy(μ))
