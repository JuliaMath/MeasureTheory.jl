
# Cauchy distribution

export Cauchy, HalfCauchy

@parameterized Cauchy(μ, σ)

@kwstruct Cauchy()
@kwstruct Cauchy(μ)
@kwstruct Cauchy(σ)
@kwstruct Cauchy(μ, σ)
@kwstruct Cauchy(λ)
@kwstruct Cauchy(μ, λ)

MeasureBase.logdensity_def(d::Cauchy, x) = logdensity_def(proxy(d), x)

MeasureBase.basemeasure(d::Cauchy) = WeightedMeasure(static(-logπ), LebesgueBase())
MeasureBase.massof(::Cauchy) = static(1.0)
MeasureBase.mspace_flatsize(::Type{<:Cauchy}) = ()
MeasureBase.mspace_elsize(::Cauchy) = ()
MeasureBase._symmetric_about_zero(::Cauchy{()}) = True()
MeasureBase._symmetric_about_zero(d::Cauchy) = MeasureBase._symmetric_about_zero(proxy(d))

# @affinepars Cauchy

@inline function MeasureBase.logdensity_def(d::Cauchy{()}, x)
    return -log1p(x^2)
end

Base.rand(rng::AbstractRNG, T::Type, μ::Cauchy{()}) = randn(rng, T) / randn(rng, T)

Base.rand(::ConstantRNG, ::Type{T}, ::Cauchy{()}) where {T} = zero(T)

for N in AFFINEPARS
    @eval begin
        MeasureBase.proxy(d::Cauchy{$N}) = affine(paramsof(d), Cauchy())
        @useproxy Cauchy{$N}
        function Base.rand(rng::AbstractRNG, ::Type{T}, d::Cauchy{$N}) where {T}
            rand(rng, T, affine(paramsof(d), Cauchy()))
        end
    end
end

@half Cauchy

HalfCauchy(σ) = HalfCauchy(σ = σ)

Base.rand(::ConstantRNG, ::Type{T}, μ::Half{<:Cauchy}) where {T} = one(T)

MeasureBase.insupportof(::Cauchy, x) = _isfinite_real(x)

function MeasureBase.smf(::Cauchy{()}, x)
    invπ * atan(x) + 0.5
end

function MeasureBase.invsmf(::Cauchy{()}, p)
    tan(π * (p - 0.5))
end

distproxy(d::Cauchy{()}) = Dists.Cauchy()
