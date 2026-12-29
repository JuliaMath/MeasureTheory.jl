
# Laplace distribution

export Laplace

@parameterized Laplace(μ, σ)

@kwstruct Laplace()
@kwstruct Laplace(μ)
@kwstruct Laplace(σ)
@kwstruct Laplace(μ, σ)
@kwstruct Laplace(λ)
@kwstruct Laplace(μ, λ)

MeasureBase.mspace_flatsize(::Type{<:Laplace}) = ()
MeasureBase.mspace_elsize(::Laplace) = ()
MeasureBase.massof(::Laplace) = static(1.0)
MeasureBase._symmetric_about_zero(::Laplace{()}) = True()
MeasureBase._symmetric_about_zero(d::Laplace) = MeasureBase._symmetric_about_zero(proxy(d))

for N in AFFINEPARS
    @eval begin
        MeasureBase.proxy(d::Laplace{$N}) = affine(paramsof(d), Laplace())
        @useproxy Laplace{$N}
    end
end

MeasureBase.insupportof(::Laplace, x) = _isfinite_real(x)

@inline function MeasureBase.logdensity_def(d::Laplace{()}, x)
    return -abs(x)
end

MeasureBase.basemeasure(::Laplace{()}) = WeightedMeasure(static(-logtwo), LebesgueBase())

# @affinepars Laplace

function Base.rand(rng::AbstractRNG, ::Type{T}, μ::Laplace{()}) where {T}
    sign = rand(rng, Bool)
    absx = randexp(rng, T)
    sign == true ? absx : -absx
end

Base.rand(rng::AbstractRNG, ::Type{T}, μ::Laplace) where {T} = Base.rand(rng, T, proxy(μ))

function MeasureBase.smf(::Laplace{()}, x)
    T = float(typeof(x))
    isnan(x) && return T(NaN)
    x < zero(x) ? T(0.5) * exp(x) : one(T) - T(0.5) * exp(-x)
end

function MeasureBase.invsmf(::Laplace{()}, p)
    T = float(typeof(p))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    p ≤ T(0.5) ? log(2 * p) : -log(2 * (one(T) - p))
end

distproxy(::Laplace{()}) = Dists.Laplace()
