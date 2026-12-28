
# StudentT distribution

export StudentT, HalfStudentT
using Statistics: quantile

@parameterized StudentT(ν)

@kwstruct StudentT(ν)
@kwstruct StudentT(ν, μ)
@kwstruct StudentT(ν, σ)
@kwstruct StudentT(ν, λ)
@kwstruct StudentT(ν, μ, σ)
@kwstruct StudentT(ν, μ, λ)

for N in AFFINEPARS
    @eval begin
        function proxy(d::StudentT{(:ν, $N...)})
            affine(NamedTuple{$N}(paramsof(d)), StudentT((ν = d.ν,)))
        end
    end
end

logdensity_def(d::StudentT, x) = logdensity_def(proxy(d), x)
basemeasure(d::StudentT) = basemeasure(proxy(d))
Base.rand(rng::AbstractRNG, ::Type{T}, μ::StudentT) where {T} = rand(rng, T, proxy(μ))

# @affinepars StudentT

StudentT(ν, μ, σ) = StudentT((ν = ν, μ = μ, σ = σ))

@kwalias StudentT [
    df       => ν
    nu       => ν
    location => μ
    mean     => μ # Doesn't really always exist, but ok fine
    mu       => μ
    scale    => σ
    sigma    => σ
]

@inline function logdensity_def(d::StudentT{(:ν,),Tuple{T}}, x::Number) where {T<:Number}
    ν = d.ν
    return _xlog1py((ν + 1) / (-2), x^2 / ν)
end

@inline function logdensity_def(d::StudentT{(:ν,)}, x)
    ν = d.ν
    return (ν + 1) / (-2) * log1p(x^2 / ν)
end

@inline function basemeasure(d::StudentT{(:ν,)})
    ℓ = loggamma((d.ν + 1) / 2) - loggamma(d.ν / 2) - log(π * d.ν) / 2
    weightedmeasure(ℓ, LebesgueBase())
end

Base.rand(rng::AbstractRNG, T::Type, μ::StudentT{(:ν,)}) = _dist_rand(rng, T, Dists.TDist(μ.ν))

@half StudentT

HalfStudentT(ν, σ) = HalfStudentT((ν = ν, σ = σ))

insupportof(::StudentT, x) = _isfinite_real(x)
insupportof(::StudentT) = _isfinite_real

proxy(d::StudentT{(:ν,)}) = Dists.TDist(d.ν)

smf(d::StudentT, x) = smf(proxy(d), x)
invsmf(d::StudentT, p) = invsmf(proxy(d), p)

smf(d::StudentT{(:ν,)}, x) = Dists.cdf(proxy(d), x)
invsmf(d::StudentT{(:ν,)}, p) = quantile(proxy(d), p)

massof(::StudentT) = static(1.0)
MeasureBase.mspace_flatsize(::Type{<:StudentT}) = ()
MeasureBase.mspace_elsize(::Type{<:StudentT}) = ()
