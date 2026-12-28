
# Gamma distribution

export Gamma

@parameterized Gamma()

MeasureBase.mspace_flatsize(::Type{<:Gamma}) = ()
massof(::Gamma) = static(1.0)

@kwstruct Gamma()

proxy(::Gamma{()}) = Exponential()

rand(rng::AbstractRNG, T::Type, ::Gamma{()}) = rand(rng, T, Exponential())

@useproxy Gamma{()}

@kwstruct Gamma(k)

Gamma(k) = Gamma((k = k,))

rand(rng::AbstractRNG, T::Type, d::Gamma{(:k,)}) = T(_dist_rand(rng, T, Dists.Gamma(d.k)))

@inline function logdensity_def(d::Gamma{(:k,)}, x)
    return xlogy(d.k - 1, x) - x
end

function basemeasure(d::Gamma{(:k,)})
    ℓ = -loggamma(d.k)
    weightedmeasure(ℓ, LebesgueBase())
end

mean(d::Gamma) = mean(proxy(d))
var(d::Gamma) = var(proxy(d))
std(d::Gamma) = std(proxy(d))

mean(d::Gamma{(:k,)}) = d.k
var(d::Gamma{(:k,)}) = d.k
std(d::Gamma{(:k,)}) = sqrt(d.k)

@kwstruct Gamma(k, σ)

Gamma(k, σ) = Gamma((k = k, σ = σ))

@useproxy Gamma{(:k, :σ)}
function proxy(d::Gamma{(:k, :σ)})
    affine((σ = d.σ,), Gamma((k = d.k,)))
end

Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:k, :σ)}) = rand(rng, T, proxy(d))

@kwstruct Gamma(k, λ)

Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:k, :λ)}) = rand(rng, T, proxy(d))

@useproxy Gamma{(:k, :λ)}
function proxy(d::Gamma{(:k, :λ)})
    affine((λ = d.λ,), Gamma((k = d.k,)))
end

insupportof(::Gamma, x) = x > 0

@kwstruct Gamma(μ, ϕ)

function Base.rand(rng::AbstractRNG, T::Type, d::Gamma{(:μ, :ϕ)})
    rand(rng, T, Gamma((k = inv(d.ϕ), σ = d.μ * d.ϕ)))
end

mean(d::Gamma{(:μ, :ϕ)}) = d.μ
var(d::Gamma{(:μ, :ϕ)}) = d.ϕ * d.μ^2
std(d::Gamma{(:μ, :ϕ)}) = sqrt(d.ϕ) * d.μ

@inline function logdensity_def(d::Gamma{(:μ, :ϕ)}, x)
    x_μ = x / d.μ
    inv(d.ϕ) * (log(x_μ) - x_μ) - log(x)
end

function basemeasure(d::Gamma{(:μ, :ϕ)})
    ϕ = d.ϕ
    ϕinv = inv(ϕ)
    ℓ = -ϕinv * log(ϕ) - first(logabsgamma(ϕinv))
    weightedmeasure(ℓ, LebesgueBase())
end

function basemeasure(d::Gamma{(:μ, :ϕ),Tuple{M,StaticFloat64{ϕ}}}) where {M,ϕ}
    ϕinv = inv(ϕ)
    ℓ = static(-ϕinv * log(ϕ) - first(logabsgamma(ϕinv)))
    weightedmeasure(ℓ, LebesgueBase())
end
