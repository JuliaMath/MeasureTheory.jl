# using StatsFuns
export Normal, HalfNormal

# The `@parameterized` macro below does three things:
# 1. Defines the `Normal` struct 
#
#    struct Normal{N, T} <: (ParameterizedMeasure){N}
#        par::MeasureTheory.NamedTuple{N, T}
#    end
#
#    (Note that this is the same form required by the `@kwstruct` in the
#    KeywordCalls package.)  
#
# 2. Sets the base measure
#
#    basemeasure(::Normal) = (1 / sqrt2π) * Lebesgue(ℝ)
#
#    This just means that (log-)densities will be defined relative to this.
#    Including the `(1 / sqrt2π)` in the base measure allows us to avoid
#    carrying around the normalization constant.
#   
# 3. Sets up a method for a call with two unnamed arguments,
#
#    Normal(μ, σ) = Normal((μ=μ, σ=σ))
#
@parameterized Normal(μ, σ)

Statistics.mean(::Normal{()}) = 0.0
Statistics.std(::Normal{()}) = 1.0
Statistics.var(::Normal{()}) = 1.0
Statistics.mean(d::Normal) = mean(proxy(d))
Statistics.std(d::Normal) = std(proxy(d))
Statistics.var(d::Normal) = var(proxy(d))

MeasureBase.massof(::Normal) = static(1.0)
MeasureBase.mspace_flatsize(::Type{<:Normal}) = ()
MeasureBase.mspace_elsize(::Normal) = ()
MeasureBase._symmetric_about_zero(::Normal{()}) = True()
MeasureBase._symmetric_about_zero(::Normal{(:σ²,)}) = True()
MeasureBase._symmetric_about_zero(::Normal{(:τ,)}) = True()
MeasureBase._symmetric_about_zero(d::Normal{(:μ, :logσ)}) = static(iszero(d.μ))
MeasureBase._symmetric_about_zero(d::Normal) = MeasureBase._symmetric_about_zero(proxy(d))

for N in AFFINEPARS
    @eval begin
        MeasureBase.proxy(d::Normal{$N,T}) where {T} = affine(paramsof(d), Normal())
        @useproxy Normal{$N,T} where {T}
    end
end

MeasureBase.insupportof(d::Normal, x) = _isfinite_real(x)

MeasureBase.insupportof(d::Normal) = _isfinite_real

@inline MeasureBase.logdensity_def(d::Normal{()}, x) = muladd(x, x, log2π) / (-2);
@inline MeasureBase.basemeasure(::Normal{()}) = LebesgueBase()

@kwstruct Normal(μ)
@kwstruct Normal(σ)
@kwstruct Normal(μ, σ)
@kwstruct Normal(λ)
@kwstruct Normal(μ, λ)

MeasureBase.paramsof(::Type{N}) where {N<:Normal} = ()

# Normal(nt::NamedTuple{N,Tuple{Vararg{AbstractArray}}}) where {N} = MvNormal(nt)

# `@kwalias` defines some alias names, giving users flexibility in the names
# they use. For example, σ² is standard notation for the variance parameter, but
# it's a lot to type. Some users might prefer to just use `var` and have us do
# the conversion (at compile time).
@kwalias Normal [
    mean  => μ
    mu    => μ
    std   => σ
    sigma => σ
    var   => σ²
    ϕ    => σ²
]

# It's often useful to be able to map into the parameter space for a given
# measure. We (currently, at least) do this *independently* per parameter. This
# allows us to do things like, e.g.
#
# julia> transform(asparams(Normal(2,3)))(randn(2))
# (μ = -0.6778046205440658, σ = 3.7357686957861898)
#
# julia> transform(asparams(Normal(μ=-3,logσ=2)))(randn(2))
# (μ = 0.3995295982002209, logσ = -1.3902312393777492)
# 
# Or using types:
# julia> transform(asparams(Normal{(:μ,:σ²)}))(randn(2))
# (μ = -0.4548087051528626, σ² = 11.920775478312793)
#
# And of course, you can apply `Normal` to any one of the above.

# Rather than try to reimplement everything in Distributions, measures can have
# a `distproxy` method. This delegates to the corresponding Distributions.jl
# distribution when needed.
distproxy(d::Normal{()}) = Dists.Normal()

###############################################################################
# Some distributions have a "standard" version that takes no parameters
@kwstruct Normal()

# Instead of setting default values, the `@kwstruct` call above makes a
# parameter-free instance available. The log-density for this is very efficient.

Base.rand(rng::Random.AbstractRNG, ::Type{T}, ::Normal{()}) where {T} = randn(rng, T)
Base.rand(rng::Random.AbstractRNG, ::Type{T}, μ::Normal) where {T} = rand(rng, T, proxy(μ))

###############################################################################
# `μ` and `σ` parameterizations are so common, we have a macro to make them easy
# to build. Note that `μ` and `σ` are *not* always mean and standard deviation,
# but instead should be considered "location" and "scale" parameters,
# respectively. Also, it's valid to have existing parameters here as a starting
# point, in particular a "shape parameter" is very common. See `StudentT` for an
# example of this.
#
# This defines methods for `logdensity` and `Base.rand`. The latter works out
# especially nicely, because it lets us do things like
#    
#     julia> using Symbolics
#     [ Info: Precompiling Symbolics [0c5d862f-8b57-4792-8d23-62f2024744c7]
#    
#     julia> @variables μ σ
#     2-element Vector{Num}:
#      μ
#      σ
#    
#     julia> rand(Normal(μ,σ))
#     μ + 1.2517620265570832σ
#
# @μσ_methods Normal()

###############################################################################
# The `@half` macro takes a symmetric univariate measure and efficiently creates
# a truncated version. 
@half Normal

# A single unnamed parameter for `HalfNormal` should be interpreted as a `σ`
HalfNormal(σ) = HalfNormal((σ = σ,))

###############################################################################
@kwstruct Normal(σ²)
@kwstruct Normal(μ, σ²)

@inline function MeasureBase.logdensity_def(d::Normal{(:σ²,)}, x)
    -0.5 * (x / sqrt(d.σ²))^2
end

@inline function MeasureBase.basemeasure(d::Normal{(:σ²,)})
    ℓ = static(-0.5) * (static(float(log2π)) + log(d.σ²))
    weightedmeasure(ℓ, LebesgueBase())
end

MeasureBase.proxy(d::Normal{(:μ, :σ²)}) = affine((μ = d.μ,), Normal((σ² = d.σ²,)))
@useproxy Normal{(:μ, :σ²)}

###############################################################################
@kwstruct Normal(τ)
@kwstruct Normal(μ, τ)

@inline function MeasureBase.logdensity_def(d::Normal{(:τ,)}, x)
    -0.5 * (x * sqrt(d.τ))^2
end

@inline function MeasureBase.basemeasure(d::Normal{(:τ,)})
    ℓ = static(-0.5) * (static(float(log2π)) - log(d.τ))
    weightedmeasure(ℓ, LebesgueBase())
end

MeasureBase.proxy(d::Normal{(:μ, :τ)}) = affine((μ = d.μ,), Normal((τ = d.τ,)))
@useproxy Normal{(:μ, :τ)}

###############################################################################
@kwstruct Normal(μ, logσ)

@inline function MeasureBase.logdensity_def(d::Normal{(:μ, :logσ)}, x)
    μ = d.μ
    logσ = d.logσ
    -0.5 * ((x - μ) * exp(-logσ))^2
end

function MeasureBase.basemeasure(d::Normal{(:μ, :logσ)})
    ℓ = static(-0.5) * (static(float(log2π)) + static(2.0) * d.logσ)
    weightedmeasure(ℓ, LebesgueBase())
end

Statistics.mean(::Normal{(:σ²,)}) = 0.0
Statistics.std(d::Normal{(:σ²,)}) = sqrt(d.σ²)
Statistics.var(d::Normal{(:σ²,)}) = d.σ²

Statistics.mean(::Normal{(:τ,)}) = 0.0
Statistics.std(d::Normal{(:τ,)}) = inv(sqrt(d.τ))
Statistics.var(d::Normal{(:τ,)}) = inv(d.τ)

Statistics.mean(d::Normal{(:μ, :logσ)}) = d.μ
Statistics.std(d::Normal{(:μ, :logσ)}) = exp(d.logσ)
Statistics.var(d::Normal{(:μ, :logσ)}) = exp(2 * d.logσ)

distproxy(d::Normal{(:σ²,)}) = Dists.Normal(zero(d.σ²), sqrt(d.σ²))
distproxy(d::Normal{(:τ,)}) = Dists.Normal(zero(d.τ), inv(sqrt(d.τ)))
distproxy(d::Normal{(:μ, :logσ)}) = Dists.Normal(d.μ, exp(d.logσ))

Base.rand(rng::Random.AbstractRNG, ::Type{T}, d::Normal{(:σ²,)}) where {T} = sqrt(d.σ²) * randn(rng, T)
Base.rand(rng::Random.AbstractRNG, ::Type{T}, d::Normal{(:τ,)}) where {T} = randn(rng, T) / sqrt(d.τ)
Base.rand(rng::Random.AbstractRNG, ::Type{T}, d::Normal{(:μ, :logσ)}) where {T} = d.μ + exp(d.logσ) * randn(rng, T)

function MeasureBase.logdensity_rel_def(p::Normal, q::Normal, x)
    μp = mean(p)
    σp = std(p)
    μq = mean(q)
    σq = std(q)

    # Result is (((x - μq) / σq)^2 - ((x - μp) / σp)^2 + log(abs(σq / σp))) / 2 

    # We'll write the difference of squares as sqdiff, then divide that by 2 at
    # the end

    if σp === σq
        return (((x - μq) / σp) + ((x - μp) / σp)) * ((μp - μq) / σp) / 2
    else
        zp = (x - μp) / σp
        zq = (x - μq) / σq
        return ((zq + zp) * (zq - zp)) / 2 + (log(abs(σq)) - log(abs(σp)))
    end
end

MeasureBase.preferred_stdmeasure(::Type{<:Normal}) = StdNormal

MeasureBase.transport_to_std(::Type{StdNormal}, d::Normal{()}, x) =
    MeasureBase._nan_outside(d, x, float(x))
MeasureBase.transport_from_std(::Type{StdNormal}, ::Normal{()}, z) = float(z)
MeasureBase.transport_to_std(::Type{StdNormal}, d::Normal, x) =
    MeasureBase._nan_outside(d, x, float((x - mean(d)) / std(d)))
MeasureBase.transport_from_std(::Type{StdNormal}, d::Normal, z) = float(muladd(std(d), z, mean(d)))

MeasureBase.smf(::Normal{()}, x) = Φ(x)
MeasureBase.invsmf(::Normal{()}, p) = Φinv(p)
MeasureBase.csmf(::Normal{()}, x) = MeasureBase.csmf(StdNormal(), x)
MeasureBase.invcsmf(::Normal{()}, p) = MeasureBase.invcsmf(StdNormal(), p)
MeasureBase.logsmf(::Normal{()}, x) = MeasureBase.logsmf(StdNormal(), x)
MeasureBase.logcsmf(::Normal{()}, x) = MeasureBase.logcsmf(StdNormal(), x)
MeasureBase.invlogsmf(::Normal{()}, lp) = MeasureBase.invlogsmf(StdNormal(), lp)
MeasureBase.invlogcsmf(::Normal{()}, lp) = MeasureBase.invlogcsmf(StdNormal(), lp)

MeasureBase.smf(d::Normal{(:σ²,)}, x) = Φ(x / sqrt(d.σ²))
MeasureBase.invsmf(d::Normal{(:σ²,)}, p) = sqrt(d.σ²) * Φinv(p)
MeasureBase.csmf(d::Normal{(:σ²,)}, x) = MeasureBase.csmf(StdNormal(), x / sqrt(d.σ²))
MeasureBase.invcsmf(d::Normal{(:σ²,)}, p) = sqrt(d.σ²) * MeasureBase.invcsmf(StdNormal(), p)
MeasureBase.logsmf(d::Normal{(:σ²,)}, x) = MeasureBase.logsmf(StdNormal(), x / sqrt(d.σ²))
MeasureBase.logcsmf(d::Normal{(:σ²,)}, x) = MeasureBase.logcsmf(StdNormal(), x / sqrt(d.σ²))
MeasureBase.invlogsmf(d::Normal{(:σ²,)}, lp) = sqrt(d.σ²) * MeasureBase.invlogsmf(StdNormal(), lp)
MeasureBase.invlogcsmf(d::Normal{(:σ²,)}, lp) = sqrt(d.σ²) * MeasureBase.invlogcsmf(StdNormal(), lp)

MeasureBase.smf(d::Normal{(:τ,)}, x) = Φ(x * sqrt(d.τ))
MeasureBase.invsmf(d::Normal{(:τ,)}, p) = Φinv(p) / sqrt(d.τ)
MeasureBase.csmf(d::Normal{(:τ,)}, x) = MeasureBase.csmf(StdNormal(), x * sqrt(d.τ))
MeasureBase.invcsmf(d::Normal{(:τ,)}, p) = MeasureBase.invcsmf(StdNormal(), p) / sqrt(d.τ)
MeasureBase.logsmf(d::Normal{(:τ,)}, x) = MeasureBase.logsmf(StdNormal(), x * sqrt(d.τ))
MeasureBase.logcsmf(d::Normal{(:τ,)}, x) = MeasureBase.logcsmf(StdNormal(), x * sqrt(d.τ))
MeasureBase.invlogsmf(d::Normal{(:τ,)}, lp) = MeasureBase.invlogsmf(StdNormal(), lp) / sqrt(d.τ)
MeasureBase.invlogcsmf(d::Normal{(:τ,)}, lp) = MeasureBase.invlogcsmf(StdNormal(), lp) / sqrt(d.τ)

MeasureBase.smf(d::Normal{(:μ, :logσ)}, x) = Φ((x - d.μ) * exp(-d.logσ))
MeasureBase.invsmf(d::Normal{(:μ, :logσ)}, p) = muladd(exp(d.logσ), Φinv(p), d.μ)
MeasureBase.csmf(d::Normal{(:μ, :logσ)}, x) =
    MeasureBase.csmf(StdNormal(), (x - d.μ) * exp(-d.logσ))
MeasureBase.invcsmf(d::Normal{(:μ, :logσ)}, p) =
    muladd(exp(d.logσ), MeasureBase.invcsmf(StdNormal(), p), d.μ)
MeasureBase.logsmf(d::Normal{(:μ, :logσ)}, x) =
    MeasureBase.logsmf(StdNormal(), (x - d.μ) * exp(-d.logσ))
MeasureBase.logcsmf(d::Normal{(:μ, :logσ)}, x) =
    MeasureBase.logcsmf(StdNormal(), (x - d.μ) * exp(-d.logσ))
MeasureBase.invlogsmf(d::Normal{(:μ, :logσ)}, lp) =
    muladd(exp(d.logσ), MeasureBase.invlogsmf(StdNormal(), lp), d.μ)
MeasureBase.invlogcsmf(d::Normal{(:μ, :logσ)}, lp) =
    muladd(exp(d.logσ), MeasureBase.invlogcsmf(StdNormal(), lp), d.μ)
