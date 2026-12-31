# Normal distribution

export Normal, HalfNormal

@parameterized Normal(μ, σ) <: ScalarFamily

@doc """
    Normal()
    Normal(μ, σ)
    Normal(; kwargs...)

Univariate normal (Gaussian) distribution on `ℝ` supporting parameter-free
standard normal `Normal()` as well as multiple location/scale/variance/precision
parameterizations:

- `Normal()`: standard normal (`μ = 0, σ = 1`)
- `(μ, σ)`, `(μ,)`, `(σ,)`: location `μ` and standard deviation `σ > 0`
- `(μ, λ)`, `(λ,)`: location `μ` and precision factor `λ = 1/σ > 0`
- `(μ, σ²)`, `(σ²,)`: location `μ` and variance `σ² > 0`
- `(μ, τ)`, `(τ,)`: location `μ` and precision `τ = 1/σ² > 0`
- `(μ, logσ)`: location `μ` and log standard deviation `logσ ∈ ℝ`

Keyword aliases: `mean` / `mu` → `μ`, `std` / `sigma` → `σ`, `var` / `ϕ` → `σ²`.
""" Normal

# A parameter-free normal has a faster density than one with default parameters
@kwstruct Normal()
@kwstruct Normal(μ)
@kwstruct Normal(σ)
@kwstruct Normal(μ, σ)
@kwstruct Normal(λ)
@kwstruct Normal(μ, λ)
@kwstruct Normal(σ²)
@kwstruct Normal(μ, σ²)
@kwstruct Normal(τ)
@kwstruct Normal(μ, τ)
@kwstruct Normal(μ, logσ)

# Aliases for names that are hard to type, or common elsewhere. They're converted at compile time.
@kwalias Normal [
    mean  => μ
    mu    => μ
    std   => σ
    sigma => σ
    var   => σ²
    ϕ    => σ²
]

MeasureBase.paramsof(::Type{N}) where {N<:Normal} = ()

MeasureBase.massof(::Normal) = static(1.0)
MeasureBase.insupportof(::Normal, x) = _isfinite_real(x)
MeasureBase.insupportof(::Normal) = _isfinite_real
MeasureBase._symmetric_about_zero(::Union{Normal{()},Normal{(:σ²,)},Normal{(:τ,)}}) = True()
MeasureBase._symmetric_about_zero(d::Normal) = static(iszero(d.μ))
valid_params(d::Normal) = _isfinite_real(locationof(d)) && valid_scale(scaleof(d))

const AffineNormal = Union{(Normal{N} for N in AFFINEPARS)...}
MeasureBase.proxy(d::AffineNormal) = affine(paramsof(d), Normal())
@delegate AffineNormal

@inline MeasureBase.basemeasure(d::Normal) = weightedmeasure(-logscale(scaleof(d)), LebesgueBase())
MeasureBase.basemeasure(::Normal{()}) = LebesgueBase()

@inline function MeasureBase.logdensity_def(d::Normal, x)
    z = tosource(d, x)
    return muladd(z, z, log2π) / (-2)
end

standard_moments(::Normal) = (0, 1, 1)
standard_folded_mean(::Normal) = sqrt(2 / π)

function MeasureBase.logdensity_rel_def(p::Normal, q::Normal, x)
    μp = locationof(p)
    σp = std(p)
    μq = locationof(q)
    σq = std(q)

    # The result is (((x - μq) / σq)^2 - ((x - μp) / σp)^2) / 2 + log(abs(σq / σp)). The difference of squares is written
    # as a product, to avoid cancellation.
    zp = _centered(x, μp) / σp
    zq = _centered(x, μq) / σq
    if σp === σq
        return (zq + zp) * (_centered(μp, μq) / σp) / 2
    else
        return ((zq + zp) * (zq - zp)) / 2 + (log(abs(σq)) - log(abs(σp)))
    end
end

MeasureBase.preferred_stdmeasure(::Type{<:Normal}) = StdNormal
cdfrule(::Normal) = ImageOf(StdNormal())
@inline _source_input(::Normal, x::Integer) = x
@inline tosource(d::Normal, x) = unscaled(scaleof(d), _centered(x, locationof(d)))
@inline fromsource(d::Normal, z) = locationof(d) + scaled(scaleof(d), z)

@half Normal

# A single unnamed parameter for `HalfNormal` should be interpreted as a `σ`
HalfNormal(σ) = HalfNormal((σ = σ,))

@doc """
    HalfNormal()
    HalfNormal(σ)
    HalfNormal(; kwargs...)

Half-normal distribution on `[0, ∞)` constructed as `Half(Normal(...))`, folding
a zero-centered [`Normal`](@ref) onto non-negative reals
(`weightedmeasure(log(2), restrict(≥(0), Normal(...)))`).
""" HalfNormal
