
# Laplace distribution

export Laplace, HalfLaplace

@parameterized Laplace(μ, σ) <: ScalarFamily

@doc """
    Laplace()
    Laplace(μ, σ)
    Laplace(; kwargs...)

Laplace (double-exponential) distribution on `ℝ` with standard density
`exp(-|x|) / 2` (`Laplace()`) and optional affine parameterizations `(μ,)`,
`(σ,)`, `(μ, σ)`, `(λ,)`, or `(μ, λ)`, where `σ > 0` is the scale parameter
(`exp(-|x - μ| / σ) / (2σ)`, so `Var(X) = 2σ²`) and `λ = 1/σ > 0` is the rate.
""" Laplace

@kwstruct Laplace()
@kwstruct Laplace(μ)
@kwstruct Laplace(σ)
@kwstruct Laplace(μ, σ)
@kwstruct Laplace(λ)
@kwstruct Laplace(μ, λ)

MeasureBase.preferred_stdmeasure(::Type{<:Laplace}) = StdLogistic

const AffineLaplace = Union{(Laplace{N} for N in AFFINEPARS)...}
MeasureBase.proxy(d::AffineLaplace) = affine(paramsof(d), Laplace())
@delegate AffineLaplace

MeasureBase.massof(::Laplace{()}) = static(1.0)
MeasureBase.insupportof(::Laplace{()}, x) = _isfinite_real(x)
MeasureBase._symmetric_about_zero(::Laplace{()}) = True()
MeasureBase.basemeasure(::Laplace{()}) = weightedmeasure(static(-float(logtwo)), LebesgueBase())
@inline MeasureBase.logdensity_def(::Laplace{()}, x) = -abs(float(x))

function MeasureBase.rand_impl(ctx::GenContext, ::Laplace{()})
    T = get_precision(ctx)
    rng = get_rng(ctx)
    positive = rand(rng, Bool)
    a = randexp(rng, T)
    return positive ? a : -a
end

standard_moments(::Laplace) = (0, 2, sqrt(2))
standard_folded_mean(::Laplace) = 1

cdfrule(::Laplace{()}) = Folded()
# The smaller one of the two is accurate, so the other one is too
@inline function foldedtails(::Laplace{()}, a)
    a > oftype(a, logtwo) && return (Q = exp(-a); (one(Q) - Q, Q))
    P = -expm1(-a)
    return (P, one(P) - P)
end
@inline foldedlogtail(::Laplace{()}, a, Q) = -a
@inline fromfolded(::Laplace{()}, P, Q) = P < Q ? -log1p(-P) : -log(Q)
# These need only one of the tails, also close to the median
@inline _upto(::Laplace{()}, x) = x < zero(x) ? exp(x) / 2 : one(x) - exp(-x) / 2
@inline _from_both(::Laplace{()}, p, q) = p < q ? log(2 * p) : -log(2 * q)

@half Laplace
HalfLaplace(σ) = HalfLaplace((σ = σ,))

@doc """
    HalfLaplace()
    HalfLaplace(σ)
    HalfLaplace(; kwargs...)

Half-Laplace distribution on `[0, ∞)` constructed as `Half(Laplace(...))`
(equivalent to an [`Exponential`](@ref) distribution with scale `σ` or rate `λ`).
""" HalfLaplace
