
# Cauchy distribution

export Cauchy, HalfCauchy

@parameterized Cauchy(μ, σ) <: ScalarFamily

@doc """
    Cauchy()
    Cauchy(μ, σ)
    Cauchy(; kwargs...)

Cauchy distribution on `ℝ` with standard density `1 / (π (1 + x²))` and optional
affine parameterizations `(μ,)`, `(σ,)`, `(μ, σ)`, `(λ,)`, or `(μ, λ)`.
""" Cauchy

@kwstruct Cauchy()
@kwstruct Cauchy(μ)
@kwstruct Cauchy(σ)
@kwstruct Cauchy(μ, σ)
@kwstruct Cauchy(λ)
@kwstruct Cauchy(μ, λ)

MeasureBase.preferred_stdmeasure(::Type{<:Cauchy}) = StdLogistic

const AffineCauchy = Union{(Cauchy{N} for N in AFFINEPARS)...}
MeasureBase.proxy(d::AffineCauchy) = affine(paramsof(d), Cauchy())
@delegate AffineCauchy

MeasureBase.massof(::Cauchy{()}) = static(1.0)
MeasureBase.insupportof(::Cauchy{()}, x) = _isfinite_real(x)
MeasureBase._symmetric_about_zero(::Cauchy{()}) = True()
MeasureBase.basemeasure(::Cauchy{()}) = weightedmeasure(static(-float(logπ)), LebesgueBase())
@inline MeasureBase.logdensity_def(::Cauchy{()}, x) = -_log1p_square(float(x))

function MeasureBase.rand_impl(ctx::GenContext, ::Cauchy{()})
    z, w = randn(ctx), randn(ctx)
    return ifelse(iszero(w), w, z / w)
end

standard_moments(::Cauchy) = (NaN, NaN, NaN)
standard_folded_mean(::Cauchy) = Inf

cdfrule(::Cauchy{()}) = Folded()
# The smaller one of the two is accurate, so the other one is too
@inline function foldedtails(::Cauchy{()}, a)
    a > one(a) && return (Q = 2 * (invπ * atan(inv(a))); (one(Q) - Q, Q))
    P = 2 * (invπ * atan(a))
    return (P, one(P) - P)
end
@inline fromfolded(::Cauchy{()}, P, Q) = P < Q ? tan(oftype(P, π) * P / 2) : inv(tan(oftype(Q, π) * Q / 2))

@half Cauchy

HalfCauchy(σ) = HalfCauchy(σ = σ)

@doc """
    HalfCauchy()
    HalfCauchy(σ)
    HalfCauchy(; kwargs...)

Half-Cauchy distribution on `[0, ∞)` constructed as `Half(Cauchy(...))`, commonly
used as a weakly informative prior for scale parameters.
""" HalfCauchy

MeasureBase.testvalue(::Type{T}, ::Half{<:Cauchy}) where {T} = one(T)
