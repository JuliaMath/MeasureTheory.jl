# GeneralizedNormal (Subbotin / Exponential Power) distribution

export GeneralizedNormal, HalfGeneralizedNormal

@parameterized GeneralizedNormal(μ, σ, β) <: ScalarFamily

@doc """
    GeneralizedNormal(β)
    GeneralizedNormal(μ, σ, β)
    GeneralizedNormal(; kwargs...)

Symmetric generalized normal (Subbotin / exponential power) distribution on `ℝ`
with power shape `β > 0`, optional location `μ`, and scale `σ > 0` (or inverse
scale `λ = 1/σ > 0`), having density `β / (2 σ Γ(1/β)) * exp(-(|x - μ| / σ)^β)`.

Recovers `Laplace(μ, σ)` at `β = 1` and `Normal(μ, σ / √2)` at `β = 2`.
Keyword aliases: `location` / `mean` / `mu` → `μ`, `scale` / `sigma` → `σ`,
`rate` → `λ`, `shape` / `beta` → `β`.
""" GeneralizedNormal

@kwstruct GeneralizedNormal(β)
@kwstruct GeneralizedNormal(β, μ)
@kwstruct GeneralizedNormal(β, σ)
@kwstruct GeneralizedNormal(β, λ)
@kwstruct GeneralizedNormal(μ, σ, β)
@kwstruct GeneralizedNormal(μ, λ, β)

GeneralizedNormal(β) = GeneralizedNormal((β = β,))

@kwalias GeneralizedNormal [
    location => μ
    mean     => μ
    mu       => μ
    scale    => σ
    sigma    => σ
    rate     => λ
    shape    => β
    beta     => β
]

MeasureBase.preferred_stdmeasure(::Type{<:GeneralizedNormal}) = StdLogistic

const AffineGeneralizedNormal = Union{
    GeneralizedNormal{(:β, :μ)},
    GeneralizedNormal{(:β, :σ)},
    GeneralizedNormal{(:β, :λ)},
    GeneralizedNormal{(:μ, :σ, :β)},
    GeneralizedNormal{(:μ, :λ, :β)},
}
MeasureBase.proxy(d::AffineGeneralizedNormal) =
    affine(Base.structdiff(paramsof(d), NamedTuple{(:β,)}), GeneralizedNormal((β = d.β,)))
@delegate AffineGeneralizedNormal

MeasureBase.massof(::GeneralizedNormal{(:β,)}) = static(1.0)
MeasureBase.insupportof(::GeneralizedNormal, x) = _isfinite_real(x)
MeasureBase.insupportof(::GeneralizedNormal) = _isfinite_real
MeasureBase._symmetric_about_zero(::GeneralizedNormal{(:β,)}) = True()
valid_params(d::GeneralizedNormal{(:β,)}) = _ispos_real(d.β)

@inline function MeasureBase.basemeasure(d::GeneralizedNormal{(:β,)})
    lognorm = loggamma(1 + inv(d.β))
    return weightedmeasure(-lognorm - oftype(lognorm, logtwo), LebesgueBase())
end

@inline function MeasureBase.logdensity_def(d::GeneralizedNormal{(:β,)}, x::Real)
    T = float(promote_type(typeof(d.β), typeof(x)))
    (isnan(x) || isinf(x)) && return oftype(zero(T), -Inf)
    if _primal_iszero(x)
        !_is_ad_dual(x) && return zero(T)
        # Avoid Dual ^ Dual `0.0 * log(0.0) = NaN` in ∂/∂β when differentiating jointly at x = 0
        _is_ad_dual(d.β) && return convert(T, -(abs(x)^_primal_val(d.β)))
    end
    return -(abs(T(x))^d.β)
end
@inline MeasureBase.logdensity_def(d::GeneralizedNormal{(:β,)}, x) = -(abs(x)^d.β)

function MeasureBase.rand_impl(ctx::GenContext, d::GeneralizedNormal{(:β,)})
    _check_params(d)
    rng, k = get_rng(ctx), inv(d.β)
    # `|x|^β` is `Gamma(k)`, which is `Gamma(1 + k)` times a uniform number to the power `1 / k`. That one can underflow, but
    # here it's taken to the power `k` anyway.
    x = (2 * rand(rng) - 1) * _rand_gamma(rng, Float64, 1 + k)^k
    return _between_support_ends(d, convert(get_precision(ctx), x))
end

function standard_moments(d::GeneralizedNormal)
    t = inv(float(d.β))
    logvar = loggamma(3 * t) - loggamma(t)
    return (zero(t), exp(logvar), exp(logvar / 2))
end
standard_folded_mean(d::GeneralizedNormal) = (t = inv(float(d.β)); exp(loggamma(2 * t) - loggamma(t)))

# |X|^β has a Gamma(1 / β) distribution
cdfrule(::GeneralizedNormal{(:β,)}) = Folded()

# Where |x|^β is negligible or underflows, the density is flat
@inline function foldedtails(d::GeneralizedNormal{(:β,)}, a)
    z = a^d.β
    _is_flat(z) || return tails(Gamma(inv(d.β)), z)
    P = a / SpecialFunctions.gamma(1 + inv(d.β))
    return (P, one(P) - P)
end
@inline foldedlogtail(d::GeneralizedNormal{(:β,)}, a, Q) =
    _is_lost(Q) ? last(logtails(Gamma(inv(d.β)), a^d.β)) : log(Q)
@inline function fromfolded(d::GeneralizedNormal{(:β,)}, P, Q)
    z = fromtails(Gamma(inv(d.β)), P, Q)
    return _is_flat(z) ? P * SpecialFunctions.gamma(1 + inv(d.β)) : z^inv(d.β)
end

@half GeneralizedNormal
HalfGeneralizedNormal(β, σ) = HalfGeneralizedNormal((β = β, σ = σ))

@doc """
    HalfGeneralizedNormal(β)
    HalfGeneralizedNormal(β, σ)
    HalfGeneralizedNormal(; kwargs...)

Half-generalized-normal distribution on `[0, ∞)` constructed as
`Half(GeneralizedNormal(...))`.
""" HalfGeneralizedNormal
