# Azzalini's SkewNormal distribution

export SkewNormal

@parameterized SkewNormal(μ, σ, α) <: ScalarFamily

@doc """
    SkewNormal()
    SkewNormal(α)
    SkewNormal(μ, σ, α)
    SkewNormal(; kwargs...)

Azzalini's skew-normal distribution on `ℝ` with location `μ` (default `0`),
scale `σ > 0` (or inverse-scale `λ = 1/σ > 0`, default `1`), and slant / shape
`α ∈ ℝ` (default `0`, recovering `Normal(μ, σ)`), with density
`(2 / σ) * ϕ((x - μ) / σ) * Φ(α * (x - μ) / σ)`.

Keyword aliases: `location` / `mu` → `μ`, `scale` / `sigma` → `σ`, `rate` → `λ`,
`slant` / `alpha` → `α`.
""" SkewNormal

@kwstruct SkewNormal()
@kwstruct SkewNormal(α)
@kwstruct SkewNormal(μ, α)
@kwstruct SkewNormal(σ, α)
@kwstruct SkewNormal(λ, α)
@kwstruct SkewNormal(μ, σ, α)
@kwstruct SkewNormal(μ, λ, α)

SkewNormal(α) = SkewNormal((α = α,))

@kwalias SkewNormal [
    location => μ
    mu       => μ
    scale    => σ
    sigma    => σ
    rate     => λ
    slant    => α
    alpha    => α
]

MeasureBase.insupportof(::SkewNormal, x) = _isfinite_real(x)
MeasureBase.insupportof(::SkewNormal) = _isfinite_real
MeasureBase.preferred_stdmeasure(::Type{<:SkewNormal}) = StdLogistic

const AffineSkewNormal = Union{
    SkewNormal{(:μ, :α)},
    SkewNormal{(:σ, :α)},
    SkewNormal{(:λ, :α)},
    SkewNormal{(:μ, :σ, :α)},
    SkewNormal{(:μ, :λ, :α)},
}
MeasureBase.proxy(::SkewNormal{()}) = Normal()
MeasureBase.proxy(d::AffineSkewNormal) =
    affine(Base.structdiff(paramsof(d), NamedTuple{(:α,)}), SkewNormal((α = d.α,)))
@delegate Union{SkewNormal{()},AffineSkewNormal}

@inline _skewnormal_params(d::SkewNormal) = map(_numtype(d), (locationof(d), scalevalue(scaleof(d)), d.α))
@inline _skewnormal_params(::SkewNormal{()}) = (0.0, 1.0, 0.0)

MeasureBase.massof(::SkewNormal{(:α,)}) = static(1.0)
valid_params(d::SkewNormal{(:α,)}) = d.α isa Real && !isnan(d.α)

# The log-density without its constant, log(2 / √(2π))
MeasureBase.basemeasure(::SkewNormal{(:α,)}) =
    weightedmeasure(static(float(logtwo) - float(log2π) / 2), LebesgueBase())
@inline function MeasureBase.logdensity_def(d::SkewNormal{(:α,)}, x)
    _x = float(_finite(x))
    return _probit_logp(d.α * _x) - _x^2 / 2
end

# δ = α / √(1 + α²), and √(1 - δ²)
@inline function _skewnormal_direction(α_)
    α = float(α_)
    isinf(α) && return (copysign(one(α), α), zero(α))
    h = hypot(one(α), α)
    return (α / h, inv(h))
end

# X = δ |Z₁| + √(1 - δ²) Z₂
function MeasureBase.rand_impl(ctx::GenContext, d::SkewNormal{(:α,)})
    T = get_precision(ctx)
    rng = get_rng(ctx)
    _check_params(d)
    δ, δ⊥ = _skewnormal_direction(d.α)
    return _convert_realtype(T, δ * abs(randn(rng, T)) + δ⊥ * randn(rng, T))
end

function standard_moments(d::SkewNormal)
    δ, _ = _skewnormal_direction(d.α)
    m = δ * sqrt(oftype(δ, 2 * invπ))
    v = 1 - m^2
    return (m, v, sqrt(v))
end
standard_moments(::SkewNormal{()}) = standard_moments(Normal())

cdfrule(::SkewNormal{(:α,)}) = FromTails()
@inline tails(d::SkewNormal{(:α,)}, x) = map(exp, logtails(d, x))
@inline function logtails(d::SkewNormal{(:α,)}, x)
    # -X has the slant -α
    x ≤ zero(x) || return reverse(logtails(SkewNormal((α = -d.α,)), -x))
    lF = _skewnormal_logcdf(x, d.α)
    return (lF, log1mexp(lF))
end
@inline fromtails(d::SkewNormal{(:α,)}, p, q) = fromlogit(d, log(p) - log(q))
@inline fromlogit(d::SkewNormal{(:α,)}, l) = solve_logit(d, l, fromtails_normal(d, l))
# The quantile of a normal distribution with the same mean and variance
@inline function fromtails_normal(d::SkewNormal{(:α,)}, l)
    m, _, s = standard_moments(d)
    return m + s * stdconvert(StdNormal, StdLogistic, l)
end

# Pure-Julia 16-point Gauss–Legendre nodes & weights on [0, 1]
const _OWEN_GL16_U = (
    0.0052995325041750336,
    0.027712488463383712,
    0.06718439880608413,
    0.12229779582249849,
    0.19106187779867812,
    0.2709916111713863,
    0.35919822461037054,
    0.45249374508118127,
    0.5475062549188187,
    0.6408017753896295,
    0.7290083888286137,
    0.8089381222013219,
    0.8777022041775015,
    0.9328156011939159,
    0.9722875115366163,
    0.994700467495825,
)

const _OWEN_GL16_W = (
    0.013576229705877047,
    0.031126761969323946,
    0.04757925584124639,
    0.062314485627766936,
    0.07479799440828837,
    0.08457825969750127,
    0.09130170752246179,
    0.09472530522753425,
    0.09472530522753425,
    0.09130170752246179,
    0.08457825969750127,
    0.07479799440828837,
    0.062314485627766936,
    0.04757925584124639,
    0.031126761969323946,
    0.013576229705877047,
)

function _owens_t_unit(h, a)
    T = float(promote_type(typeof(h), typeof(a)))
    iszero(a) && return zero(T)
    isinf(h) && return zero(T)
    h2 = T(h)^2 / 2
    acc = zero(T)
    @inbounds for i in 1:16
        t = T(a) * T(_OWEN_GL16_U[i])
        op = one(T) + t^2
        acc += T(_OWEN_GL16_W[i]) * exp(-h2 * op) / op
    end
    return acc * T(a) / T(2 * π)
end

function _owens_t(h, a)
    T = float(promote_type(typeof(h), typeof(a)))
    iszero(a) && return zero(T)
    sa = a < zero(a) ? -one(T) : one(T)
    aa = abs(T(a))
    ah = abs(T(h))
    iszero(ah) && return sa * atan(aa) / T(2 * π)
    if _primal_val(aa) <= 1.0
        return sa * _owens_t_unit(ah, aa)
    elseif isinf(aa)
        return sa * T(0.5) * Φ(-ah)
    else
        p = T(Φ(-ah))
        q = T(Φ(-aa * ah))
        sym = T(0.5) * (p * (one(T) - q) + q * (one(T) - p))
        return sa * (sym - _owens_t_unit(aa * ah, inv(aa)))
    end
end

# Subtraction-free positive quadrature for log F(z; a) when z < 0, a > 0, sqrt(1 + a^2)*|z| > 1.5
function _skewnormal_logcdf_neg_pos(z::T, a::T) where {T}
    h = -z
    h_rt = hypot(one(T), a)
    ch2 = (h_rt * h)^2
    W = T(42.0)
    acc = zero(T)
    inv_rt2_h = a / (sqrt(T(2)) * h_rt)
    # 2-panel 16-point Gauss-Legendre on [0, 0.35] and [0.35, 1.0] resolves exp(-W*u^2) to < 1e-15!
    for (u0, du) in ((zero(T), T(0.35)), (T(0.35), T(0.65)))
        @inbounds for i in 1:16
            u = muladd(du, T(_OWEN_GL16_U[i]), u0)
            two_w = 2 * W * u^2
            rad = sqrt(ch2 + two_w)
            arg = inv_rt2_h * rad
            integrand = exp(-W * u^2) * SpecialFunctions.erfcx(arg) * (2 * W * u) / (h_rt * rad)
            acc += du * T(_OWEN_GL16_W[i]) * integrand
        end
    end
    return -ch2 / 2 - T(log2π) / 2 + log(acc)
end

# The log of the CDF for x ≤ 0
function _skewnormal_logcdf(x_, α_)
    x, α = promote(float(x_), float(α_))
    T = typeof(x)
    iszero(α) && return _probit_logp(x)
    if α < zero(α)
        # F(x; α) = 2Φ(x) - F(x; |α|), where F(x; |α|) ≤ Φ(x)
        lΦ = _probit_logp(x)
        isinf(lΦ) && return lΦ
        return lΦ + log(2 - exp(min(zero(T), _skewnormal_logcdf(x, -α) - lΦ)))
    end
    hypot(one(α), α) * -x > 1.5 && return _skewnormal_logcdf_neg_pos(x, α)
    return log(Φ(x) - 2 * _owens_t(x, α))
end
