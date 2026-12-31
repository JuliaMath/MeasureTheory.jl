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
valid_params(d::SkewNormal{(:α,)}) = _isfinite_real(d.α)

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
    valid_params(d) && !isnan(x) || return ntuple(_ -> _numtype(d, x)(NaN), 2)
    # -X has the slant -α
    x ≤ zero(x) || return reverse(logtails(SkewNormal((α = -float(d.α),)), -x))
    lF = _skewnormal_logcdf(x, d.α)
    return (lF, log1mexp(lF))
end
@inline fromtails(d::SkewNormal{(:α,)}, p, q) = fromlogit(d, log(p) - log(q))
@inline fromlogit(d::SkewNormal{(:α,)}, l) =
    valid_params(d) ? solve_logit(d, l, fromtails_normal(d, l)) : _numtype(d, l)(NaN)
# The quantile of a normal distribution with the same mean and variance
@inline function fromtails_normal(d::SkewNormal{(:α,)}, l)
    m, _, s = standard_moments(d)
    return m + s * stdconvert(StdNormal, StdLogistic, l)
end

_owens_t_unit(h, a) = _owens_t_unit(float.(promote(h, a))...)
function _owens_t_unit(h::T, a::T) where {T}
    (iszero(a) || isinf(h)) && return zero(T)
    f(u) = (op = 1 + (a * u)^2; exp(-h^2 / 2 * op) / op)
    return _integral_0_1(f, T) * a / T(2 * π)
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
    inv_rt2_h = a / (sqrt(T(2)) * h_rt)
    function integrand(u)
        rad = sqrt(ch2 + 2 * W * u^2)
        return exp(-W * u^2) * SpecialFunctions.erfcx(inv_rt2_h * rad) * (2 * W * u) / (h_rt * rad)
    end
    # With two intervals, the error is below 1e-15
    m = T(0.35)
    acc = m * _integral_0_1(u -> integrand(m * u), T) + (1 - m) * _integral_0_1(u -> integrand(m + (1 - m) * u), T)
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
