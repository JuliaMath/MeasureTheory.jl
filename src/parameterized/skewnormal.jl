# Azzalini's SkewNormal distribution

export SkewNormal

@parameterized SkewNormal(μ, σ, α)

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

MeasureBase.mspace_flatsize(::Type{<:SkewNormal}) = ()
MeasureBase.mspace_elsize(::SkewNormal) = ()
MeasureBase.massof(::SkewNormal) = static(1.0)
MeasureBase.insupportof(::SkewNormal, x) = _isfinite_real(x)
MeasureBase.insupportof(::SkewNormal) = _isfinite_real

@inline MeasureBase.basemeasure(::SkewNormal{()}) = LebesgueBase()
@inline MeasureBase.logdensity_def(::SkewNormal{()}, x) = muladd(x, x, log2π) / (-2)
Base.rand(rng::AbstractRNG, ::Type{T}, ::SkewNormal{()}) where {T} = randn(rng, T)

@inline MeasureBase.basemeasure(::SkewNormal{(:α,)}) =
    weightedmeasure(static(float(logtwo) - float(log2π) / 2), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::SkewNormal{(:α,)}, x::Real)
    fx = float(x)
    isfinite(fx) || return oftype(d.α * fx, -Inf)
    return -0.5 * abs2(fx) + _probit_logp(d.α * fx)
end
@inline MeasureBase.logdensity_def(d::SkewNormal{(:α,)}, x) =
    -0.5 * x^2 + _probit_logp(d.α * x)

function Base.rand(rng::AbstractRNG, ::Type{T}, d::SkewNormal{(:α,)}) where {T}
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return zero(FT)
    α = float(d.α)
    h = hypot(one(α), α)
    δ = isinf(α) ? copysign(one(α), α) : α / h
    s_orth = isinf(α) ? zero(α) : inv(h)
    u0 = abs(randn(rng, FT))
    u1 = randn(rng, FT)
    return convert(FT, δ * u0 + s_orth * u1)
end

MeasureBase.proxy(d::SkewNormal{(:μ, :α)}) =
    affine((μ = d.μ,), SkewNormal((α = d.α,)))
@useproxy SkewNormal{(:μ, :α)}

MeasureBase.proxy(d::SkewNormal{(:σ, :α)}) =
    affine((σ = d.σ,), SkewNormal((α = d.α,)))
@useproxy SkewNormal{(:σ, :α)}

MeasureBase.proxy(d::SkewNormal{(:λ, :α)}) =
    affine((λ = d.λ,), SkewNormal((α = d.α,)))
@useproxy SkewNormal{(:λ, :α)}

MeasureBase.proxy(d::SkewNormal{(:μ, :σ, :α)}) =
    affine((μ = d.μ, σ = d.σ), SkewNormal((α = d.α,)))
@useproxy SkewNormal{(:μ, :σ, :α)}

MeasureBase.proxy(d::SkewNormal{(:μ, :λ, :α)}) =
    affine((μ = d.μ, λ = d.λ), SkewNormal((α = d.α,)))
@useproxy SkewNormal{(:μ, :λ, :α)}

Base.rand(rng::AbstractRNG, ::Type{T}, d::SkewNormal) where {T} = rand(rng, T, proxy(d))

@inline _skewnormal_params(::SkewNormal{()}) = (0.0, 1.0, 0.0)
@inline _skewnormal_params(d::SkewNormal{(:α,)}) = (zero(float(d.α)), one(float(d.α)), d.α)
@inline _skewnormal_params(d::SkewNormal{(:μ, :α)}) = (d.μ, one(float(promote_type(typeof(d.μ), typeof(d.α)))), d.α)
@inline _skewnormal_params(d::SkewNormal{(:σ, :α)}) = (zero(float(promote_type(typeof(d.σ), typeof(d.α)))), d.σ, d.α)
@inline _skewnormal_params(d::SkewNormal{(:λ, :α)}) = (zero(float(promote_type(typeof(d.λ), typeof(d.α)))), inv(d.λ), d.α)
@inline _skewnormal_params(d::SkewNormal{(:μ, :σ, :α)}) = (d.μ, d.σ, d.α)
@inline _skewnormal_params(d::SkewNormal{(:μ, :λ, :α)}) = (d.μ, inv(d.λ), d.α)

function Statistics.mean(d::SkewNormal)
    (μ, σ, α0) = _skewnormal_params(d)
    α = float(α0)
    δ = isinf(α) ? copysign(one(α), α) : α / hypot(one(α), α)
    return μ + σ * δ * sqrt(2 / π)
end

function Statistics.var(d::SkewNormal)
    (_, σ, α0) = _skewnormal_params(d)
    α = float(α0)
    δ2 = isinf(α) ? one(α) : (α / hypot(one(α), α))^2
    return σ^2 * (one(δ2) - 2 * δ2 / π)
end
Statistics.std(d::SkewNormal) = sqrt(var(d))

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

function _skewnormal_logcdf_std(z, α)
    T = float(promote_type(typeof(z), typeof(α)))
    R = float(typeof(_primal_val(zero(T))))
    isnan(z) && return T(NaN)
    z == -Inf && return oftype(zero(T), -Inf)
    z == Inf && return zero(T)
    fz, fα = T(z), T(α)
    iszero(fα) && return convert(T, _probit_logp(fz))
    if _primal_val(fz) <= 0.0
        if _primal_val(fα) > 0.0
            if hypot(1.0, Float64(_primal_val(fα))) * abs(Float64(_primal_val(fz))) <= 1.5
                val = clamp(T(Φ(fz)) - 2 * _owens_t(fz, fα), T(floatmin(R)), one(T))
                return convert(T, log(val))
            else
                return convert(T, _skewnormal_logcdf_neg_pos(fz, fα))
            end
        else
            # α < 0, z <= 0: F(z; α) = 2*Φ(z) - F(z; |α|) ∈ [Φ(z), 2*Φ(z)] (<= 1 bit subtraction!)
            lp_norm = T(_probit_logp(fz))
            isinf(_primal_val(lp_norm)) && return lp_norm
            lp_pos = _skewnormal_logcdf_std(fz, -fα)
            ratio = exp(min(zero(T), lp_pos - lp_norm))
            return convert(T, lp_norm + log(max(one(T), 2 * one(T) - ratio)))
        end
    else
        lcc = _skewnormal_logcdf_std(-fz, -fα)
        return convert(T, LogExpFunctions.log1mexp(min(lcc, -T(floatmin(R)))))
    end
end

_skewnormal_logccdf_std(z, α) = _skewnormal_logcdf_std(-z, -α)

function _skewnormal_cdf_std(z, α)
    T = float(promote_type(typeof(z), typeof(α)))
    isnan(z) && return T(NaN)
    z == -Inf && return zero(T)
    z == Inf && return one(T)
    return clamp(convert(T, exp(_skewnormal_logcdf_std(z, α))), zero(T), one(T))
end

_skewnormal_ccdf_std(z, α) = _skewnormal_cdf_std(-z, -α)

function _skewnormal_inv_logit_std(l, α)
    T = float(promote_type(typeof(l), typeof(α)))
    lp_val = Float64(_primal_val(l))
    αp = Float64(_primal_val(α))
    (isnan(lp_val) || isnan(αp)) && return T(NaN)
    if isinf(lp_val)
        return lp_val < 0.0 ? T(-Inf) : T(Inf)
    end
    # Symmetrize to lower half l <= 0 using F(-z; -α) = 1 - F(z; α) <=> logit_F(-z; -α) = -logit_F(z; α)
    if lp_val > 0.0
        return -_skewnormal_inv_logit_std(-T(l), -T(α))
    end
    # Target log-CDF lp_target = -log1pexp(-lp_val) <= -log(2)
    lp_target = -LogExpFunctions.log1pexp(-lp_val)
    h = hypot(1.0, αp)
    δ = isinf(αp) ? copysign(1.0, αp) : αp / h
    m = δ * sqrt(2.0 / π)
    s = sqrt(max(eps(Float64), 1.0 - 2.0 * δ^2 / π))
    x0 = m + s * StatsFuns.norminvlogcdf(lp_target)
    lo = min(x0 - 2.0, -4.0)
    hi = max(x0 + 2.0, 4.0)
    step = 2.0
    while lo > -1e6 && _skewnormal_logcdf_std(lo, αp) > lp_target
        hi = lo
        lo -= step
        step *= 2.0
    end
    step = 2.0
    while hi < 1e6 && _skewnormal_logcdf_std(hi, αp) < lp_target
        lo = hi
        hi += step
        step *= 2.0
    end
    x = clamp(x0, lo, hi)
    for _ in 1:36
        lcx = _skewnormal_logcdf_std(x, αp)
        gx = lcx - lp_target
        abs(gx) <= 4 * eps(Float64) * max(1.0, abs(lp_target)) && break
        if gx < 0.0
            lo = max(lo, x)
        else
            hi = min(hi, x)
        end
        log_pdf = Float64(logtwo) - 0.5 * (x^2 + Float64(log2π)) + _probit_logp(αp * x)
        gp = exp(log_pdf - lcx)
        x_new = (isfinite(gp) && gp > 0.0) ? (x - gx / gp) : 0.5 * (lo + hi)
        !(lo < x_new < hi) && (x_new = 0.5 * (lo + hi))
        if abs(x_new - x) <= 2 * eps(Float64) * max(1.0, abs(x_new))
            x = x_new
            break
        end
        x = x_new
    end
    xT = T(x)
    if _is_ad_dual_type(T)
        lpT = -LogExpFunctions.log1pexp(-T(l))
        αT = T(α)
        for _ in 1:2
            lcT = _skewnormal_logcdf_std(xT, αT)
            log_pdfT = T(logtwo) - (xT^2 + T(log2π)) / 2 + _probit_logp(αT * xT)
            gpT = exp(log_pdfT - lcT)
            xT = xT - (lcT - lpT) / gpT
        end
    end
    return convert(T, xT)
end

function _skewnormal_inv_std(p, α; upper::Bool = false)
    T = float(promote_type(typeof(p), typeof(α)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    if !upper
        iszero(p) && return T(-Inf)
        isone(p) && return T(Inf)
        return _skewnormal_inv_logit_std(log(T(p)) - log1p(-T(p)), α)
    else
        iszero(p) && return T(Inf)
        isone(p) && return T(-Inf)
        return _skewnormal_inv_logit_std(log1p(-T(p)) - log(T(p)), α)
    end
end

MeasureBase.smf(::SkewNormal{()}, x) = Φ(float(x))
MeasureBase.csmf(::SkewNormal{()}, x) = Φ(-float(x))
MeasureBase.logsmf(::SkewNormal{()}, x::Real) = _probit_logp(x)
MeasureBase.logcsmf(::SkewNormal{()}, x::Real) = _probit_log1mp(x)
MeasureBase.invsmf(::SkewNormal{()}, p) = Φinv(p)
MeasureBase.invcsmf(::SkewNormal{()}, q) = -Φinv(q)
MeasureBase.invlogsmf(::SkewNormal{()}, lp::Real) = StatsFuns.norminvlogcdf(lp)
MeasureBase.invlogcsmf(::SkewNormal{()}, lq::Real) = StatsFuns.norminvlogccdf(lq)

MeasureBase.smf(d::SkewNormal{(:α,)}, x::Real) = _skewnormal_cdf_std(x, d.α)
MeasureBase.csmf(d::SkewNormal{(:α,)}, x::Real) = _skewnormal_ccdf_std(x, d.α)
MeasureBase.logsmf(d::SkewNormal{(:α,)}, x::Real) = _skewnormal_logcdf_std(x, d.α)
MeasureBase.logcsmf(d::SkewNormal{(:α,)}, x::Real) = _skewnormal_logccdf_std(x, d.α)
MeasureBase.invsmf(d::SkewNormal{(:α,)}, p::Real) = _skewnormal_inv_std(p, d.α; upper = false)
MeasureBase.invcsmf(d::SkewNormal{(:α,)}, q::Real) = _skewnormal_inv_std(q, d.α; upper = true)
function MeasureBase.invlogsmf(d::SkewNormal{(:α,)}, lp::Real)
    T = float(promote_type(typeof(d.α), typeof(lp)))
    (isnan(lp) || lp > zero(lp)) && return T(NaN)
    lp == T(-Inf) && return T(-Inf)
    iszero(lp) && return T(Inf)
    lpf = T(lp)
    return _skewnormal_inv_logit_std(lpf - LogExpFunctions.log1mexp(lpf), d.α)
end
function MeasureBase.invlogcsmf(d::SkewNormal{(:α,)}, lq::Real)
    T = float(promote_type(typeof(d.α), typeof(lq)))
    (isnan(lq) || lq > zero(lq)) && return T(NaN)
    lq == T(-Inf) && return T(Inf)
    iszero(lq) && return T(-Inf)
    lqf = T(lq)
    return _skewnormal_inv_logit_std(LogExpFunctions.log1mexp(lqf) - lqf, d.α)
end

MeasureBase.preferred_stdmeasure(::Type{<:SkewNormal}) = MeasureBase.StdLogistic

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, ::SkewNormal{()}, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, Normal(), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, ::SkewNormal{()}, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, Normal(), l)

@inline function MeasureBase.transport_to_std(
    ::Type{MeasureBase.StdLogistic},
    d::SkewNormal{(:α,)},
    x,
)
    fx = float(x)
    T = float(promote_type(typeof(d.α), typeof(fx)))
    !MeasureBase.insupportof(d, fx) && return T(NaN)
    return convert(T, _skewnormal_logcdf_std(fx, d.α) - _skewnormal_logccdf_std(fx, d.α))
end

@inline function MeasureBase.transport_from_std(
    ::Type{MeasureBase.StdLogistic},
    d::SkewNormal{(:α,)},
    l,
)
    return _skewnormal_inv_logit_std(float(l), d.α)
end

@inline MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::SkewNormal, x) =
    MeasureBase.transport_to_std(MeasureBase.StdLogistic, proxy(d), x)
@inline MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::SkewNormal, l) =
    MeasureBase.transport_from_std(MeasureBase.StdLogistic, proxy(d), l)
