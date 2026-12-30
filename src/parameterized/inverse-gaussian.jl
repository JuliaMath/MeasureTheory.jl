# InverseGaussian (Wald) distribution
# Parameterizations:
# - `InverseGaussian(μ, λ)` (mean μ > 0, shape λ > 0, Var(X) = μ³ / λ)
# - `InverseGaussian(μ = ..., ϕ = ...)` (canonical GLM dispersion ϕ = 1 / λ, Var(X) = ϕ * μ³)

export InverseGaussian

@parameterized InverseGaussian(μ, λ)

@doc """
    InverseGaussian()
    InverseGaussian(μ)
    InverseGaussian(μ, λ)
    InverseGaussian(μ = μ, ϕ = ϕ)

Inverse-Gaussian (Wald) distribution on `(0, ∞)` with mean `μ > 0` (default `1`)
and shape `λ > 0` (`Var(X) = μ³ / λ`, default `λ = 1`) or canonical GLM dispersion
`ϕ = 1 / λ > 0` (`Var(X) = ϕ * μ³`), having density
`√(λ / (2π x³)) exp(-λ (x - μ)² / (2 μ² x))`.
""" InverseGaussian

@kwstruct InverseGaussian()
@kwstruct InverseGaussian(μ)
@kwstruct InverseGaussian(μ, λ)
@kwstruct InverseGaussian(μ, ϕ)

InverseGaussian(μ) = InverseGaussian((μ = μ,))

MeasureBase.mspace_flatsize(::Type{<:InverseGaussian}) = ()
MeasureBase.mspace_elsize(::InverseGaussian) = ()
MeasureBase.massof(::InverseGaussian) = static(1.0)
MeasureBase.insupportof(::InverseGaussian, x) = _ispos_real(x)

@inline _invgauss_mu_lambda(::InverseGaussian{()}) = (1.0, 1.0)
@inline _invgauss_mu_lambda(d::InverseGaussian{(:μ,)}) = (d.μ, one(float(d.μ)))
@inline _invgauss_mu_lambda(d::InverseGaussian{(:μ, :λ)}) = (d.μ, d.λ)
@inline _invgauss_mu_lambda(d::InverseGaussian{(:μ, :ϕ)}) = (d.μ, inv(d.ϕ))

@inline MeasureBase.basemeasure(::InverseGaussian{()}) =
    weightedmeasure(static(-0.5) * static(float(log2π)), LebesgueBase())
@inline MeasureBase.basemeasure(::InverseGaussian{(:μ,)}) =
    weightedmeasure(static(-0.5) * static(float(log2π)), LebesgueBase())
@inline MeasureBase.basemeasure(d::InverseGaussian{(:μ, :λ)}) =
    weightedmeasure(static(-0.5) * (static(float(log2π)) - log(d.λ)), LebesgueBase())
@inline MeasureBase.basemeasure(d::InverseGaussian{(:μ, :ϕ)}) =
    weightedmeasure(static(-0.5) * (static(float(log2π)) + log(d.ϕ)), LebesgueBase())

@inline function MeasureBase.logdensity_def(d::InverseGaussian, x::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    x == Inf && return oftype(float(μ * λ * x), -Inf)
    _x = _pos(x)
    u = ((_x - μ) / sqrt(_x)) / μ
    return (-3 * log(_x) - λ * u^2) / 2
end
@inline function MeasureBase.logdensity_def(d::InverseGaussian, x)
    (μ, λ) = _invgauss_mu_lambda(d)
    u = ((x - μ) / sqrt(x)) / μ
    return (-3 * log(x) - λ * u^2) / 2
end

# Rationalized Michael–Schucany–Haas (1976) two-root chi-square draw (cancellation-free for all λ/μ)
function Base.rand(rng::AbstractRNG, ::Type{T}, d::InverseGaussian) where {T}
    (μ, λ) = _invgauss_mu_lambda(d)
    FT = T <: AbstractFloat ? T : Float64
    rng isa ConstantRNG && return convert(FT, μ)
    (μ > zero(μ) && λ > zero(λ)) ||
        throw(DomainError((μ, λ), "InverseGaussian requires μ > 0 and λ > 0"))
    W = float(promote_type(FT, Float64))
    μw, λw = convert(W, _primal_val(μ)), convert(W, _primal_val(λ))
    z = randn(rng, W)
    v = z^2
    w = (μw * v) / (2 * λw)
    r = one(W) + w + (w > sqrt(floatmax(W)) / 2 ? w + one(W) : sqrt(w * (w + 2)))
    y = μw / r
    u = rand(rng, W)
    draw = u <= r / (one(W) + r) ? y : (μw * r)
    return clamp(convert(FT, draw), nextfloat(zero(FT)), prevfloat(FT(Inf)))
end

function MeasureBase.testvalue(::Type{T}, d::InverseGaussian) where {T}
    (μ, _) = _invgauss_mu_lambda(d)
    return _convert_realtype(T, μ)
end

Statistics.mean(::InverseGaussian{()}) = 1.0
Statistics.mean(d::InverseGaussian) = float(d.μ)
Statistics.var(::InverseGaussian{()}) = 1.0
Statistics.var(d::InverseGaussian{(:μ,)}) = float(d.μ^3)
Statistics.var(d::InverseGaussian{(:μ, :λ)}) = float(d.μ^3 / d.λ)
Statistics.var(d::InverseGaussian{(:μ, :ϕ)}) = float(d.ϕ * d.μ^3)
Statistics.std(d::InverseGaussian) = sqrt(var(d))

# Cancellation-free erfcx(b1) - erfcx(a2) > 0 for 0 <= b1 < a2
function _erfcx_diff_pos(b1::T, a2::T) where {T}
    δ = a2 - b1
    if _primal_val(a2) < 1e-3
        s1 = a2 + b1
        s2 = a2^2 + a2 * b1 + b1^2
        c2pi = 2 / sqrt(T(π))
        return δ * (c2pi - s1 + (2 * c2pi / 3) * s2 - s1 * (a2^2 + b1^2) / 2)
    elseif _primal_val(b1) > 20 && _primal_val(δ) < 1e-3 * _primal_val(b1)
        # in terms of ρ = a2 / b1, so that powers of b1 cannot overflow
        ρ = a2 / b1
        w = inv(ρ * b1^2)
        c1 = w
        c3 = evalpoly(ρ, (1, 1, 1)) * w^2 / (2 * ρ)
        c5 = 3 * evalpoly(ρ, (1, 1, 1, 1, 1)) * w^3 / (4 * ρ^2)
        return (δ / sqrt(T(π))) * (c1 - c3 + c5)
    end
    R = float(typeof(_primal_val(zero(T))))
    return max(SpecialFunctions.erfcx(b1) - SpecialFunctions.erfcx(a2), T(floatmin(R)))
end

# Overflow- and cancellation-free (logsmf, logcsmf) via exp(2λ/μ)*Φ(z2) === 0.5*exp(-z1^2/2)*erfcx(-z2/√2)
function _invgauss_logsmf_pair(μ, λ, x)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(x)))
    R = float(typeof(_primal_val(zero(T))))
    fx = T(x)
    fμ, fλ = T(μ), T(λ)
    s = sqrt(fλ / fx)
    r = fx / fμ
    z1 = s * (r - one(T))
    z2 = -s * (r + one(T))
    inv_rt2 = inv(sqrt(T(2)))
    a2 = -z2 * inv_rt2
    if _primal_val(r) <= 1.0
        a1 = -z1 * inv_rt2
        ls = -z1^2 / 2 - T(logtwo) + log(SpecialFunctions.erfcx(a1) + SpecialFunctions.erfcx(a2))
        lc = LogExpFunctions.log1mexp(min(ls, -T(floatmin(R))))
        return (ls, lc)
    elseif isinf(_primal_val(r))
        return (zero(T), T(-Inf))
    else
        b1 = z1 * inv_rt2
        lc = -z1^2 / 2 - T(logtwo) + log(_erfcx_diff_pos(b1, a2))
        ls = LogExpFunctions.log1mexp(min(lc, -T(floatmin(R))))
        return (ls, lc)
    end
end

function MeasureBase.logsmf(d::InverseGaussian, x::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(x)))
    isnan(x) && return T(NaN)
    x <= zero(x) && return oftype(zero(T), -Inf)
    isinf(x) && return zero(T)
    return convert(T, first(_invgauss_logsmf_pair(μ, λ, x)))
end

function MeasureBase.logcsmf(d::InverseGaussian, x::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(x)))
    isnan(x) && return T(NaN)
    x <= zero(x) && return zero(T)
    isinf(x) && return oftype(zero(T), -Inf)
    return convert(T, last(_invgauss_logsmf_pair(μ, λ, x)))
end

function MeasureBase.smf(d::InverseGaussian, x::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(x)))
    isnan(x) && return T(NaN)
    x <= zero(x) && return zero(T)
    isinf(x) && return one(T)
    return clamp(convert(T, exp(first(_invgauss_logsmf_pair(μ, λ, x)))), zero(T), one(T))
end

function MeasureBase.csmf(d::InverseGaussian, x::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(x)))
    isnan(x) && return T(NaN)
    x <= zero(x) && return one(T)
    isinf(x) && return zero(T)
    return clamp(convert(T, exp(last(_invgauss_logsmf_pair(μ, λ, x)))), zero(T), one(T))
end

function _invgauss_inv_logit(μ, λ, l)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(l)))
    μp = Float64(_primal_val(μ))
    λp = Float64(_primal_val(λ))
    lp_val = Float64(_primal_val(l))
    (isnan(μp) || isnan(λp) || isnan(lp_val) || μp <= 0.0 || λp <= 0.0) && return T(NaN)
    if isinf(lp_val)
        return lp_val < 0.0 ? zero(T) : T(Inf)
    end
    lμ = log(μp)
    sc = sqrt(μp / λp)
    y0 = lμ + sc * clamp(0.55 * lp_val, -20.0, 20.0)
    δ = max(0.5, sc)
    lo = min(y0, lμ) - δ
    hi = max(y0, lμ) + δ
    while lo > -700.0
        (ls_lo, lc_lo) = _invgauss_logsmf_pair(μp, λp, exp(lo))
        (ls_lo - lc_lo) <= lp_val && break
        hi = lo
        lo -= δ
        δ *= 2.0
    end
    δ = max(0.5, sc)
    while hi < 700.0
        (ls_hi, lc_hi) = _invgauss_logsmf_pair(μp, λp, exp(hi))
        (ls_hi - lc_hi) >= lp_val && break
        lo = hi
        hi += δ
        δ *= 2.0
    end
    y = clamp(y0, lo, hi)
    scale = max(1.0, abs(lp_val))
    g_prev = Inf
    for _ in 1:200
        xy = exp(y)
        (ls, lc) = _invgauss_logsmf_pair(μp, λp, xy)
        gy = (ls - lc) - lp_val
        abs(gy) <= 4 * eps(Float64) * scale && break
        if gy < 0.0
            lo = max(lo, y)
        else
            hi = min(hi, y)
        end
        u = ((xy - μp) / sqrt(xy)) / μp
        log_fy = (log(λp) - Float64(log2π) - 3.0 * y - λp * u^2) / 2.0
        gp = exp(y + log_fy - ls - lc)
        y_new = (isfinite(gp) && gp > 0.0) ? (y - gy / gp) : 0.5 * (lo + hi)
        ytol = 2 * eps(Float64) * max(1.0, abs(y))
        # Far in the left tail, `gp` can be inflated by rounding. So away from the root, bisect if Newton makes no progress.
        stalled = abs(gy) > 1e-6 * scale && (abs(gy) > 0.5 * g_prev || abs(y_new - y) <= ytol)
        (lo < y_new < hi && !stalled) || (y_new = 0.5 * (lo + hi))
        g_prev = abs(gy)
        if abs(y_new - y) <= ytol
            y = y_new
            break
        end
        y = y_new
    end
    yT = T(y)
    if _is_ad_dual_type(T)
        for _ in 1:2
            xT = exp(yT)
            (lsT, lcT) = _invgauss_logsmf_pair(T(μ), T(λ), xT)
            uT = ((xT - T(μ)) / sqrt(xT)) / T(μ)
            log_fT = (log(T(λ)) - T(log2π) - 3 * yT - T(λ) * uT^2) / 2
            gpT = exp(yT + log_fT - lsT - lcT)
            yT = yT - ((lsT - lcT) - T(l)) / gpT
        end
    end
    return convert(T, exp(yT))
end

function MeasureBase.invsmf(d::InverseGaussian, p::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(p)))
    (isnan(p) || p < zero(p) || p > one(p)) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    return _invgauss_inv_logit(μ, λ, log(T(p)) - log1p(-T(p)))
end

function MeasureBase.invcsmf(d::InverseGaussian, q::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(q)))
    (isnan(q) || q < zero(q) || q > one(q)) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    return _invgauss_inv_logit(μ, λ, log1p(-T(q)) - log(T(q)))
end

function MeasureBase.invlogsmf(d::InverseGaussian, lp::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(lp)))
    (isnan(lp) || lp > zero(lp)) && return T(NaN)
    lp == T(-Inf) && return zero(T)
    iszero(lp) && return T(Inf)
    lpf = T(lp)
    return _invgauss_inv_logit(μ, λ, lpf - LogExpFunctions.log1mexp(lpf))
end

function MeasureBase.invlogcsmf(d::InverseGaussian, lq::Real)
    (μ, λ) = _invgauss_mu_lambda(d)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(lq)))
    (isnan(lq) || lq > zero(lq)) && return T(NaN)
    lq == T(-Inf) && return T(Inf)
    iszero(lq) && return zero(T)
    lqf = T(lq)
    return _invgauss_inv_logit(μ, λ, LogExpFunctions.log1mexp(lqf) - lqf)
end

MeasureBase.preferred_stdmeasure(::Type{<:InverseGaussian}) = MeasureBase.StdLogistic

@inline function MeasureBase.transport_to_std(::Type{MeasureBase.StdLogistic}, d::InverseGaussian, x)
    (μ, λ) = _invgauss_mu_lambda(d)
    fx = float(x)
    T = float(promote_type(typeof(μ), typeof(λ), typeof(fx)))
    !MeasureBase.insupportof(d, fx) && return T(NaN)
    (ls, lc) = _invgauss_logsmf_pair(μ, λ, _pos(fx))
    return convert(T, ls - lc)
end

@inline function MeasureBase.transport_from_std(::Type{MeasureBase.StdLogistic}, d::InverseGaussian, l)
    (μ, λ) = _invgauss_mu_lambda(d)
    return _invgauss_inv_logit(μ, λ, float(l))
end
