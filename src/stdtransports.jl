# Pure-Julia special-function Stieltjes measure functions, quantiles, and StdLogistic transports
# Differentiable w.r.t. both variates and shape parameters via MeasureTheoryForwardDiffExt + MeasureBase._gamma_cdf_dshape / _beta_cdf_dshape.

@inline _mt_dualtag() = Nothing
@inline _mt_dualtag(::Real, rest::Real...) = _mt_dualtag(rest...)

@inline _mt_gamma_logpdf(α::Real, x::Real) = (α - 1) * log(x) - x - loggamma(α)
@inline _mt_beta_logpdf(α::Real, β::Real, x::Real, y::Real = 1 - x) =
    (α - 1) * log(x) + (β - 1) * log(y) - logbeta(α, β)

@inline _mt_gamma_cdf_pair(α::Real, x::Real) = _mt_gamma_cdf_pair_impl(_mt_dualtag(α, x), α, x)
@inline function _mt_gamma_cdf_pair_impl(::Type{Nothing}, α::Real, x::Real)
    T = float(promote_type(typeof(α), typeof(x)))
    (isnan(α) || isnan(x) || α <= 0) && return (T(NaN), T(NaN))
    x <= 0 && return (zero(T), one(T))
    isinf(x) && return (one(T), zero(T))
    p, q = SpecialFunctions.gamma_inc(Float64(α), Float64(x))
    return (T(p), T(q))
end

@inline _mt_gamma_quantile(α::Real, p::Real) = _mt_gamma_quantile_impl(_mt_dualtag(α, p), α, p)
@inline function _mt_gamma_quantile_impl(::Type{Nothing}, α::Real, p::Real)
    T = float(promote_type(typeof(α), typeof(p)))
    (isnan(α) || isnan(p) || α <= 0 || p < 0 || p > 1) && return T(NaN)
    iszero(p) && return zero(T)
    isone(p) && return T(Inf)
    pf = Float64(p)
    return T(SpecialFunctions.gamma_inc_inv(Float64(α), pf, 1.0 - pf))
end

@inline _mt_gamma_cquantile(α::Real, q::Real) = _mt_gamma_cquantile_impl(_mt_dualtag(α, q), α, q)
@inline function _mt_gamma_cquantile_impl(::Type{Nothing}, α::Real, q::Real)
    T = float(promote_type(typeof(α), typeof(q)))
    (isnan(α) || isnan(q) || α <= 0 || q < 0 || q > 1) && return T(NaN)
    iszero(q) && return T(Inf)
    isone(q) && return zero(T)
    qf = Float64(q)
    return T(SpecialFunctions.gamma_inc_inv(Float64(α), 1.0 - qf, qf))
end

@inline _mt_beta_cdf_pair(α::Real, β::Real, x::Real) =
    _mt_beta_cdf_pair_impl(_mt_dualtag(α, β, x), α, β, x)
@inline function _mt_beta_cdf_pair_impl(::Type{Nothing}, α::Real, β::Real, x::Real)
    T = float(promote_type(typeof(α), typeof(β), typeof(x)))
    (isnan(α) || isnan(β) || isnan(x) || α <= 0 || β <= 0) && return (T(NaN), T(NaN))
    x <= 0 && return (zero(T), one(T))
    x >= 1 && return (one(T), zero(T))
    p, q = SpecialFunctions.beta_inc(Float64(α), Float64(β), Float64(x))
    return (T(p), T(q))
end

@inline _mt_beta_quantile_pair(α::Real, β::Real, p::Real) =
    _mt_beta_quantile_pair_impl(_mt_dualtag(α, β, p), α, β, p)
@inline function _mt_beta_quantile_pair_impl(::Type{Nothing}, α::Real, β::Real, p::Real)
    T = float(promote_type(typeof(α), typeof(β), typeof(p)))
    (isnan(α) || isnan(β) || isnan(p) || α <= 0 || β <= 0 || p < 0 || p > 1) &&
        return (T(NaN), T(NaN))
    iszero(p) && return (zero(T), one(T))
    isone(p) && return (one(T), zero(T))
    x, y = SpecialFunctions.beta_inc_inv(Float64(α), Float64(β), Float64(p))
    return (T(x), T(y))
end

@inline _mt_logit_of_tails(p, q) =
    log(MeasureBase._positive_prob(p)) - log(MeasureBase._positive_prob(q))

@inline function _mt_beta_tails(α, β, z, c = one(z) - z)
    if _primal_val(z) <= _primal_val(c)
        return _mt_beta_cdf_pair(α, β, z)
    else
        q, p = _mt_beta_cdf_pair(β, α, c)
        return (p, q)
    end
end

@inline function _mt_beta_quantiles(α, β, p, q)
    if _primal_val(p) < _primal_val(q)
        return _mt_beta_quantile_pair(α, β, MeasureBase._unit_interior(p))
    else
        y, x = _mt_beta_quantile_pair(β, α, MeasureBase._unit_interior(q))
        return (x, y)
    end
end

@inline function _mt_gamma_tail_quantile(α, p, q)
    if _primal_val(p) < _primal_val(q)
        return _mt_gamma_quantile(α, MeasureBase._unit_interior(p))
    else
        return _mt_gamma_cquantile(α, MeasureBase._unit_interior(q))
    end
end

@inline _mt_capped(x) = min(x, floatmax(float(typeof(_primal_val(x)))))

# 1. Gamma(k, σ) StdLogistic transport & SMFs
@inline function _gamma_to_stdlogistic(k, σ, x)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    (!_ispos_real(_primal_val(k)) || !_ispos_real(_primal_val(σ)) || !_ispos_real(_primal_val(x))) &&
        return T(NaN)
    p, q = _mt_gamma_cdf_pair(k, x / σ)
    return convert(T, _mt_logit_of_tails(p, q))
end

@inline function _gamma_from_stdlogistic(k, σ, l)
    T = float(promote_type(typeof(k), typeof(σ), typeof(l)))
    (!_ispos_real(_primal_val(k)) || !_ispos_real(_primal_val(σ)) || isnan(l)) && return T(NaN)
    return convert(T, σ * _mt_gamma_tail_quantile(k, logistic(l), logistic(-l)))
end

@inline function _gamma_smf(k, σ, x)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return zero(T)
    isinf(_primal_val(x)) && return one(T)
    return convert(T, first(_mt_gamma_cdf_pair(k, x / σ)))
end

@inline function _gamma_csmf(k, σ, x)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return one(T)
    isinf(_primal_val(x)) && return zero(T)
    return convert(T, last(_mt_gamma_cdf_pair(k, x / σ)))
end

@inline function _gamma_logsmf(k, σ, x)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return T(-Inf)
    isinf(_primal_val(x)) && return zero(T)
    if !_is_ad_dual(k) && !_is_ad_dual(σ) && !_is_ad_dual(x)
        return convert(T, StatsFuns.gammalogcdf(k, σ, x))
    end
    p, q = _mt_gamma_cdf_pair(k, x / σ)
    return convert(T, _primal_val(p) <= _primal_val(q) ? log(p) : log1p(-q))
end

@inline function _gamma_logcsmf(k, σ, x)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    isnan(x) && return T(NaN)
    _primal_val(x) <= 0 && return zero(T)
    isinf(_primal_val(x)) && return T(-Inf)
    if !_is_ad_dual(k) && !_is_ad_dual(σ) && !_is_ad_dual(x)
        return convert(T, StatsFuns.gammalogccdf(k, σ, x))
    end
    p, q = _mt_gamma_cdf_pair(k, x / σ)
    return convert(T, _primal_val(q) <= _primal_val(p) ? log(q) : log1p(-p))
end

@inline _gamma_invsmf(k, σ, p) = σ * _mt_gamma_quantile(k, p)
@inline _gamma_invcsmf(k, σ, q) = σ * _mt_gamma_cquantile(k, q)

# 2. InverseGamma(k, σ) StdLogistic transport & SMFs
@inline function _invgamma_to_stdlogistic(k, σ, x)
    T = float(promote_type(typeof(k), typeof(σ), typeof(x)))
    (!_ispos_real(_primal_val(k)) || !_ispos_real(_primal_val(σ)) || !_ispos_real(_primal_val(x))) &&
        return T(NaN)
    p_g, q_g = _mt_gamma_cdf_pair(k, σ / x)
    return convert(T, _mt_logit_of_tails(q_g, p_g))
end

@inline function _invgamma_from_stdlogistic(k, σ, l)
    T = float(promote_type(typeof(k), typeof(σ), typeof(l)))
    (!_ispos_real(_primal_val(k)) || !_ispos_real(_primal_val(σ)) || isnan(l)) && return T(NaN)
    z = _mt_gamma_tail_quantile(k, logistic(-l), logistic(l))
    return convert(T, _mt_capped(σ / z))
end

# 3. Chi(ν) = sqrt(ChiSq(ν)) StdLogistic transport
@inline function _chi_to_stdlogistic(ν, x)
    T = float(promote_type(typeof(ν), typeof(x)))
    (!_ispos_real(_primal_val(ν)) || !_ispos_real(_primal_val(x))) && return T(NaN)
    return _gamma_to_stdlogistic(ν / 2, 2, x^2)
end

@inline function _chi_from_stdlogistic(ν, l)
    T = float(promote_type(typeof(ν), typeof(l)))
    (!_ispos_real(_primal_val(ν)) || isnan(l)) && return T(NaN)
    return convert(T, sqrt(_gamma_from_stdlogistic(ν / 2, 2, l)))
end

# 4. Beta(α, β) StdLogistic transport & SMFs
@inline function _beta_to_stdlogistic(α, β, x)
    T = float(promote_type(typeof(α), typeof(β), typeof(x)))
    (!_ispos_real(_primal_val(α)) || !_ispos_real(_primal_val(β)) || !in𝕀(_primal_val(x))) &&
        return T(NaN)
    u = clamp(x, zero(x), one(x))
    p, q = _mt_beta_tails(α, β, u, one(u) - u)
    return convert(T, _mt_logit_of_tails(p, q))
end

@inline function _beta_from_stdlogistic(α, β, l)
    T = float(promote_type(typeof(α), typeof(β), typeof(l)))
    (!_ispos_real(_primal_val(α)) || !_ispos_real(_primal_val(β)) || isnan(l)) && return T(NaN)
    x, _ = _mt_beta_quantiles(α, β, logistic(l), logistic(-l))
    return convert(T, x)
end

# 5. BetaRatio ((b / a) * y / (1 - y) for y ~ Beta(α, β)): BetaPrime (a = b = 1) and SnedecorF (α = ν1/2, β = ν2/2, a = ν1, b = ν2)
@inline function _betaratio_tails(α, β, a, b, x)
    r = (a * x) / b
    if _primal_val(r) <= 1
        inv1pr = inv(one(r) + r)
        y = r * inv1pr
        c = inv1pr
        return _mt_beta_tails(α, β, y, c)
    else
        t = inv(r)
        inv1pt = inv(one(t) + t)
        y = inv1pt
        c = t * inv1pt
        return _mt_beta_tails(α, β, y, c)
    end
end

@inline function _betaratio_to_stdlogistic(α, β, a, b, x)
    T = float(promote_type(typeof(α), typeof(β), typeof(a), typeof(b), typeof(x)))
    (!_ispos_real(_primal_val(α)) || !_ispos_real(_primal_val(β)) || !_ispos_real(_primal_val(x))) &&
        return T(NaN)
    p, q = _betaratio_tails(α, β, a, b, x)
    return convert(T, _mt_logit_of_tails(p, q))
end

@inline function _betaratio_from_stdlogistic(α, β, a, b, l)
    T = float(promote_type(typeof(α), typeof(β), typeof(a), typeof(b), typeof(l)))
    (!_ispos_real(_primal_val(α)) || !_ispos_real(_primal_val(β)) || isnan(l)) && return T(NaN)
    y, c = _mt_beta_quantiles(α, β, logistic(l), logistic(-l))
    return convert(T, _mt_capped((b * y) / (a * c)))
end

# 6. StudentT(ν) SMFs, quantiles, and StdLogistic transport via u = ν / (ν + x²) ~ Beta(ν/2, 1/2)
@inline _tdist_pdf0(ν) = exp(loggamma((ν + 1) / 2) - loggamma(ν / 2) - log(π * ν) / 2)

# log P(X > |x|) = log(I_u(ν/2, 1/2) / 2) for u = ν / (ν + x²), by the continued fraction of the incomplete
# beta function (DLMF 8.17.22) in log space, so that neither x² nor the tail probability can over- or underflow.
function _tdist_logtail(ν, x)
    T = float(promote_type(typeof(ν), typeof(x)))
    a, b = T(ν) / 2, T(0.5)
    w = T(ν) / x / x
    u = w / (1 + w)
    tiny = floatmin(typeof(_primal_val(u)))
    guard(t) = abs(_primal_val(t)) < tiny ? oftype(t, tiny) : t
    c = one(T)
    d = inv(guard(1 - (a + b) * u / (a + 1)))
    h = d
    for m in 1:10_000
        for t in (
            m * (b - m) * u / ((a + 2m - 1) * (a + 2m)),
            -(a + m) * (a + b + m) * u / ((a + 2m) * (a + 2m + 1)),
        )
            d = inv(guard(1 + t * d))
            c = guard(1 + t / c)
            h *= c * d
        end
        abs(_primal_val(c * d) - 1) < 2 * eps(typeof(tiny)) && break
    end
    logu = log(T(ν)) - 2 * log(abs(T(x))) - log1p(w)
    return a * logu - b * log1p(w) - log(2 * a) - logbeta(a, b) + log(h)
end

@inline function _tdist_tails(ν, x)
    T = float(promote_type(typeof(ν), typeof(x)))
    (isnan(ν) || isnan(x) || _primal_val(ν) <= 0) && return (T(NaN), T(NaN))
    isinf(_primal_val(x)) && return _primal_val(x) < 0 ? (zero(T), one(T)) : (one(T), zero(T))
    if _primal_iszero(x)
        δ = _tdist_pdf0(ν) * x
        return (convert(T, T(0.5) + δ), convert(T, T(0.5) - δ))
    end
    x2 = T(x)^2
    if isfinite(_primal_val(x2))
        denom = ν + x2
        u = ν / denom
        c = x2 / denom
        pb, qb = _mt_beta_tails(ν / 2, T(0.5), u, c)
    else
        pb = 2 * exp(_tdist_logtail(ν, x))
        qb = one(pb) - pb
    end
    small = T(0.5) * pb
    large = T(0.5) + T(0.5) * qb
    return _primal_val(x) < 0 ? (convert(T, small), convert(T, large)) :
           (convert(T, large), convert(T, small))
end

@inline _tdist_smf(ν, x) = first(_tdist_tails(ν, x))
@inline _tdist_csmf(ν, x) = last(_tdist_tails(ν, x))

@inline function _tdist_logsmf(ν, x)
    T = float(promote_type(typeof(ν), typeof(x)))
    (isnan(ν) || isnan(x) || _primal_val(ν) <= 0) && return T(NaN)
    p, q = _tdist_tails(ν, x)
    if _primal_val(p) < floatmin(typeof(_primal_val(p)))
        # the tail probability underflows, but its log does not
        isinf(_primal_val(x)) && return T(-Inf)
        return convert(T, _tdist_logtail(ν, x))
    end
    return convert(T, _primal_val(p) <= _primal_val(q) ? log(p) : log1p(-q))
end

@inline function _tdist_logcsmf(ν, x)
    T = float(promote_type(typeof(ν), typeof(x)))
    (isnan(ν) || isnan(x) || _primal_val(ν) <= 0) && return T(NaN)
    p, q = _tdist_tails(ν, x)
    if _primal_val(q) < floatmin(typeof(_primal_val(q)))
        # the tail probability underflows, but its log does not
        isinf(_primal_val(x)) && return T(-Inf)
        return convert(T, _tdist_logtail(ν, x))
    end
    return convert(T, _primal_val(q) <= _primal_val(p) ? log(q) : log1p(-p))
end

@inline function _tdist_tail_quantile(ν, p, q)
    T = float(promote_type(typeof(ν), typeof(p), typeof(q)))
    (isnan(ν) || isnan(p) || isnan(q) || _primal_val(ν) <= 0) && return T(NaN)
    if _primal_val(p) == _primal_val(q)
        return convert(T, (p - q) / (2 * _tdist_pdf0(ν)))
    end
    lower = _primal_val(p) < _primal_val(q)
    s = lower ? 2 * p : 2 * q
    iszero(_primal_val(s)) && return lower ? T(-Inf) : T(Inf)
    u, c = _mt_beta_quantiles(ν / 2, T(0.5), s, one(s) - s)
    mag = sqrt(ν * (c / u))
    return convert(T, lower ? -mag : mag)
end

@inline function _tdist_invsmf(ν, p)
    T = float(promote_type(typeof(ν), typeof(p)))
    (isnan(p) || _primal_val(p) < 0 || _primal_val(p) > 1) && return T(NaN)
    iszero(_primal_val(p)) && return T(-Inf)
    isone(_primal_val(p)) && return T(Inf)
    return _tdist_tail_quantile(ν, p, one(p) - p)
end

@inline function _tdist_invcsmf(ν, q)
    T = float(promote_type(typeof(ν), typeof(q)))
    (isnan(q) || _primal_val(q) < 0 || _primal_val(q) > 1) && return T(NaN)
    iszero(_primal_val(q)) && return T(Inf)
    isone(_primal_val(q)) && return T(-Inf)
    return _tdist_tail_quantile(ν, one(q) - q, q)
end

@inline function _tdist_to_stdlogistic(ν, x)
    T = float(promote_type(typeof(ν), typeof(x)))
    (!_ispos_real(_primal_val(ν)) || !_isfinite_real(_primal_val(x))) && return T(NaN)
    if _primal_iszero(x)
        return convert(T, 4 * _tdist_pdf0(ν) * x)
    end
    p, q = _tdist_tails(ν, x)
    return convert(T, _mt_logit_of_tails(p, q))
end

@inline function _tdist_from_stdlogistic(ν, l)
    T = float(promote_type(typeof(ν), typeof(l)))
    (!_ispos_real(_primal_val(ν)) || isnan(l)) && return T(NaN)
    if _primal_iszero(l)
        return convert(T, l / (4 * _tdist_pdf0(ν)))
    end
    x = _tdist_tail_quantile(ν, logistic(l), logistic(-l))
    return convert(T, _mt_capped(x))
end

# 7. Dirichlet stick-breaking StdLogistic transports (point & batched)
function _dirichlet_stick_params(α::AbstractVector)
    K = length(α)
    T = float(eltype(α))
    K <= 1 && return (T[], T[])
    αs = T[T(α[i]) for i in 1:(K - 1)]
    βs = Vector{T}(undef, K - 1)
    acc = zero(T)
    @inbounds for i in K:-1:2
        acc += T(α[i])
        βs[i - 1] = acc
    end
    return (αs, βs)
end

function _dirichlet_to_stdlogistic_vec(α::AbstractVector, x::AbstractVector)
    K = length(α)
    dof = max(K - 1, 0)
    T = float(promote_type(eltype(α), eltype(x)))
    dof == 0 && return (x ∈ MeasureBase.StdSimplex(K) ? T[] : T[])
    if !(x ∈ MeasureBase.StdSimplex(K)) || !all(_ispos_real ∘ _primal_val, α)
        return fill(T(NaN), dof)
    end
    αs, βs = _dirichlet_stick_params(α)
    S = Vector{T}(undef, K)
    acc = zero(T)
    @inbounds for i in K:-1:1
        acc += T(x[i])
        S[i] = acc
    end
    out = Vector{T}(undef, dof)
    @inbounds for i in 1:dof
        si = S[i]
        zi = iszero(_primal_val(si)) ? zero(T) : clamp(T(x[i]) / si, zero(T), one(T))
        ci = iszero(_primal_val(si)) ? one(T) : clamp(S[i + 1] / si, zero(T), one(T))
        p, q = _mt_beta_tails(αs[i], βs[i], zi, ci)
        out[i] = _mt_logit_of_tails(p, q)
    end
    return out
end

function _dirichlet_from_stdlogistic_vec(α::AbstractVector, l::AbstractVector)
    K = length(α)
    dof = max(K - 1, 0)
    T = float(promote_type(eltype(α), eltype(l)))
    K == 0 && return T[]
    K == 1 && return T[one(T)]
    if any(isnan, l) || !all(_ispos_real ∘ _primal_val, α)
        return fill(T(NaN), K)
    end
    αs, βs = _dirichlet_stick_params(α)
    out = Vector{T}(undef, K)
    rem = one(T)
    @inbounds for i in 1:dof
        li = T(l[i])
        zi, ri = _mt_beta_quantiles(αs[i], βs[i], logistic(li), logistic(-li))
        out[i] = rem * zi
        rem *= ri
    end
    @inbounds out[K] = rem
    return out
end

function _dirichlet_batched_to_stdlogistic(α::AbstractVector, X::AbstractArray)
    X isa AbstractVector && return _dirichlet_to_stdlogistic_vec(α, X)
    K = length(α)
    dof = max(K - 1, 0)
    T = float(promote_type(eltype(α), eltype(X)))
    trail = Base.tail(size(X))
    Xc = reshape(X, K, :)
    out = Array{T}(undef, dof, size(Xc, 2))
    @inbounds for j in axes(Xc, 2)
        out[:, j] .= _dirichlet_to_stdlogistic_vec(α, @view(Xc[:, j]))
    end
    return reshape(out, dof, trail...)
end

function _dirichlet_batched_from_stdlogistic(α::AbstractVector, L::AbstractArray)
    L isa AbstractVector && return _dirichlet_from_stdlogistic_vec(α, L)
    K = length(α)
    dof = max(K - 1, 0)
    T = float(promote_type(eltype(α), eltype(L)))
    trail = Base.tail(size(L))
    Lc = reshape(L, dof, :)
    out = Array{T}(undef, K, size(Lc, 2))
    @inbounds for j in axes(Lc, 2)
        out[:, j] .= _dirichlet_from_stdlogistic_vec(α, @view(Lc[:, j]))
    end
    return reshape(out, K, trail...)
end
