# Pure-Julia RNG-respecting samplers for parametric distributions (no Distributions.jl dependency)

@inline _sampler_float(::Type{T}) where {T<:AbstractFloat} = T
@inline _sampler_float(::Type) = Float64

@inline function _rand_gamma(rng::AbstractRNG, ::Type{T}, k::Real, σ::Real = 1) where {T}
    (_ispos_real(k) && _ispos_real(σ)) ||
        throw(DomainError((k, σ), "Gamma parameters (k, σ) must be positive and finite"))
    FT = _sampler_float(T)
    rng isa ConstantRNG && return FT(k) * FT(σ)
    W = promote_type(FT, Float64)
    return convert(FT, W(σ) * exp(_log_gamma_any(rng, W(k))))
end

@inline function _rand_invgamma(rng::AbstractRNG, ::Type{T}, k::Real, σ::Real = 1) where {T}
    (_ispos_real(k) && _ispos_real(σ)) ||
        throw(DomainError((k, σ), "InverseGamma parameters (k, σ) must be positive and finite"))
    FT = _sampler_float(T)
    rng isa ConstantRNG && return FT(σ) / max(FT(k), FT(0.5))
    W = promote_type(FT, Float64)
    return convert(FT, W(σ) * exp(-_log_gamma_any(rng, W(k))))
end

@inline function _rand_chisq(rng::AbstractRNG, ::Type{T}, ν::Real) where {T}
    _ispos_real(ν) || throw(DomainError(ν, "ChiSq degrees of freedom ν must be positive and finite"))
    FT = _sampler_float(T)
    rng isa ConstantRNG && return FT(ν)
    W = promote_type(FT, Float64)
    return convert(FT, 2 * exp(_log_gamma_any(rng, W(ν) / 2)))
end

@inline function _rand_chi(rng::AbstractRNG, ::Type{T}, ν::Real) where {T}
    return sqrt(_rand_chisq(rng, T, ν))
end

@inline function _rand_beta(rng::AbstractRNG, ::Type{T}, α::Real, β::Real) where {T}
    (_ispos_real(α) && _ispos_real(β)) ||
        throw(DomainError((α, β), "Beta shape parameters (α, β) must be positive and finite"))
    FT = _sampler_float(T)
    rng isa ConstantRNG && return FT(α / (α + β))
    W = promote_type(FT, Float64)
    la = _log_gamma_any(rng, W(α))
    lb = _log_gamma_any(rng, W(β))
    return convert(FT, logistic(la - lb))
end

@inline function _rand_beta_open(rng::AbstractRNG, ::Type{T}, α::Real, β::Real) where {T}
    FT = _sampler_float(T)
    b = _rand_beta(rng, FT, α, β)
    return clamp(b, nextfloat(zero(FT)), prevfloat(one(FT)))
end

@inline function _rand_fdist(rng::AbstractRNG, ::Type{T}, ν1::Real, ν2::Real) where {T}
    (_ispos_real(ν1) && _ispos_real(ν2)) ||
        throw(DomainError((ν1, ν2), "SnedecorF degrees of freedom (ν1, ν2) must be positive and finite"))
    FT = _sampler_float(T)
    rng isa ConstantRNG && return one(FT)
    W = promote_type(FT, Float64)
    la = _log_gamma_any(rng, W(ν1) / 2)
    lb = _log_gamma_any(rng, W(ν2) / 2)
    return convert(FT, (W(ν2) / W(ν1)) * exp(la - lb))
end

@inline function _rand_tdist(rng::AbstractRNG, ::Type{T}, ν::Real) where {T}
    _ispos_real(ν) || throw(DomainError(ν, "StudentT degrees of freedom ν must be positive and finite"))
    FT = _sampler_float(T)
    rng isa ConstantRNG && return zero(FT)
    z = randn(rng, FT)
    w = _rand_chisq(rng, FT, ν)
    return z * sqrt(FT(ν) / w)
end

# Lewandowski, Kurowicka & Joe (2009), Eq. (17): log normalizing constant of LKJ(k, η)
function _lkj_logc0(k::Integer, η::Real)
    T = float(promote_type(typeof(k), typeof(η)))
    k > 1 || return zero(T)
    h = T(1 // 2)
    α = T(η) + h * k - one(T)
    loginvconst =
        (2 * T(η) + k - 3) * T(logtwo) +
        (T(logπ) / 4) * (k * (k - 1) - 2) +
        logbeta(α, α) -
        (k - 2) * loggamma(T(η) + h * (k - 1))
    @inbounds for j in 2:(k - 1)
        loginvconst += loggamma(T(η) + h * (k - 1 - j))
    end
    return -loginvconst
end

# Direct O(k²) canonical partial-correlation Cholesky sampler (Stan's lkj_corr_cholesky_rng, no matrix Cholesky needed)
function _rand_lkj_cholesky(rng::AbstractRNG, ::Type{T}, k::Integer, η::Real) where {T}
    (k >= 0 && _ispos_real(η)) ||
        throw(DomainError((k, η), "LKJCholesky requires integer k ≥ 0 and η > 0"))
    FT = _sampler_float(T)
    if rng isa ConstantRNG
        return Cholesky(UpperTriangular(Matrix{FT}(I, k, k)), 'U', 0)
    end
    U = zeros(FT, k, k)
    k == 0 && return Cholesky(UpperTriangular(U), 'U', 0)
    U[1, 1] = one(FT)
    @inbounds for j in 2:k
        r = one(FT)
        for i in 1:(j - 1)
            α_i = float(η) + (k - 1 - i) / 2
            b_ij = _rand_beta_open(rng, FT, α_i, α_i)
            c_ij = 2 * b_ij - one(FT)
            U[i, j] = c_ij * r
            r *= sqrt(max(floatmin(FT), 4 * b_ij * (one(FT) - b_ij)))
        end
        U[j, j] = r
    end
    return Cholesky(UpperTriangular(U), 'U', 0)
end

# Poisson sampler: Knuth exponential-sum for λ < 30; Hörmann (1993) PTRS transformed rejection for λ ≥ 30
function _rand_poisson(rng::AbstractRNG, λ_in::Real)::Int
    _isnonneg_real(λ_in) ||
        throw(DomainError(λ_in, "Poisson rate λ must be non-negative and finite"))
    λ = Float64(λ_in)
    iszero(λ) && return 0
    rng isa ConstantRNG && return trunc(Int, floor(λ))
    if λ < 30.0
        s = 0.0
        k = 0
        while true
            s += randexp(rng, Float64)
            s > λ && return k
            k += 1
        end
    end
    sλ = sqrt(λ)
    b = 0.931 + 2.53 * sλ
    a = -0.059 + 0.02483 * b
    invα = 1.1239 + 1.1328 / (b - 3.4)
    vr = 0.9277 - 3.6224 / (b - 2.0)
    logλ = log(λ)
    while true
        u = rand(rng, Float64) - 0.5
        v = rand(rng, Float64)
        us = 0.5 - abs(u)
        k_f = floor((2.0 * a / us + b) * u + λ + 0.43)
        if us >= 0.07 && v <= vr && k_f >= 0.0
            return trunc(Int, k_f)
        end
        k_f < 0.0 && continue
        (us < 0.013 && v > us) && continue
        k = trunc(Int, k_f)
        if log(v * invα / (a / (us * us) + b)) <= k * logλ - λ - loggamma(k + 1.0)
            return k
        end
    end
end

# Relles (1972) / Knuth recursive Beta-median binomial helper (0 ≤ p ≤ 1, n ≥ 0)
function _binom_inner(rng::AbstractRNG, n::Int, p::Float64)::Int
    p > 0.5 && return n - _binom_inner(rng, n, 1.0 - p)
    (n <= 0 || p <= 0.0) && return 0
    if n * p < 25.0
        neg_log1mp = -log1p(-p)
        k = 0
        pos = 0
        cap = Float64(n + 1)
        while true
            step = trunc(Int, floor(min(cap, randexp(rng, Float64) / neg_log1mp))) + 1
            pos += step
            pos > n && return k
            k += 1
        end
    end
    m = (n + 1) >> 1
    b = _rand_beta(rng, Float64, m, n - m + 1)
    if b >= p
        return iszero(b) ? 0 : _binom_inner(rng, m - 1, min(1.0, p / b))
    else
        denom = 1.0 - b
        return denom <= 0.0 ? n : (m + _binom_inner(rng, n - m, clamp((p - b) / denom, 0.0, 1.0)))
    end
end

function _rand_binomial(rng::AbstractRNG, n_in::Real, p_in::Real)::Int
    (_isnonneg_int(n_in) && n_in <= typemax(Int) && _isfinite_real(p_in) && 0 <= p_in <= 1) ||
        throw(DomainError((n_in, p_in), "Binomial requires integer 0 ≤ n ≤ typemax(Int) and p ∈ [0, 1]"))
    n = trunc(Int, n_in)
    p = Float64(p_in)
    (n == 0 || iszero(p)) && return 0
    isone(p) && return n
    rng isa ConstantRNG && return round(Int, n * p)
    return _binom_inner(rng, n, p)
end

# Sequential conditional-binomial Multinomial sampler into preallocated `out`
function _rand_multinomial!(
    out::AbstractVector{Int},
    rng::AbstractRNG,
    n::Int,
    probs::AbstractVector{<:Real},
)
    k = length(probs)
    length(out) == k || throw(DimensionMismatch("Multinomial output length mismatch"))
    fill!(out, 0)
    (n == 0 || k == 0) && return out
    rem_p = 0.0
    @inbounds for j in eachindex(probs)
        pj = Float64(probs[j])
        (isfinite(pj) && pj >= 0.0) ||
            throw(DomainError(probs, "Multinomial probabilities must be finite and non-negative"))
        rem_p += pj
    end
    rem_p > 0.0 || throw(DomainError(probs, "Multinomial probabilities must have positive sum"))
    rem_n = n
    @inbounds for j in 1:(k - 1)
        rem_n <= 0 && break
        pj = Float64(probs[j])
        if pj > 0.0
            if pj >= rem_p
                out[j] = rem_n
                rem_n = 0
                break
            end
            cj = _rand_binomial(rng, rem_n, clamp(pj / rem_p, 0.0, 1.0))
            out[j] = cj
            rem_n -= cj
            rem_p = max(0.0, rem_p - pj)
        end
    end
    if rem_n > 0
        @inbounds out[k] = rem_n
    end
    return out
end

# NegativeBinomial sampler (MeasureTheory convention: count probability p_succ ∈ [0, 1), mean r * p_succ / (1 - p_succ))
function _rand_negbinom(rng::AbstractRNG, r::Real, p_succ::Real)::Int
    (_ispos_real(r) && _isfinite_real(p_succ) && 0 <= p_succ < 1) ||
        throw(DomainError((r, p_succ), "NegativeBinomial requires r > 0 and p ∈ [0, 1)"))
    iszero(p_succ) && return 0
    mean_rate = Float64(p_succ) / (1.0 - Float64(p_succ))
    rng isa ConstantRNG && return trunc(Int, floor(Float64(r) * mean_rate))
    λ = _rand_gamma(rng, Float64, Float64(r), mean_rate)
    return _rand_poisson(rng, λ)
end

function _rand_negbinom_mean(rng::AbstractRNG, r::Real, λ_mean::Real)::Int
    (_ispos_real(r) && _isnonneg_real(λ_mean)) ||
        throw(DomainError((r, λ_mean), "NegativeBinomial requires r > 0 and mean λ ≥ 0"))
    iszero(λ_mean) && return 0
    rng isa ConstantRNG && return trunc(Int, floor(Float64(λ_mean)))
    λ = _rand_gamma(rng, Float64, Float64(r), Float64(λ_mean) / Float64(r))
    return _rand_poisson(rng, λ)
end

# Hypergeometric sampler without replacement (ns successes, nf failures, n draws)
function _rand_hypergeometric(rng::AbstractRNG, ns::Int, nf::Int, n::Int)::Int
    tot = ns + nf
    (n == 0 || ns == 0) && return 0
    nf == 0 && return n
    n == tot && return ns
    if n > (tot >> 1)
        return ns - _rand_hypergeometric(rng, ns, nf, tot - n)
    end
    if n <= 64
        rem_s = ns
        rem_tot = tot
        hits = 0
        @inbounds for _ in 1:n
            if rand(rng, Float64) * rem_tot < rem_s
                hits += 1
                rem_s -= 1
                rem_s == 0 && break
            end
            rem_tot -= 1
        end
        return hits
    end
    return invsmf(Hypergeometric(ns, nf, n), rand(rng, Float64))
end
