# Pure-Julia RNG-respecting samplers for parametric distributions (no Distributions.jl dependency)

# These draws are made with at least the precision of Float64, and converted at the end

@inline function _rand_gamma(rng::AbstractRNG, ::Type{T}, k::Real, σ::Real = true) where {T<:AbstractFloat}
    W = promote_type(T, Float64)
    return convert(T, W(σ) * _gamma_any(rng, W(k)))
end

@inline _rand_chisq(rng::AbstractRNG, ::Type{T}, ν::Real) where {T<:AbstractFloat} = _rand_gamma(rng, T, ν / 2, 2)

@inline function _rand_gamma_ratio(rng::AbstractRNG, ::Type{T}, a::Real, b::Real) where {T<:AbstractFloat}
    W = promote_type(T, Float64)
    return convert(T, _gamma_ratio(rng, W(a), W(b)))
end

@inline _rand_chi(rng::AbstractRNG, ::Type{T}, ν) where {T<:AbstractFloat} = sqrt(_rand_chisq(rng, T, ν))

@inline function _rand_beta(rng::AbstractRNG, ::Type{T}, α::Real, β::Real) where {T<:AbstractFloat}
    W = promote_type(T, Float64)
    return convert(T, inv(1 + _gamma_ratio(rng, W(β), W(α))))
end

@inline function _rand_beta_open(rng::AbstractRNG, ::Type{T}, α::Real, β::Real) where {T<:AbstractFloat}
    b = _rand_beta(rng, T, α, β)
    return clamp(b, nextfloat(zero(b)), prevfloat(one(b)))
end

@inline function _rand_tdist(rng::AbstractRNG, ::Type{T}, ν::Real) where {T<:AbstractFloat}
    W = promote_type(T, Float64)
    return convert(T, randn(rng, W) / sqrt(_rand_chisq(rng, W, ν) / W(ν)))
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

# The onion method. In the upper factor, each column is a unit vector. Its last entry `u` is positive, with a beta
# distribution for `u^2`, and the direction of the others is uniform. So the column is a vector of normal variates and the
# square root of a chi-squared variate, scaled to norm 1.
function _rand_lkj_cholesky(rng::AbstractRNG, ::Type{T}, k::Integer, η::Real) where {T<:AbstractFloat}
    U = zeros(T, k, k)
    for j in 1:k
        s = zero(T)
        for i in 1:(j - 1)
            z = randn(rng, T)
            @inbounds U[i, j] = z
            s += z^2
        end
        # `max` keeps `u` positive for a tiny `η`
        g = max(_rand_chisq(rng, T, 2 * η + (k - j)), floatmin(T))
        c = inv(sqrt(s + g))
        for i in 1:(j - 1)
            @inbounds U[i, j] = clamp(U[i, j] * c, -prevfloat(one(T)), prevfloat(one(T)))
        end
        U[j, j] = j == 1 ? one(T) : sqrt(g) * c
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

# Given the counts of the categories before it, each count is binomial. Category `i` has the probability
# `weight(i) / total`.
function _rand_multinomial!(weight::F, rng::AbstractRNG, x::AbstractVector{Int}, n::Int, total::Float64) where {F}
    fill!(x, 0)
    last_possible = firstindex(x)
    for i in eachindex(x)
        iszero(n) && return x
        w = weight(i)
        iszero(w) && continue
        x[i] = _rand_binomial(rng, n, min(w / total, 1.0))
        n -= x[i]
        total = max(total - w, 0.0)
        last_possible = i
    end
    # Because of rounding, some can be left
    iszero(n) || (x[last_possible] += n)
    return x
end

# The most likely category, as in `testvalue`
function _rand_multinomial!(weight::F, ::ConstantRNG, x::AbstractVector{Int}, n::Int, total::Float64) where {F}
    fill!(x, 0)
    isempty(x) || (x[argmax(weight, eachindex(x))] = n)
    return x
end

"""
    _rand_columns(draw!, ctx, sz, T, sz_variate)

`sz` draws of a measure whose variates are arrays of size `sz_variate`, from a function `draw!(rng, x)` that writes one of
them
"""
function _rand_columns(draw!::F, ctx, sz, ::Type{T}, sz_variate) where {F,T}
    batch = MeasureBase.asnonstatic(sz)
    X = Array{T}(undef, sz_variate..., batch...)
    leading = map(_ -> Colon(), sz_variate)
    for i in CartesianIndices(batch)
        draw!(get_rng(ctx), view(X, leading..., i))
    end
    return MeasureBase._on_compute_unit(ctx, X)
end

# A mixture of Poissons with a gamma distributed rate. `odds` is the mean divided by `r`.
function _rand_negbinom(rng::AbstractRNG, r::Real, odds::Real)::Int
    return _rand_poisson(rng, _rand_gamma(rng, Float64, r, odds))
end

# The number of whole periods in an exponential waiting time with rate `γ`
@inline _rand_geometric(rng::AbstractRNG, γ::Real) = _to_int(floor(randexp(rng) / γ))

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
