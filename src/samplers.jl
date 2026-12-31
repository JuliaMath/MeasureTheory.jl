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

# The number of exponential waiting times that fit into `λ`
function _rand_small_poisson(rng, λ)
    k = -1
    while λ ≥ 0
        λ -= randexp(rng)
        k += 1
    end
    return k
end

function _rand_poisson(rng::AbstractRNG, λ::Real)
    _isnonneg_real(λ) || throw(DomainError(λ, "Poisson rate λ must be non-negative and finite"))
    return _rand_valid_poisson(rng, Float64(λ))
end

_rand_valid_poisson(::ConstantRNG, λ::Float64) = _to_int(λ)
function _rand_valid_poisson(rng::AbstractRNG, λ::Float64)
    λ < 10 && return _rand_small_poisson(rng, λ)
    return _rand_large_poisson(rng, λ)
end

# Ahrens and Dieter (1982), "Computer generation of Poisson deviates from modified normal distributions", for `λ ≥ 10`. Most
# of the time, rounding down a normal variate is all there is to do.
function _rand_large_poisson(rng, λ)
    s = sqrt(λ)
    g = λ + s * randn(rng, Float64)
    k = floor(g)
    k ≥ floor(λ - 1.1484) && return _to_int(k)
    if k ≥ 0
        u = rand(rng, Float64)
        6 * λ^2 * u ≥ (λ - k)^3 && return _to_int(k)
        logp, logq, q = _poisson_and_normal(λ, s, k)
        q * (1 - u) ≤ exp(logp - logq) && return _to_int(k)
    end
    # The probabilities that are higher than those of the rounded normal variate, from a double exponential distribution
    while true
        e = randexp(rng, Float64)
        u = 2 * rand(rng, Float64) - 1
        t = 1.8 + copysign(e, u)
        t > -0.6744 || continue
        k = floor(λ + s * t)
        logp, logq, q = _poisson_and_normal(λ, s, k)
        0.1069 / λ * abs(u) ≤ exp(logp + e) - q * exp(logq + e) && return _to_int(k)
    end
end

# The log of the probability of `k`, and `logq` and `q` with the probability `q * exp(logq)` of the rounded normal variate
@inline function _poisson_and_normal(λ, s, k)
    z = k + 1
    logp = k * log(λ / z) - (log(z) + log2π) / 2 + (z - λ) - _stirling_error(z)
    x2 = ((k - λ + 0.5) / s)^2
    b1 = 1 / (24 * λ)
    b2 = 0.3 * b1^2
    c3 = b1 * b2 / 7
    c2 = b2 - 15 * c3
    c1 = b1 - 6 * b2 + 45 * c3
    c0 = 1 - b1 + 3 * b2 - 15 * c3
    return (logp, -x2 / 2, evalpoly(x2, (c0, c1, c2, c3)) / (sqrt(2π) * s))
end

const _SMALL_STIRLING_ERRORS =
    ntuple(z -> Float64(loggamma(big(z)) - ((z - 0.5) * log(big(z)) - z + log(2 * big(π)) / 2)), 9)

# `loggamma(z)` minus Stirling's formula, for a positive integer
@inline function _stirling_error(z::Float64)
    return z < 10 ? (@inbounds _SMALL_STIRLING_ERRORS[unsafe_trunc(Int, z)]) : _stirling_series(z)
end

# The same for any `z ≥ 10`, with an error of less than 1e-12
@inline _stirling_series(z) = (r = inv(z); r * evalpoly(r^2, (1 / 12, -1 / 360, 1 / 1260, -1 / 1680)))

# The number of failures before a success has a geometric distribution
function _rand_small_binomial(rng, n, p)
    γ = -log1p(-p)
    successes = 0
    while true
        failures = _rand_geometric(rng, γ)
        failures ≥ n && return successes
        n -= failures + 1
        successes += 1
    end
end

function _rand_binomial(rng::AbstractRNG, n::Real, p::Real)
    (_isnonneg_int(n) && n ≤ typemax(Int) && _isfinite_real(p) && 0 ≤ p ≤ 1) ||
        throw(DomainError((n, p), "Binomial requires integer 0 ≤ n ≤ typemax(Int) and p ∈ [0, 1]"))
    return _rand_valid_binomial(rng, Int(n), Float64(p))
end

_rand_valid_binomial(::ConstantRNG, n::Int, p::Float64) = _to_int(round(n * p))
function _rand_valid_binomial(rng::AbstractRNG, n::Int, p::Float64)
    p > 0.5 && return n - _rand_valid_binomial(rng, n, 1 - p)
    (iszero(n) || iszero(p)) && return 0
    n * p < 10 && return _rand_small_binomial(rng, n, p)
    return _rand_large_binomial(rng, n, p)
end

# Hörmann (1993), "The generation of binomial random variates", for `n * p ≥ 10` and `p ≤ 1/2`. A uniform variate is
# transformed to one that's close to normal. For most of them, no probability has to be computed.
function _rand_large_binomial(rng, n, p)
    σ = sqrt(n * p * (1 - p))
    b = 1.15 + 2.53 * σ
    a = -0.0873 + 0.0248 * b + 0.01 * p
    v_sure = 0.92 - 4.2 / b
    while true
        u = rand(rng, Float64) - 0.5
        v = rand(rng, Float64)
        distance = 0.5 - abs(u)
        k = floor((2 * a / distance + b) * u + n * p + 0.5)
        0 ≤ k ≤ n || continue
        distance ≥ 0.07 && v ≤ v_sure && return _to_int(k)
        density = (2.83 + 5.1 / b) * σ / (a / distance^2 + b)
        log(v * density) ≤ _binomial_logratio(n, p, k, floor((Float64(n) + 1) * p)) && return _to_int(k)
    end
end

# The log of the probability of `k`, relative to the one of `m`
@inline function _binomial_logratio(n, p, k, m)
    # For a huge n the terms below cancel even for a typical draw.
    if n > 2.0^40
        return _log_binomial_term(float(n), k, p, 1 - p) - _log_binomial_term(float(n), m, p, 1 - p)
    end
    odds = p / (1 - p)
    zk, zm, yk, ym = k + 1, m + 1, n - k + 1, n - m + 1
    return (m + 0.5) * log(zm / (odds * ym)) + (Float64(n) + 1) * log(ym / yk) + (k + 0.5) * log(odds * yk / zk) +
           (_stirling_error(zm) + _stirling_error(ym) - _stirling_error(zk) - _stirling_error(yk))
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
    # Two nonnegative Int counts always fit in UInt together. When sampling
    # the complement it has fewer than n members, so it fits back in Int.
    tot = unsigned(ns) + unsigned(nf)
    (n == 0 || ns == 0) && return 0
    nf == 0 && return n
    n == tot && return ns
    if n > (tot >> 1)
        return ns - _rand_hypergeometric(rng, ns, nf, Int(tot - unsigned(n)))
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
            rem_tot -= one(rem_tot)
        end
        return hits
    end
    return invsmf(Hypergeometric(ns, nf, n), rand(rng, Float64))
end
