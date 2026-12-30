# Closed-form convolutions for exponential-family & Gaussian distributions

# 1. Gamma & Exponential (sums with common scale / rate add shapes)
_gamma_shape_scale(::Gamma{()}) = (1, 1)
_gamma_shape_scale(d::Gamma{(:k,)}) = (d.k, one(d.k))
_gamma_shape_scale(d::Gamma{(:k, :σ)}) = (d.k, d.σ)
_gamma_shape_scale(d::Gamma{(:k, :λ)}) = (d.k, inv(d.λ))
_gamma_shape_scale(d::Gamma{(:k, :logσ)}) = (d.k, exp(d.logσ))
_gamma_shape_scale(d::Gamma{(:k, :logλ)}) = (d.k, exp(-d.logλ))
_gamma_shape_scale(d::Gamma{(:μ, :ϕ)}) = (inv(d.ϕ), d.μ * d.ϕ)

_gamma_shape_scale(::Exponential{()}) = (1, 1)
_gamma_shape_scale(d::Exponential{(:β,)}) = (1, d.β)
_gamma_shape_scale(d::Exponential{(:logβ,)}) = (1, exp(d.logβ))
_gamma_shape_scale(d::Exponential{(:λ,)}) = (1, inv(d.λ))
_gamma_shape_scale(d::Exponential{(:logλ,)}) = (1, exp(-d.logλ))

_gamma_rate_if_direct(d::Gamma{(:k, :λ)}) = d.λ
_gamma_rate_if_direct(d::Exponential{(:λ,)}) = d.λ
_gamma_rate_if_direct(_) = nothing

_gamma_logscale(d::Gamma{(:k, :logσ)}) = (d.k, d.logσ)
_gamma_logscale(d::Exponential{(:logβ,)}) = (1, d.logβ)
_gamma_logscale(_) = nothing

_gamma_lograte(d::Gamma{(:k, :logλ)}) = (d.k, d.logλ)
_gamma_lograte(d::Exponential{(:logλ,)}) = (1, d.logλ)
_gamma_lograte(_) = nothing

@inline _pos_finite(x) = isfinite(x) && x > zero(x)

function _convolve_gamma_like(μ, ν)
    if μ isa Union{Gamma{()},Gamma{(:k,)},Exponential{()}} &&
       ν isa Union{Gamma{()},Gamma{(:k,)},Exponential{()}}
        k1, _ = _gamma_shape_scale(μ)
        k2, _ = _gamma_shape_scale(ν)
        return Gamma((k = k1 + k2,))
    end
    ls1, ls2 = _gamma_logscale(μ), _gamma_logscale(ν)
    if ls1 !== nothing && ls2 !== nothing
        (k1, lσ1), (k2, lσ2) = ls1, ls2
        return (_same_param(lσ1, lσ2) && isfinite(lσ1)) ? Gamma((k = k1 + k2, logσ = lσ1)) :
               Convolution(μ, ν)
    end
    lr1, lr2 = _gamma_lograte(μ), _gamma_lograte(ν)
    if lr1 !== nothing && lr2 !== nothing
        (k1, lλ1), (k2, lλ2) = lr1, lr2
        return (_same_param(lλ1, lλ2) && isfinite(lλ1)) ? Gamma((k = k1 + k2, logλ = lλ1)) :
               Convolution(μ, ν)
    end
    λ1 = _gamma_rate_if_direct(μ)
    λ2 = _gamma_rate_if_direct(ν)
    if λ1 !== nothing && λ2 !== nothing
        k1, _ = _gamma_shape_scale(μ)
        k2, _ = _gamma_shape_scale(ν)
        return (_same_param(λ1, λ2) && _pos_finite(λ1)) ? Gamma((k = k1 + k2, λ = λ1)) :
               Convolution(μ, ν)
    end
    k1, σ1 = _gamma_shape_scale(μ)
    k2, σ2 = _gamma_shape_scale(ν)
    return (_same_param(σ1, σ2) && _pos_finite(σ1)) ? Gamma((k = k1 + k2, σ = σ1)) :
           Convolution(μ, ν)
end

convolve(μ::Gamma, ν::Gamma) = _convolve_gamma_like(μ, ν)
convolve(μ::Exponential, ν::Exponential) = _convolve_gamma_like(μ, ν)
convolve(μ::Gamma, ν::Exponential) = _convolve_gamma_like(μ, ν)
convolve(μ::Exponential, ν::Gamma) = _convolve_gamma_like(μ, ν)
convolve(μ::ChiSq, ν::ChiSq) =
    (_pos_finite(μ.ν) && _pos_finite(ν.ν)) ? ChiSq(μ.ν + ν.ν) : Convolution(μ, ν)

# 2. Binomial & Bernoulli (sums with common success probability add trial counts)
_binom_trials_prob(::Bernoulli{()}) = (1, 0.5)
_binom_trials_prob(d::Bernoulli{(:p,)}) = (1, d.p)
_binom_trials_prob(d::Bernoulli{(:logitp,)}) = (1, logistic(d.logitp))
_binom_trials_prob(d::Bernoulli{(:probitp,)}) = (1, Φ(d.probitp))
_binom_trials_prob(::Binomial{()}) = (1, 0.5)
_binom_trials_prob(d::Binomial{(:n, :p)}) = (d.n, d.p)
_binom_trials_prob(d::Binomial{(:n, :logitp)}) = (d.n, logistic(d.logitp))
_binom_trials_prob(d::Binomial{(:n, :probitp)}) = (d.n, Φ(d.probitp))

_binom_logitp(d::Bernoulli{(:logitp,)}) = d.logitp
_binom_logitp(d::Binomial{(:n, :logitp)}) = d.logitp
_binom_logitp(_) = nothing

_binom_probitp(d::Bernoulli{(:probitp,)}) = d.probitp
_binom_probitp(d::Binomial{(:n, :probitp)}) = d.probitp
_binom_probitp(_) = nothing

_has_finite_link_prob(d::Bernoulli{(:logitp,)}) = isfinite(d.logitp)
_has_finite_link_prob(d::Bernoulli{(:probitp,)}) = isfinite(d.probitp)
_has_finite_link_prob(d::Binomial{(:n, :logitp)}) = isfinite(d.logitp)
_has_finite_link_prob(d::Binomial{(:n, :probitp)}) = isfinite(d.probitp)
_has_finite_link_prob(_) = false

function _convolve_binomial_like(μ, ν)
    n1, p1 = _binom_trials_prob(μ)
    n2, p2 = _binom_trials_prob(ν)
    η1, η2 = _binom_logitp(μ), _binom_logitp(ν)
    if η1 !== nothing && η2 !== nothing
        return _same_param(η1, η2) ? Binomial((n = n1 + n2, logitp = η1)) : Convolution(μ, ν)
    end
    z1, z2 = _binom_probitp(μ), _binom_probitp(ν)
    if z1 !== nothing && z2 !== nothing
        return _same_param(z1, z2) ? Binomial((n = n1 + n2, probitp = z1)) : Convolution(μ, ν)
    end
    if (_has_finite_link_prob(μ) || _has_finite_link_prob(ν)) &&
       !(zero(p1) < p1 < one(p1) && zero(p2) < p2 < one(p2))
        return Convolution(μ, ν)
    end
    return _same_param(p1, p2) ? Binomial(n1 + n2, p1) : Convolution(μ, ν)
end

convolve(μ::Binomial, ν::Binomial) = _convolve_binomial_like(μ, ν)
convolve(μ::Bernoulli, ν::Bernoulli) = _convolve_binomial_like(μ, ν)
convolve(μ::Binomial, ν::Bernoulli) = _convolve_binomial_like(μ, ν)
convolve(μ::Bernoulli, ν::Binomial) = _convolve_binomial_like(μ, ν)

# 3. NegativeBinomial (sums with common failure/success probability add r)
_negbin_prob(d::NegativeBinomial{(:r, :p)}) = d.p
_negbin_prob(d::NegativeBinomial{(:r, :logitp)}) = logistic(d.logitp)
_negbin_prob(d::NegativeBinomial{(:r, :λ)}) = d.λ / (d.r + d.λ)
_negbin_prob(d::NegativeBinomial{(:r, :logλ)}) = logistic(d.logλ - log(d.r))

_has_finite_negbin_link(d::NegativeBinomial{(:r, :logitp)}) = isfinite(d.logitp)
_has_finite_negbin_link(d::NegativeBinomial{(:r, :logλ)}) = isfinite(d.logλ)
_has_finite_negbin_link(_) = false

function convolve(μ::NegativeBinomial, ν::NegativeBinomial)
    if μ isa NegativeBinomial{(:r, :p)} && ν isa NegativeBinomial{(:r, :p)}
        return _same_param(μ.p, ν.p) ? NegativeBinomial((r = μ.r + ν.r, p = μ.p)) :
               Convolution(μ, ν)
    elseif μ isa NegativeBinomial{(:r, :logitp)} && ν isa NegativeBinomial{(:r, :logitp)}
        return _same_param(μ.logitp, ν.logitp) ?
               NegativeBinomial((r = μ.r + ν.r, logitp = μ.logitp)) : Convolution(μ, ν)
    elseif μ isa NegativeBinomial{(:r, :λ)} && ν isa NegativeBinomial{(:r, :λ)}
        if !(_pos_finite(μ.r) && _pos_finite(ν.r) && isfinite(μ.λ) && isfinite(ν.λ) &&
             μ.λ >= zero(μ.λ) && ν.λ >= zero(ν.λ))
            return Convolution(μ, ν)
        end
        lhs, rhs = μ.λ * ν.r, ν.λ * μ.r
        same_ratio = (isfinite(lhs) && isfinite(rhs)) ? _same_param(lhs, rhs) :
                     _same_param(μ.λ / μ.r, ν.λ / ν.r)
        return same_ratio ? NegativeBinomial((r = μ.r + ν.r, λ = μ.λ + ν.λ)) :
               Convolution(μ, ν)
    elseif μ isa NegativeBinomial{(:r, :logλ)} && ν isa NegativeBinomial{(:r, :logλ)}
        (_pos_finite(μ.r) && _pos_finite(ν.r)) || return Convolution(μ, ν)
        if isinf(μ.logλ) && signbit(μ.logλ) && isinf(ν.logλ) && signbit(ν.logλ)
            return _same_param(μ.logλ, ν.logλ) ?
                   NegativeBinomial((r = μ.r + ν.r, logλ = LogExpFunctions.logaddexp(μ.logλ, ν.logλ))) :
                   Convolution(μ, ν)
        end
        (isfinite(μ.logλ) && isfinite(ν.logλ)) || return Convolution(μ, ν)
        lr1, lr2 = log(μ.r), log(ν.r)
        d1, d2 = μ.logλ - lr1, ν.logλ - lr2
        sc = max(one(d1), abs(μ.logλ), abs(lr1), abs(ν.logλ), abs(lr2))
        return _same_param_ulp(d1, d2, sc) ?
               NegativeBinomial((r = μ.r + ν.r, logλ = LogExpFunctions.logaddexp(μ.logλ, ν.logλ))) :
               Convolution(μ, ν)
    end
    p1, p2 = _negbin_prob(μ), _negbin_prob(ν)
    if (_has_finite_negbin_link(μ) || _has_finite_negbin_link(ν)) &&
       !(zero(p1) < p1 < one(p1) && zero(p2) < p2 < one(p2))
        return Convolution(μ, ν)
    end
    return _same_param(p1, p2) ? NegativeBinomial((r = μ.r + ν.r, p = p1)) : Convolution(μ, ν)
end

_geom_as_negbin(::Geometric{()}) = NegativeBinomial((r = 1, p = 0.5))
_geom_as_negbin(d::Geometric{(:p,)}) = NegativeBinomial((r = 1, p = d.p))
_geom_as_negbin(d::Geometric{(:logitp,)}) = NegativeBinomial((r = 1, logitp = d.logitp))
_geom_as_negbin(d::Geometric{(:probitp,)}) = NegativeBinomial((r = 1, p = Φ(d.probitp)))
_geom_as_negbin(d::Geometric{(:μ,)}) = NegativeBinomial((r = 1, λ = d.μ))
_geom_as_negbin(d::Geometric{(:logμ,)}) = NegativeBinomial((r = 1, logλ = d.logμ))

@inline _geom_saturated_probit(d::Geometric{(:probitp,)}) =
    isfinite(d.probitp) && !(zero(Φ(d.probitp)) < Φ(d.probitp) < one(Φ(d.probitp)))
@inline _geom_saturated_probit(_) = false

function convolve(μ::Geometric, ν::Geometric)
    (_geom_valid_params(μ) && _geom_valid_params(ν)) || return Convolution(μ, ν)
    if μ isa Geometric{(:probitp,)} && ν isa Geometric{(:probitp,)}
        (_same_param(μ.probitp, ν.probitp) && !_geom_saturated_probit(μ)) ||
            return Convolution(μ, ν)
        return NegativeBinomial((r = 2, p = Φ(μ.probitp)))
    end
    (_geom_saturated_probit(μ) || _geom_saturated_probit(ν)) && return Convolution(μ, ν)
    res = convolve(_geom_as_negbin(μ), _geom_as_negbin(ν))
    return res isa Convolution ? Convolution(μ, ν) : res
end
function convolve(μ::NegativeBinomial, ν::Geometric)
    (_geom_valid_params(ν) && !_geom_saturated_probit(ν)) || return Convolution(μ, ν)
    res = convolve(μ, _geom_as_negbin(ν))
    return res isa Convolution ? Convolution(μ, ν) : res
end
function convolve(μ::Geometric, ν::NegativeBinomial)
    (_geom_valid_params(μ) && !_geom_saturated_probit(μ)) || return Convolution(μ, ν)
    res = convolve(_geom_as_negbin(μ), ν)
    return res isa Convolution ? Convolution(μ, ν) : res
end

function convolve(μ::Skellam, ν::Skellam)
    (_skellam_valid_params(μ) && _skellam_valid_params(ν)) || return Convolution(μ, ν)
    if μ isa Skellam{(:logλ1, :logλ2)} && ν isa Skellam{(:logλ1, :logλ2)}
        return Skellam((
            logλ1 = LogExpFunctions.logaddexp(μ.logλ1, ν.logλ1),
            logλ2 = LogExpFunctions.logaddexp(μ.logλ2, ν.logλ2),
        ))
    end
    (a1, a2, _, _) = _skellam_rates(μ)
    (b1, b2, _, _) = _skellam_rates(ν)
    s1, s2 = a1 + b1, a2 + b2
    (isfinite(s1) && isfinite(s2)) || return Convolution(μ, ν)
    return Skellam(s1, s2)
end

# 4. Multivariate Normal (sums of independent full-rank MvNormals add means and covariances)
function convolve(μ::MvNormal, ν::MvNormal)
    m1, m2 = mean(μ), mean(ν)
    d = length(m1)
    d == length(m2) ||
        throw(DimensionMismatch("Cannot convolve MvNormals of dimensions $d and $(length(m2))"))
    m = m1 .+ m2
    all(isfinite, m) || return Convolution(μ, ν)
    only(supportdim(μ)) + only(supportdim(ν)) < d && return Convolution(μ, ν)
    Σ_mat = Matrix(cov(μ)) .+ Matrix(cov(ν))
    all(isfinite, Σ_mat) || return Convolution(μ, ν)
    Σ_sum = Symmetric(Σ_mat)
    C = cholesky(Σ_sum; check = false)
    LinearAlgebra.issuccess(C) || return Convolution(μ, ν)
    if d > 0
        R = float(MeasureBase._logd_realtype(eltype(Σ_mat)))
        max_sd = maximum(i -> sqrt(max(zero(eltype(Σ_mat)), Σ_mat[i, i])), 1:d)
        min_piv = minimum(i -> C.U[i, i], 1:d)
        min_piv > sqrt(R(64) * d * eps(R)) * max_sd || return Convolution(μ, ν)
    end
    return MvNormal((μ = m, Σ = C))
end
