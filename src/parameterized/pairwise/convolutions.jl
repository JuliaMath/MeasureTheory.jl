# Closed forms of `convolve(μ, ν)`, the distribution of the sum of two independent variates
#
# Many families are closed under sums as long as a scale or a probability is the same. `common_scale` and `common_prob`
# find it. If there's none, or if a parameter is out of its domain, the result is a `Convolution`.

_equal_field(a, b) = _same_param(getfield(a, 1), getfield(b, 1)) ? a : nothing

"The scale of both `a` and `b`, in the form that they're given in if it's the same, or `nothing` if they differ"
common_scale(a::UnitScale, ::UnitScale) = a
common_scale(a::Scale, b::Scale) = _equal_field(a, b)
common_scale(a::Rate, b::Rate) = _equal_field(a, b)
common_scale(a::LogScale, b::LogScale) = _equal_field(a, b)
common_scale(a::LogRate, b::LogRate) = _equal_field(a, b)
function common_scale(a, b)
    c = common_scale(map(Scale, promote(float(scalevalue(a)), scalevalue(b)))...)
    # Scales that are different can both overflow or underflow
    return c === nothing || !_ispos_real(c.σ) ? nothing : c
end

"The same for probabilities"
common_prob(a::FairCoin, ::FairCoin) = a
common_prob(a::Prob, b::Prob) = _equal_field(a, b)
common_prob(a::LogOdds, b::LogOdds) = _equal_field(a, b)
common_prob(a::Probit, b::Probit) = _equal_field(a, b)
common_prob(a::Odds, b::Odds) = _equal_field(a, b)
function common_prob(a, b)
    c = common_prob(map(Prob, promote(float(prob(a)), prob(b)))...)
    return c === nothing || !_isopen_unit(c.p) ? nothing : c
end

_combined(f::F, c, μ, ν) where {F} = c === nothing || !valid_params(μ) || !valid_params(ν) ? Convolution(μ, ν) : f(c)

const GammaLike = Union{Exponential,Gamma}

convolve(μ::GammaLike, ν::GammaLike) =
    _combined(s -> with_scale(Gamma, shapeof(μ) + shapeof(ν), s), common_scale(scaleof(μ), scaleof(ν)), μ, ν)
convolve(μ::ChiSq, ν::ChiSq) = _combined(ChiSq, μ.ν + ν.ν, μ, ν)

const BinomialLike = Union{Bernoulli,Binomial}
_trials(::Bernoulli) = 1

function convolve(μ::BinomialLike, ν::BinomialLike)
    return _combined(common_prob(probof(μ), probof(ν)), μ, ν) do s
        with_prob(Binomial, _trials(μ) + _trials(ν), s)
    end
end

const NegativeBinomialLike = Union{Geometric,NegativeBinomial}
_stops(::Geometric) = 1
_stops(d::NegativeBinomial) = d.r

function convolve(μ::NegativeBinomialLike, ν::NegativeBinomialLike)
    return _combined(common_prob(probof(μ), probof(ν)), μ, ν) do s
        with_prob(NegativeBinomial, _stops(μ) + _stops(ν), s)
    end
end

# Here the log-odds have rounding errors
function convolve(μ::NegativeBinomial{(:r, :logλ)}, ν::NegativeBinomial{(:r, :logλ)})
    ημ, ην = probof(μ).logitp, probof(ν).logitp
    terms = map(abs, (one(ημ), μ.logλ, ν.logλ, log(μ.r), log(ν.r)))
    c = _same_param(ημ, ην) || _same_param_ulp(ημ, ην, max(terms...)) ? μ.r + ν.r : nothing
    return _combined(r -> NegativeBinomial((r = r, logλ = LogExpFunctions.logaddexp(μ.logλ, ν.logλ))), c, μ, ν)
end

convolve(μ::Poisson, ν::Poisson) = _combined(λ -> Poisson(λ), mean(μ) + mean(ν), μ, ν)

const SkellamLike = Union{Poisson,Skellam}
_skellam_rates(d::Poisson) = (λ = _rate(d); (λ, zero(λ)))

convolve(μ::SkellamLike, ν::SkellamLike) =
    _combined(λs -> Skellam(λs...), map(+, _skellam_rates(μ), _skellam_rates(ν)), μ, ν)
function convolve(μ::Skellam{(:logλ1, :logλ2)}, ν::Skellam{(:logλ1, :logλ2)})
    logλs = map(LogExpFunctions.logaddexp, values(paramsof(μ)), values(paramsof(ν)))
    return _combined(logλs -> Skellam(NamedTuple{(:logλ1, :logλ2)}(logλs)), logλs, μ, ν)
end

# Multivariate Normal (sums of independent full-rank MvNormals add means and covariances)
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
