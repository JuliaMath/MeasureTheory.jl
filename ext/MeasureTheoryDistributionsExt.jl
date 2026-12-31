module MeasureTheoryDistributionsExt

using Distributions: Distributions
using LinearAlgebra: Symmetric
using LogExpFunctions: logistic
using MeasureBase: MeasureBase, AbstractMeasure, asmeasure, proxy, Φ
using Statistics: mean, cov
using MeasureTheory:
    MeasureTheory,
    distproxy,
    AffinePushfwd,
    Arcsine,
    Bernoulli,
    Beta,
    BetaBinomial,
    BetaPrime,
    Binomial,
    Categorical,
    Cauchy,
    Chi,
    ChiSq,
    CompoundNormal,
    Dirichlet,
    DirichletMultinomial,
    DiscreteUniform,
    Exponential,
    Frechet,
    Gamma,
    GeneralizedNormal,
    Geometric,
    Gumbel,
    Hypergeometric,
    InvChiSq,
    InverseGamma,
    InverseGaussian,
    InverseWishart,
    Kumaraswamy,
    Laplace,
    Logistic,
    LogNormal,
    LogitNormal,
    Multinomial,
    MvStudentT,
    NegativeBinomial,
    Normal,
    Pareto,
    Poisson,
    Rayleigh,
    ScaledInvChiSq,
    Skellam,
    SkewNormal,
    SnedecorF,
    StudentT,
    TriangularDist,
    Uniform,
    VonMises,
    Weibull,
    Wishart

const Dists = Distributions

MeasureTheory.iid(μ::Dists.Distribution) = MeasureTheory.iid(asmeasure(μ))
MeasureTheory.iid(μ::Dists.Distribution, n::Integer, ns::Integer...) = asmeasure(μ)^(n, ns...)

function MeasureTheory.distproxy(d::AbstractMeasure)
    if applicable(proxy, d)
        p = proxy(d)
        p !== d && return distproxy(p)
    end
    throw(MethodError(distproxy, (d,)))
end

MeasureTheory.distproxy(d::AffinePushfwd{(:μ,),M,<:Tuple{Real}}) where {M} =
    distproxy(parent(d)) + d.μ
MeasureTheory.distproxy(d::AffinePushfwd{(:σ,),M,<:Tuple{Real}}) where {M} =
    d.σ * distproxy(parent(d))
MeasureTheory.distproxy(d::AffinePushfwd{(:λ,),M,<:Tuple{Real}}) where {M} =
    inv(d.λ) * distproxy(parent(d))
MeasureTheory.distproxy(d::AffinePushfwd{(:μ, :σ),M,<:Tuple{Real,Real}}) where {M} =
    d.σ * distproxy(parent(d)) + d.μ
MeasureTheory.distproxy(d::AffinePushfwd{(:μ, :λ),M,<:Tuple{Real,Real}}) where {M} =
    inv(d.λ) * distproxy(parent(d)) + d.μ

MeasureTheory.distproxy(::Arcsine{()}) = Dists.Arcsine()
MeasureTheory.distproxy(d::Arcsine{(:a, :b)}) = Dists.Arcsine(d.a, d.b)

MeasureTheory.distproxy(::Bernoulli{()}) = Dists.Bernoulli(0.5)
MeasureTheory.distproxy(d::Bernoulli{(:p,)}) = Dists.Bernoulli(d.p)
MeasureTheory.distproxy(d::Bernoulli{(:logitp,)}) = Dists.Bernoulli(logistic(d.logitp))
MeasureTheory.distproxy(d::Bernoulli{(:probitp,)}) = Dists.Bernoulli(Φ(d.probitp))

MeasureTheory.distproxy(::Beta{()}) = Dists.Beta(1.0, 1.0)
MeasureTheory.distproxy(d::Beta{(:α,)}) = Dists.Beta(d.α, one(d.α))
MeasureTheory.distproxy(d::Beta{(:β,)}) = Dists.Beta(one(d.β), d.β)
function MeasureTheory.distproxy(d::Beta)
    (α, β) = MeasureTheory._beta_ab(d)
    return Dists.Beta(α, β)
end

function MeasureTheory.distproxy(d::BetaBinomial)
    (α, β) = MeasureTheory._betabinom_ab(d)
    return Dists.BetaBinomial(d.n, α, β)
end

function MeasureTheory.distproxy(d::BetaPrime)
    (α, β) = MeasureTheory._betaprime_ab(d)
    return Dists.BetaPrime(α, β)
end

MeasureTheory.distproxy(::Binomial{()}) = Dists.Binomial(1, 0.5)
MeasureTheory.distproxy(d::Binomial{(:n, :p),Tuple{I,A}}) where {I<:Integer,A} =
    Dists.Binomial(d.n, d.p)
MeasureTheory.distproxy(d::Binomial{(:n, :logitp),Tuple{I,A}}) where {I<:Integer,A} =
    Dists.Binomial(d.n, logistic(d.logitp))
MeasureTheory.distproxy(d::Binomial{(:n, :probitp),Tuple{I,A}}) where {I<:Integer,A} =
    Dists.Binomial(d.n, Φ(d.probitp))

function MeasureTheory.distproxy(d::Categorical{(:p,)})
    p, tot, _, _ = MeasureTheory._categorical_norm_probs(d)
    probs = [float(v) / tot for v in p]
    return Dists.Categorical(probs; check_args = false)
end
function MeasureTheory.distproxy(d::Categorical{(:logp,)})
    p, tot, _, _ = MeasureTheory._categorical_norm_probs(d)
    probs = [float(v) / tot for v in p]
    return Dists.Categorical(probs; check_args = false)
end

MeasureTheory.distproxy(::Cauchy{()}) = Dists.Cauchy()

MeasureTheory.distproxy(d::ChiSq{(:ν,)}) = Dists.Chisq(d.ν)
MeasureTheory.distproxy(d::InvChiSq{(:ν,)}) = Dists.InverseGamma(d.ν / 2, 0.5)
MeasureTheory.distproxy(d::Chi{(:ν,)}) = Dists.Chi(d.ν)

MeasureTheory.distproxy(d::CompoundNormal) =
    Dists.MvNormal(collect(mean(d)), Symmetric(cov(d)))

function MeasureTheory.distproxy(d::Dirichlet)
    α = MeasureTheory._dirichlet_alpha(d)
    return Dists.Dirichlet(collect(α))
end

function MeasureTheory.distproxy(d::DirichletMultinomial)
    α = MeasureTheory._dirmult_alpha(d)
    return Dists.DirichletMultinomial(round(Int, d.n), collect(float.(α)))
end

function MeasureTheory.distproxy(d::DiscreteUniform)
    (a, b) = MeasureTheory._du_ab(d)
    return Dists.DiscreteUniform(round(Int, a), round(Int, b))
end

MeasureTheory.distproxy(::Exponential{()}) = Dists.Exponential()
MeasureTheory.distproxy(d::Exponential{(:β,)}) = Dists.Exponential(d.β)
MeasureTheory.distproxy(d::Exponential{(:logβ,)}) = Dists.Exponential(exp(d.logβ))
MeasureTheory.distproxy(d::Exponential{(:λ,)}) = Dists.Exponential(1 / d.λ)
MeasureTheory.distproxy(d::Exponential{(:logλ,)}) = Dists.Exponential(exp(-d.logλ))

MeasureTheory.distproxy(::Frechet{()}) = Dists.Frechet(1.0, 1.0)
MeasureTheory.distproxy(d::Frechet{(:k,)}) = Dists.Frechet(d.k, one(d.k))
MeasureTheory.distproxy(d::Frechet{(:k, :σ)}) = Dists.Frechet(d.k, d.σ)
MeasureTheory.distproxy(d::Frechet{(:k, :λ)}) = Dists.Frechet(d.k, inv(d.λ))
MeasureTheory.distproxy(d::Frechet{(:k, :μ, :σ)}) = Dists.Frechet(d.k, d.σ) + d.μ

MeasureTheory.distproxy(d::Gamma{(:k,)}) = Dists.Gamma(d.k, one(d.k))
MeasureTheory.distproxy(d::Gamma{(:k, :σ)}) = Dists.Gamma(d.k, d.σ)
MeasureTheory.distproxy(d::Gamma{(:k, :λ)}) = Dists.Gamma(d.k, inv(d.λ))
MeasureTheory.distproxy(d::Gamma{(:k, :logσ)}) = Dists.Gamma(d.k, exp(d.logσ))
MeasureTheory.distproxy(d::Gamma{(:k, :logλ)}) = Dists.Gamma(d.k, exp(-d.logλ))
MeasureTheory.distproxy(d::Gamma{(:μ, :ϕ)}) = Dists.Gamma(inv(d.ϕ), d.μ * d.ϕ)

MeasureTheory.distproxy(d::GeneralizedNormal{(:β,)}) = Dists.PGeneralizedGaussian(0.0, 1.0, d.β)
MeasureTheory.distproxy(d::GeneralizedNormal{(:β, :μ)}) = Dists.PGeneralizedGaussian(d.μ, 1.0, d.β)
MeasureTheory.distproxy(d::GeneralizedNormal{(:β, :σ)}) = Dists.PGeneralizedGaussian(0.0, d.σ, d.β)
MeasureTheory.distproxy(d::GeneralizedNormal{(:β, :λ)}) = Dists.PGeneralizedGaussian(0.0, inv(d.λ), d.β)
MeasureTheory.distproxy(d::GeneralizedNormal{(:μ, :σ, :β)}) = Dists.PGeneralizedGaussian(d.μ, d.σ, d.β)
MeasureTheory.distproxy(d::GeneralizedNormal{(:μ, :λ, :β)}) = Dists.PGeneralizedGaussian(d.μ, inv(d.λ), d.β)

MeasureTheory.distproxy(::Geometric{()}) = Dists.Geometric(0.5)
MeasureTheory.distproxy(d::Geometric{(:p,)}) = Dists.Geometric(one(d.p) - d.p)
MeasureTheory.distproxy(d::Geometric{(:logitp,)}) = Dists.Geometric(logistic(-d.logitp))
MeasureTheory.distproxy(d::Geometric{(:probitp,)}) = Dists.Geometric(Φ(-d.probitp))
MeasureTheory.distproxy(d::Geometric{(:μ,)}) = Dists.Geometric(inv(one(d.μ) + d.μ))
MeasureTheory.distproxy(d::Geometric{(:logμ,)}) = Dists.Geometric(logistic(-d.logμ))

MeasureTheory.distproxy(::Gumbel{()}) = Dists.Gumbel()

function MeasureTheory.distproxy(d::Hypergeometric)
    (ns, nf, n) = MeasureTheory._hyper_params(d)
    return Dists.Hypergeometric(round(Int, ns), round(Int, nf), round(Int, n))
end

function MeasureTheory.distproxy(d::InverseGamma)
    (k, σ) = MeasureTheory._invgamma_shape_scale(d)
    return Dists.InverseGamma(k, σ)
end

function MeasureTheory.distproxy(d::InverseGaussian)
    (μ, λ) = MeasureTheory._invgauss_mu_lambda(d)
    return Dists.InverseGaussian(μ, λ)
end

MeasureTheory.distproxy(d::Kumaraswamy{(:α, :β)}) = Dists.Kumaraswamy(d.α, d.β)
MeasureTheory.distproxy(::Laplace{()}) = Dists.Laplace()
MeasureTheory.distproxy(::Logistic{()}) = Dists.Logistic()

function MeasureTheory.distproxy(d::LogNormal)
    (μL, σL, _) = MeasureTheory._lognormal_params(d)
    return Dists.LogNormal(μL, σL)
end

function MeasureTheory.distproxy(d::LogitNormal)
    (μL, σL, _) = MeasureTheory._logitnormal_params(d)
    return Dists.LogitNormal(μL, σL)
end

MeasureTheory.distproxy(d::Multinomial{(:n, :p)}) = Dists.Multinomial(d.n, d.p)
function MeasureTheory.distproxy(d::Multinomial{(:n, :logp)})
    probs = MeasureTheory._multinomial_norm_probs(d)
    return Dists.Multinomial(d.n, probs; check_args = false)
end

function MeasureTheory.distproxy(d::MvStudentT)
    p = proxy(d)
    f = getfield(p, :f)
    k = MeasureTheory.supportdim(d)
    m = only(size(p))
    m == k || throw(ArgumentError("distproxy requires full-dimensional MvStudentT"))
    μ_vec = collect(float.(f(zeros(k))))
    Σ_mat = Symmetric(Matrix(float.(cov(AffinePushfwd(f, Normal()^k)))))
    return Dists.MvTDist(float(d.ν), μ_vec, Matrix(Σ_mat))
end

MeasureTheory.distproxy(d::NegativeBinomial{(:r, :p)}) =
    Dists.NegativeBinomial(d.r, one(d.p) - d.p)
MeasureTheory.distproxy(d::NegativeBinomial{(:r, :logitp)}) =
    Dists.NegativeBinomial(d.r, logistic(-d.logitp))
function MeasureTheory.distproxy(d::NegativeBinomial{(:r, :λ)})
    p_dists = d.r / (d.r + d.λ)
    return Dists.NegativeBinomial(d.r, p_dists)
end
function MeasureTheory.distproxy(d::NegativeBinomial{(:r, :logλ)})
    λ = exp(d.logλ)
    p_dists = d.r / (d.r + λ)
    return Dists.NegativeBinomial(d.r, p_dists)
end

MeasureTheory.distproxy(::Normal{()}) = Dists.Normal()
MeasureTheory.distproxy(d::Normal{(:σ²,)}) = Dists.Normal(zero(d.σ²), sqrt(d.σ²))
MeasureTheory.distproxy(d::Normal{(:τ,)}) = Dists.Normal(zero(d.τ), inv(sqrt(d.τ)))
MeasureTheory.distproxy(d::Normal{(:μ, :logσ)}) = Dists.Normal(d.μ, exp(d.logσ))

function MeasureTheory.distproxy(d::Pareto)
    (k, a) = MeasureTheory._pareto_ka(d)
    return Dists.Pareto(k, a)
end

MeasureTheory.distproxy(::Poisson{()}) = Dists.Poisson(1.0)
MeasureTheory.distproxy(d::Poisson{(:λ,)}) = Dists.Poisson(d.λ)
MeasureTheory.distproxy(d::Poisson{(:logλ,)}) = Dists.Poisson(exp(d.logλ))

MeasureTheory.distproxy(d::Rayleigh) = Dists.Rayleigh(MeasureTheory._rayleigh_sigma(d))

function MeasureTheory.distproxy(d::ScaledInvChiSq{(:ν, :s²)})
    halfν = d.ν / 2
    return Dists.InverseGamma(halfν, halfν * d.s²; check_args = false)
end

MeasureTheory.distproxy(d::Skellam{(:λ1, :λ2)}) = Dists.Skellam(d.λ1, d.λ2)
MeasureTheory.distproxy(d::Skellam{(:logλ1, :logλ2)}) =
    Dists.Skellam(exp(d.logλ1), exp(d.logλ2))

function MeasureTheory.distproxy(d::SkewNormal)
    (μ, σ, α) = MeasureTheory._skewnormal_params(d)
    return Dists.SkewNormal(μ, σ, α)
end

MeasureTheory.distproxy(d::SnedecorF{(:ν1, :ν2)}) = Dists.FDist(d.ν1, d.ν2)
MeasureTheory.distproxy(d::StudentT{(:ν,)}) = Dists.TDist(d.ν)

MeasureTheory.distproxy(d::TriangularDist{(:a, :b)}) =
    Dists.SymTriangularDist((d.a + d.b) / 2, (d.b - d.a) / 2)
MeasureTheory.distproxy(d::TriangularDist{(:a, :b, :c)}) =
    Dists.TriangularDist(d.a, d.b, d.c)

MeasureTheory.distproxy(::Uniform{()}) = Dists.Uniform()
MeasureTheory.distproxy(d::Uniform{(:a, :b)}) = Dists.Uniform(d.a, d.b)

function MeasureTheory.distproxy(d::VonMises)
    (μ, κ) = MeasureTheory._vonmises_mk(d)
    iszero(MeasureTheory._primal_val(κ)) && return Dists.Uniform(μ - π, μ + π)
    return Dists.VonMises(μ, κ)
end

MeasureTheory.distproxy(::Weibull{()}) = Dists.Weibull(1.0, 1.0)
MeasureTheory.distproxy(d::Weibull{(:k,)}) = Dists.Weibull(d.k, one(d.k))
MeasureTheory.distproxy(d::Weibull{(:k, :σ)}) = Dists.Weibull(d.k, d.σ)
MeasureTheory.distproxy(d::Weibull{(:k, :λ)}) = Dists.Weibull(d.k, inv(d.λ))
MeasureTheory.distproxy(d::Weibull{(:k, :logσ)}) = Dists.Weibull(d.k, exp(d.logσ))
MeasureTheory.distproxy(d::Weibull{(:k, :logλ)}) = Dists.Weibull(d.k, exp(-d.logλ))

function MeasureTheory.distproxy(d::Wishart)
    S = Symmetric(float.(MeasureTheory._wishart_scale_matrix(d)))
    return Dists.Wishart(float(d.ν), Matrix(S))
end

function MeasureTheory.distproxy(d::InverseWishart)
    Ψ = Symmetric(float.(MeasureTheory._invwishart_scale_matrix(d)))
    return Dists.InverseWishart(float(d.ν), Matrix(Ψ))
end

end # module MeasureTheoryDistributionsExt
