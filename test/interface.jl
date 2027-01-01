# MeasureBase's interface tests (`MeasureBase.Interface`) for every measure and combinator.
#
#   MEASURES          get `test_interface`: test values, base measures and their depth, densities
#                     of points and batches, and type stability
#   SCALAR_MEASURES   also get `test_smf`: the CDF, its inverse and its complementary and log forms
#   COMBINATORS       get `test_interface`, and `test_smf` or `test_transport` where they apply
#
# One measure of each type in the first two lists gets `test_transport` if it has a transport.
#
# A measure type that MeasureTheory exports needs an entry here, or in `NOT_APPLICABLE`.
module InterfaceTests

using Test
using Random
using LinearAlgebra
using MeasureTheory
using MeasureBase.Interface
import TransformVariables as TV

# This code is compiled once per measure type and hardly ever hot, so compile it quickly
Base.Experimental.@optlevel 0

using MeasureBase: csmf, invcsmf, logsmf, logcsmf, invlogsmf, invlogcsmf

const X = randn(Xoshiro(1), 10, 3)
const Σ = cholesky(X' * X)
const Λ = cholesky(inv(Σ))
const σ = MeasureTheory.getL(Σ)
const λ = MeasureTheory.getL(Λ)

const MEASURES = Any[
    MarkovChain(Normal(), x -> Normal(0.8 * x, 0.5), 1)
    MarkovChain(Normal(), x -> Normal(0.8 * x, 0.5), 4)
    MarkovChain(Poisson(2.0), k -> Poisson(k + 1.0), 3)
    Autoregressive(ctx -> Normal(isempty(ctx) ? 0.0 : 0.5 * sum(ctx) / length(ctx), 0.7), [1.0], 0)
    Autoregressive(ctx -> Normal(isempty(ctx) ? 0.0 : 0.5 * sum(ctx) / length(ctx), 0.7), [1.0], 1)
    Autoregressive(ctx -> Normal(isempty(ctx) ? 0.0 : 0.5 * sum(ctx) / length(ctx), 0.7), [1.0], 3)
    Autoregressive(
        interpolate_kernels(
            ctx -> Normal(0.0, 1.0),
            ctx -> Normal(isempty(ctx) ? 0.0 : last(ctx), 0.5),
            0.35,
        ),
        [0.5],
        3,
    )
    For(3) do j
        Normal(σ = j)
    end
    For(2, 3) do i, j
        Normal(i, j)
    end
    Normal()^3
    Normal()^(2, 3)
    3 * Normal()
    Bernoulli(0.2)
    Categorical([0.2, 0.5, 0.3])
    Categorical(logp = [-1.2, -0.4, -0.9])
    Categorical(4)
    CompoundNormal(1.2, 0.6, 0.9, 4)
    CompoundNormal(τ = 0.6, σ = 0.9, n = 3)
    Beta(2, 3)
    BetaPrime(2, 3)
    Binomial(10, 0.3)
    BetaBinomial(10, 2, 3)
    Cauchy()
    Dirichlet(ones(3))
    Exponential()
    Gamma()
    Gamma(2)
    Gamma(2, 3)
    Gamma(k = 2, λ = 3)
    Gamma(μ = 2.0, ϕ = 0.5)
    Gumbel()
    Gumbel(μ = 2.0)
    Gumbel(β = 3.0)
    Gumbel(2.0, 3.0)
    HalfNormal(2.0)
    HalfCauchy(2.0)
    HalfStudentT(3.0, 2.0)
    pushfwd(tvtransform(TV.asℝ₊), Normal())
    pushfwd(tvtransform(TV.as𝕀), Normal())
    pullbck(tvtransform(TV.asℝ), Normal())
    pushfwd(tvtransform(TV.UnitSimplex(3)), Normal()^2)
    Laplace()
    LKJCholesky(3, 2.0)
    Multinomial(n = 10, p = [0.2, 0.3, 0.5])
    NegativeBinomial(5, 0.2)
    Normal(2, 3)
    Poisson(3.1)
    SnedecorF(3, 5)
    StudentT(ν = 2.1)
    MvNormal(μ = zeros(3))
    MvNormal(μ = ones(3), σ = σ)
    MvNormal(σ = [1.0 0.0; 0.0 1.0; 1.0 1.0])
    MvNormal(λ = [1.0 0.0 1.0; 0.0 1.0 1.0])
    MvNormal(Σ = Σ)
    MvNormal(Λ = Λ)
    MvNormal(σ = σ)
    MvNormal(λ = λ)
    Uniform()
    Uniform(2, 5)
    Dirac(0.0) + Normal()
    contaminate(Normal(), Normal(0.0, 10.0), 0.1)
    zero_inflate(Normal(), 0.2)
    zero_inflate(Poisson(3.0), 0.25)
    MissingAtRandom(Normal(), 0.2)
    censor(Normal(), -1.0, 1.5)
    censor(Poisson(3.0), 1, 4)
    truncated(Normal(), -1.0, 2.0)
    InverseGamma()
    InverseGamma(2)
    InverseGamma(2, 3)
    InverseGamma(k = 3.0, λ = 2.0)
    InverseGamma(μ = 2.5, ϕ = 0.4)
    HalfLaplace(2.0)
    Beta(μ = 0.3, ν = 10.0)
    Beta(logitμ = -0.5, ν = 10.0)
    BetaPrime(μ = 2.0, ν = 5.0)
    BetaBinomial(n = 10, μ = 0.3, ν = 8.0)
    BetaBinomial(n = 10, logitμ = -0.4, ν = 8.0)
    Dirichlet(μ = [0.2, 0.3, 0.5], ν = 10.0)
    Bernoulli(probitp = 0.4)
    Multinomial(n = 10, logp = [-0.5, 0.2, 0.8])
    OrderStatistic(Normal(1.0, 2.0), 7, 3)
    OrderStatistic(Binomial(6, 0.4), 5, 2)
    OrderStatistic(censor(Normal(), -0.5, 1.0), 4, 1)
    Logistic()
    Logistic(1.0, 2.0)
    Logistic(μ = -0.5, λ = 1.5)
    HalfLogistic(2.0)
    LogNormal()
    LogNormal(μ = 3.0, ϕ = 0.25)
    LogNormal(μ_log = 0.5, σ_log = 1.2)
    LogNormal(μ_log = 0.5, λ_log = 0.8)
    LogNormal(μ_log = 0.5, τ_log = 0.64)
    LogitNormal()
    LogitNormal(μ_logit = 0.4, σ_logit = 0.9)
    LogitNormal(μ_logit = -0.3, τ_logit = 1.5)
    Weibull()
    Weibull(2.5)
    Weibull(2.5, 1.8)
    Weibull(k = 2.5, λ = 0.7)
    ChiSq(4.0)
    InvChiSq(5.0)
    Chi(4.0)
    InverseGaussian()
    InverseGaussian(2.0)
    InverseGaussian(2.0, 3.0)
    InverseGaussian(μ = 2.0, ϕ = 0.4)
    Pareto()
    Pareto(2.5)
    Pareto(2.5, 1.5)
    Lomax()
    Lomax(2.5, 1.8)
    Lomax(k = 2.5, λ = 0.6)
    SkewNormal()
    SkewNormal(2.0)
    SkewNormal(1.0, 1.5, -2.0)
    SkewNormal(μ = 1.0, λ = 0.8, α = 1.5)
    Kumaraswamy(2.0, 3.5)
    LogLogistic()
    LogLogistic(3.0, 1.5)
    LogLogistic(k = 3.0, λ = 0.8)
    Rayleigh()
    Rayleigh(2.0)
    Rayleigh(λ = 0.5)
    Frechet()
    Frechet(3.5, 1.8)
    Frechet(3.5, 1.0, 1.8)
    VonMises()
    VonMises(2.0)
    VonMises(0.5, 3.0)
    Arcsine()
    Arcsine(-1.0, 3.0)
    TriangularDist()
    TriangularDist(-1.0, 3.0)
    TriangularDist(-1.0, 3.0, 0.5)
    GeneralizedNormal(1.5)
    GeneralizedNormal(1.0, 2.0, 2.5)
    HalfGeneralizedNormal(2.5, 1.5)
    Geometric()
    Geometric(0.35)
    Geometric(logitp = -0.4)
    Geometric(probitp = 0.2)
    Geometric(μ = 2.5)
    Geometric(logμ = 0.8)
    DiscreteUniform(5)
    DiscreteUniform(-3, 4)
    Hypergeometric(6, 8, 5)
    Hypergeometric(N = 14, K = 6, n = 5)
    Skellam(3.5, 2.0)
    Skellam(logλ1 = 0.8, logλ2 = 0.4)
    DiscreteLaplace()
    DiscreteLaplace(2.0)
    DiscreteLaplace(λ = 0.6)
    DiscreteLaplace(p = 0.45)
    DiscreteLaplace(3, 2.0)
    MvStudentT(4.0, [0.5, -1.0])
    MvStudentT(4.0, [0.5, -1.0], σ[1:2, 1:2])
    MvStudentT(ν = 4.0, μ = [0.5, -1.0], λ = UpperTriangular([1.5 0.3; 0.0 0.8]))
    MvStudentT(4.0, Σ)
    MvStudentT(4.0, ones(3), Σ)
    MvStudentT(ν = 4.0, Λ = Λ)
    MvStudentT(ν = 4.0, σ = [1.0 0.0; 0.0 1.0; 1.0 -0.5])
    DirichletMultinomial(10, [2.0, 3.0, 5.0])
    DirichletMultinomial(10, 3, 2.0)
    DirichletMultinomial(n = 10, μ = [0.2, 0.3, 0.5], ν = 10.0)
    Wishart(5.0, Matrix(Σ))
    Wishart(5.0, Σ)
    Wishart(ν = 5.0, σ = σ)
    Wishart(ν = 5.0, λ = UpperTriangular(λ'))
    InverseWishart(6.0, Matrix(Σ))
    InverseWishart(6.0, Σ)
    InverseWishart(ν = 6.0, σ = σ)
    ScaleFree()
    ScaledInvChiSq(2, 3)
    NormalInvChiSq(0, 100, 1, 1)
]

const AFFINE_PARS = [
    (;)
    (μ = -0.4,)
    (σ = 1.7,)
    (λ = 0.6,)
    (μ = 0.8, σ = 0.3)
    (μ = -1.2, λ = 2.1)
]

const SCALAR_MEASURES =
    [
        [Bernoulli(), Bernoulli(0.7), Bernoulli(logitp = 0.4)]
        [Beta(0.6, 1.9)]
        [BetaPrime(2.2, 0.8)]
        [
            Exponential(),
            Exponential(β = 2.0),
            Exponential(logβ = 0.5),
            Exponential(λ = 1.5),
            Exponential(logλ = -0.3),
            Uniform(),
            Uniform(-2.0, 3.0),
        ]
        [
            Gamma(),
            Gamma(2.0),
            Gamma(2.0, 1.5),
            Gamma(k = 2.0, λ = 0.8),
            Gamma(μ = 3.0, ϕ = 0.5),
        ]
        [Gumbel(), Gumbel(μ = -0.5), Gumbel(β = 1.5), Gumbel(μ = 0.5, β = 2.0)]
        [
            Normal(σ² = 2.25),
            Normal(μ = 0.5, σ² = 2.25),
            Normal(τ = 0.4),
            Normal(μ = -0.5, τ = 0.4),
            Normal(μ = 0.5, logσ = 0.3),
        ]
        [Poisson(), Poisson(3.5), Poisson(logλ = 0.7)]
        [
            Categorical([0.2, 0.5, 0.3]),
            Categorical([0.0, 0.4, 0.0, 0.6]),
            Categorical(logp = [-1.2, 0.0, 0.7]),
            Categorical(logp = [0.538, 0.321, 2.389, -Inf]),
        ]
        [Binomial(), Binomial(8, 0.35), Binomial(n = 8, logitp = 0.4), Binomial(n = 8, probitp = -0.3)]
        [
            AffinePushfwd((σ = -1.0,), Binomial(6, 0.35)),
            AffinePushfwd((μ = 0.1, σ = -0.3), Binomial(6, 0.4)),
            AffinePushfwd((μ = 1.5, λ = -2.0), Poisson(2.5)),
        ]
        [BetaBinomial(8, 2.0, 3.0), BetaBinomial(n = 8, μ = 0.35, ν = 6.0), BetaBinomial(n = 8, logitμ = -0.4, ν = 6.0)]
        [Bernoulli(), Bernoulli(0.35), Bernoulli(logitp = -0.4), Bernoulli(probitp = 0.3)]
        [Beta(2.0, 3.0), Beta(μ = 0.35, ν = 8.0), Beta(logitμ = -0.4, ν = 8.0)]
        [BetaPrime(2.0, 4.0), BetaPrime(μ = 1.5, ν = 4.0)]
        [InverseGamma(), InverseGamma(2.5), InverseGamma(2.5, 1.8), InverseGamma(k = 2.5, λ = 0.8), InverseGamma(μ = 2.0, ϕ = 0.5)]
        [ScaledInvChiSq(5.0, 1.5), SnedecorF(4.0, 6.0)]
        [HalfNormal(1.5), HalfCauchy(1.5), HalfLaplace(1.5), HalfStudentT(3.0, 1.5)]
        [NegativeBinomial(3.5, 0.4), NegativeBinomial(r = 3.5, logitp = 0.3), NegativeBinomial(r = 3.5, λ = 2.0)]
        [OrderStatistic(Normal(0.5, 1.5), 5, 2), OrderStatistic(Uniform(-1.0, 2.0), 6, 6), OrderStatistic(Categorical([0.2, 0.5, 0.3]), 5, 3)]
        [Logistic(), Logistic(1.0, 2.0), Logistic(μ = -0.5, λ = 1.5), HalfLogistic(1.5)]
        [LogNormal(), LogNormal(μ = 3.0, ϕ = 0.25), LogNormal(μ_log = 0.4, σ_log = 0.8)]
        [LogitNormal(), LogitNormal(μ_logit = 0.3, σ_logit = 0.7)]
        [Weibull(), Weibull(2.5), Weibull(2.5, 1.5), Weibull(k = 2.5, λ = 0.8)]
        [ChiSq(4.5), InvChiSq(5.0), Chi(3.5)]
        [InverseGaussian(), InverseGaussian(2.0, 3.5), InverseGaussian(μ = 2.0, ϕ = 0.3)]
        [Pareto(), Pareto(2.5, 1.4), Lomax(), Lomax(2.5, 1.6)]
        [SkewNormal(), SkewNormal(1.8), SkewNormal(0.5, 1.4, -1.5)]
        [Kumaraswamy(2.0, 3.0), LogLogistic(3.0, 1.5), Rayleigh(1.8), Frechet(3.5, 1.5), Frechet(3.5, 0.5, 1.5)]
        [Arcsine(), Arcsine(-1.0, 2.0), TriangularDist(-1.0, 2.0), TriangularDist(-1.0, 2.0, 0.2)]
        [GeneralizedNormal(1.5), GeneralizedNormal(0.5, 1.5, 2.2), HalfGeneralizedNormal(2.2, 1.5)]
        [Geometric(), Geometric(0.35), Geometric(logitp = -0.4), Geometric(probitp = 0.2), Geometric(μ = 2.5), Geometric(logμ = 0.8)]
        [DiscreteUniform(6), DiscreteUniform(-3, 4)]
        [Hypergeometric(6, 8, 5), Hypergeometric(N = 14, K = 6, n = 5)]
        [DiscreteLaplace(), DiscreteLaplace(2.0), DiscreteLaplace(λ = 0.7), DiscreteLaplace(p = 0.4), DiscreteLaplace(2, 1.5)]
        Cauchy.(AFFINE_PARS)
        Laplace.(AFFINE_PARS)
        Normal.(AFFINE_PARS)
        StudentT.(merge.(Ref((ν = 1.8,)), AFFINE_PARS))
    ] |> vcat

const N = Normal(0.5, 1.5)

# name => (measure, does it have an invertible CDF?, a measure to transport from)
const COMBINATORS = [
    "mixture" => (mixture([0.3, 0.7], [Normal(-1.0, 1.0), Normal(2.0, 0.5)]), false, nothing),
    "mixture of two types" => (mixture((0.3, 0.7), (Normal(-1.0, 1.0), Laplace(2.0, 0.5))), false, nothing),
    "discrete mixture" => (mixture([0.3, 0.7], [Poisson(1.0), Poisson(4.0)]), false, nothing),
    "contaminate" => (contaminate(Normal(), Normal(0.0, 5.0), 0.1), false, nothing),
    "zero_inflate, discrete" => (zero_inflate(Poisson(3.0), 0.2), false, nothing),
    "zero_inflate, continuous" => (zero_inflate(Gamma(2.0, 1.0), 0.2), false, nothing),
    "missing_at_random" => (missing_at_random(Normal(), 0.2), false, nothing),
    "weighted" => (0.7 * N, true, Normal()),
    "truncated" => (truncated(N, -1.0, 2.0), true, Normal()),
    "truncated on one side" => (truncated(N, 0.0, Inf), true, Normal()),
    "weighted truncated" => (0.7 * truncated(N, -1.0, 2.0), true, Normal()),
    "censor" => (censor(N, -1.0, 2.0), true, nothing),
    "censor, Gamma" => (censor(Gamma(2.0, 1.0), 0.5, 2.0), true, nothing),
    "censor, Poisson" => (censor(Poisson(3.0), 1, 6), true, nothing),
    "censor, Binomial" => (censor(Binomial(5, 0.3), 1, 3), true, nothing),
    "scaled censor" => (AffinePushfwd((σ = 0.7,), censor(N, -1.0, 2.0)), true, nothing),
    "affine" => (AffinePushfwd((μ = 1.0, σ = -2.0), Normal()), true, Normal()),
    "affine, Gamma" => (AffinePushfwd((μ = 1.0, σ = 2.0), Gamma(2.0, 1.0)), true, Normal()),
    "affine, Poisson" => (AffinePushfwd((μ = 1.0, σ = 2.0), Poisson(3.0)), true, nothing),
    "affine, vector" => (AffinePushfwd((μ = [1.0, 2.0], σ = LowerTriangular([1.0 0.0; 0.5 2.0])), Normal()^2), false, Normal()^2),
    "affine, nested" => (AffinePushfwd((μ = 0.7,), AffinePushfwd((σ = 0.1,), Gamma(2.0))), true, Normal()),
    "affine, nested, discrete" => (AffinePushfwd((μ = 0.7,), AffinePushfwd((σ = 0.1,), Poisson(3.0))), true, nothing),
    "affine, dense" => (AffinePushfwd((σ = [2.0 0.3; -0.4 1.5],), MvNormal(σ = [1.0 0.2; 0.5 2.0])), false, Normal()^2),
    "affine, vectors of counts" => (AffinePushfwd((σ = [0.1 0.2; 0.3 0.1],), Poisson(2.0)^2), false, nothing),
    "affine, vector mixture" => (AffinePushfwd((σ = 2.0,), mixture((0.3, 0.7), (Normal()^2, Normal(1.0, 2.0)^2))), false, nothing),
    "affine, zero_inflate" => (AffinePushfwd((σ = 2.0,), zero_inflate(Gamma(2.0), 0.3)), false, nothing),
    "half" => (HalfNormal(2.0), true, Normal()),
    "tvtransform" => (pushfwd(tvtransform(TV.asℝ₊), Normal()), false, Normal()),
    "power" => (N^3, false, Normal()^3),
    "named product" => (productmeasure((a = Normal(), b = Exponential(2.0))), false, nothing),
    "For" => (For(j -> Normal(j, 2.0), 1:3), false, Normal()^3),
    "For over an array" => (For(m -> Normal(m, 1.0), [1.0, 2.0]), false, Normal()^2),
    "For, two indices" => (For((i, j) -> Normal(i + j, 0.5), 2, 3), false, Normal()^(2, 3)),
    "For, a constant weight" => (For(j -> Laplace(), 1:3), false, Normal()^3),
    "For, discrete" => (For(j -> Poisson(j), 1:3), false, nothing),
    "Sorted" => (Sorted(N, 3), false, Normal()^3),
    "Sorted, for a decreasing transport" => (Sorted(InverseGamma(3.0), 3), false, Normal()^3),
    "Sorted, discrete" => (Sorted(Poisson(2.0), 3), false, nothing),
    "OrderStatistic" => (OrderStatistic(N, 5, 2), true, Normal()),
    "OrderStatistic of a decreasing transport" => (OrderStatistic(Gumbel(1.0, 2.0), 5, 2), true, Normal()),
    "OrderStatistic of a negative scale" => (OrderStatistic(AffinePushfwd((σ = -2.0,), Gamma(2.0)), 5, 4), true, Normal()),
    "OrderStatistic, discrete" => (OrderStatistic(Poisson(3.0), 5, 2), true, nothing),
    "MarkovChain" => (markov_chain(Normal(), x -> Normal(0.9x, 1.0), 4), false, nothing),
    "MarkovChain, discrete" => (markov_chain(Categorical([0.4, 0.6]), i -> Categorical([0.1 * i, 1 - 0.1 * i]), 4), false, nothing),
    "Autoregressive" => (autoregressive(xs -> Normal(0.5 * last(xs), 1.0), [0.3], 4), false, nothing),
    "StickBreakingPredictive" => (StickBreaking(2.0) ▷ Categorical, false, nothing),
    "StickBreakingDiscrete" => (Categorical(rand(Xoshiro(19), StickBreaking(3.0))), true, nothing),
    "Beta ▷ Bernoulli" => (Beta(1.0, 2.0) ▷ Bernoulli, true, nothing),
    "Gamma ▷ Poisson" => (Gamma(2.0, 1.0) ▷ Poisson, true, nothing),
    "Dirichlet ▷ Categorical" => (Dirichlet([1.0, 2.0]) ▷ Categorical, true, nothing),
]

# Transports between two measures with parameters.
# `N` comes first, because until MeasureBase #192 is released, transports from a measure that
# weights or truncates it are only type stable if its own have been compiled
const TRANSPORTS = [
    (N, Normal()),
    (Normal(μ = -1.0, logσ = 0.5), Normal(μ = 2.0, τ = 0.25)),
    (Gamma(2.0, 1.5), Beta(2.0, 3.0)),
    (Exponential(2.0), Uniform(-1.0, 2.0)),
]

const NOT_APPLICABLE = Dict(
    :Convolution => "its density isn't known, except in the cases where `convolve` finds it",
    :SubspaceLebesgue => "it's a root measure, and has a density only relative to measures on its subspace",
    (
        T => "its draws are infinite, so they have no density" for T in (
            :IID,
            :InfiniteIID,
            :InfiniteMarkovChain,
            :InfiniteGaussianProcess,
            :StickBreaking,
            :StickBreakingIIDPredictive,
            :DirichletProcess,
            :PitmanYorProcess,
            :MixtureProcess,
        )
    )...,
    :AtomicMeasure => "it has infinitely many random atoms, so it has no density",
)

typename(μ) = nameof(typeof(μ))

# With a `csmf`, `test_smf` converts `Inf` to the type of a quantile, which is an error for an integer. The tail laws in
# properties/univariate.jl cover these measures.
has_real_quantiles(μ) = !(invsmf(μ, 0.5) isa Integer)

has_transport(μ) = !(MeasureBase.preferred_stdmeasure(μ) <: MeasureBase.NoStdTransport)
# `test_transport` can't compare Cholesky factors, so the property tests check this one
has_transport(::LKJCholesky) = false
normal_like(μ) = testvalue(μ) isa Real ? Normal() : Normal()^MeasureBase.getdof(μ)

draw(μ, rng) = rand(rng, μ)
function allocations(f::F, a, b) where {F}
    f(a, b)
    return @allocated f(a, b)
end

is_family(μ) = μ isa MeasureTheory.MeasureFamily
is_family(μ::MeasureBase.Half) = is_family(MeasureBase.unhalf(μ))

# Quantiles of counts are integers, or infinite
is_inferred(::Type{T}) where {T} = all(isconcretetype, Base.uniontypes(T))

knows(moment, μ) =
    try
        moment(μ)
        true
    catch e
        e isa Union{ArgumentError,MethodError} || rethrow()
        false
    end

"The functions of `μ` whose results don't have an inferred type"
function uninferred(μ)
    rng = Xoshiro(1)
    x, xs = rand(rng, μ), rand(rng, μ^3)
    calls = Any[(rand, rng, μ), (rand, rng, μ^3), (logdensityof, μ^3, xs), (insupportof, μ, x)]
    append!(calls, [(f, μ) for f in (mean, var, std) if knows(f, μ)])
    if x isa Real && smf(μ, x) isa Real
        append!(calls, [(F, μ, x) for F in (smf, csmf, logsmf, logcsmf)], [(F, μ, 0.3) for F in (invsmf, invcsmf)])
        append!(calls, [(F, μ, -0.3) for F in (invlogsmf, invlogcsmf)], [(smf, μ, x, x), (invsmf, μ, x, 0.1)])
    end
    if has_transport(μ)
        ν = normal_like(μ)
        append!(calls, [(transport_to, ν, μ, x), (transport_to, μ, ν, rand(rng, ν))])
    end
    return [f for (f, args...) in calls if !is_inferred(Base.promote_op(f, map(typeof, args)...))]
end

"A measure that counts how often its base measure is computed, which can be expensive"
struct CountedBase <: AbstractMeasure
    n::Base.RefValue{Int}
end
function MeasureBase.basemeasure(d::CountedBase)
    d.n[] += 1
    return weightedmeasure(0.0, MeasureBase.LebesgueBase())
end
MeasureBase.logdensity_def(::CountedBase, x) = -abs(x)
MeasureBase.insupportof(::CountedBase, x) = x isa Real

@testset "MeasureBase interface" begin
    @testset "Measures" begin
        foreach(test_interface, MEASURES)
        foreach(test_interface, SCALAR_MEASURES)
    end
    @testset "CDFs" begin
        foreach(test_smf, filter(has_real_quantiles, SCALAR_MEASURES))
    end
    @testset "Transports" begin
        for μ in unique(typename, filter(has_transport, [MEASURES; SCALAR_MEASURES]))
            test_transport(μ, normal_like(μ))
        end
        for (ν, μ) in TRANSPORTS
            test_transport(ν, μ)
        end
    end
    @testset "$name" for (name, (μ, has_invsmf, source)) in COMBINATORS
        test_interface(μ)
        has_invsmf && has_real_quantiles(μ) && test_smf(μ)
        source === nothing || test_transport(μ, source)
        # A `MarkovChain` whose kernel isn't inferred can't say what its root measure is before it sees a value
        x, root = rand(Xoshiro(1), μ), rootmeasure(μ)
        root isa MeasureBase.OpaqueRoot || @test logdensity_rel(μ, root, x) ≈ logdensityof(μ, x)
    end
    # These kernels deliberately hide or vary the return type. Their base
    # measures can depend on values, so test the laws without @inferred.
    @testset "Value-dependent kernels" for μ in (
        For(j -> Ref{Any}(Normal(j, 2.0))[], 1:3),
        For(j -> j == 1 ? Normal() : Gamma(2.0), 1:3),
        markov_chain(Normal(), x -> Ref{Any}(Normal(0.9x, 1.0))[], 4),
    )
        β = basemeasure(μ)
        @test AbstractMeasure(μ) isa AbstractMeasure
        @test basemeasure_depth(μ) ≥ 1
        x = testvalue(Float64, μ)
        @test logdensityof(μ, x) ≈ logdensity_def(μ, x) + logdensityof(β, x)
        X = rand(Xoshiro(1), μ^3)
        ℓ = map(x -> logdensityof(μ, x), X)
        @test all(isfinite, ℓ)
        @test logdensities(μ, X) ≈ ℓ
        @test logdensityof(μ^3, X) ≈ sum(ℓ)
        @test isempty(logdensities(μ, X[1:0]))
        root = rootmeasure(μ)
        root isa MeasureBase.OpaqueRoot || @test logdensity_rel(μ, root, x) ≈ logdensityof(μ, x)
    end
    @testset "Scalar measures don't allocate" begin
        for μ in [MEASURES; SCALAR_MEASURES]
            massof(μ) isa Real && massof(μ) == 1 && testvalue(μ) isa Real || continue
            # Before Julia 1.11, `SpecialFunctions.besselix` allocates
            bessel = VERSION < v"1.11" && μ isa Union{VonMises,Skellam}
            @testset "$μ" begin
                @test allocations(draw, μ, Xoshiro(1)) == 0
                bessel || @test allocations(logdensityof, μ, rand(Xoshiro(1), μ)) == 0
            end
        end
    end
    @testset "Results of families have an inferred type" begin
        for μ in filter(is_family, [MEASURES; SCALAR_MEASURES])
            @testset "$μ" begin
                @test uninferred(μ) == []
            end
        end
    end
    @testset "Scaling a measure doesn't compute its base measure more often" begin
        counted = CountedBase(Ref(0))
        logdensityof(counted, 0.3)
        n = counted.n[]
        for f in ((σ = 2.0,), (λ = 2.0,), (μ = 1.0, σ = 2.0))
            counted.n[] = 0
            logdensityof(AffinePushfwd(f, counted), 0.3)
            @test counted.n[] == n
        end
    end
    @testset "proxy always returns an AbstractMeasure" begin
        for μ in [MEASURES; SCALAR_MEASURES]
            applicable(MeasureBase.proxy, μ) && @test MeasureBase.proxy(μ) isa AbstractMeasure
        end
    end
    @testset "Every exported measure is tested" begin
        exported = filter(names(MeasureTheory)) do name
            x = getglobal(MeasureTheory, name)
            x isa Type && x <: AbstractMeasure && !isabstracttype(x) && parentmodule(x) === MeasureTheory && nameof(x) === name
        end
        tested = Set(typename.([MEASURES; SCALAR_MEASURES; first.(last.(COMBINATORS))]))
        @test setdiff(exported, tested, keys(NOT_APPLICABLE)) == Symbol[]
        # No reason may outlive the gap that it explains
        @test isempty(intersect(tested, keys(NOT_APPLICABLE)))
    end
end

end # module
