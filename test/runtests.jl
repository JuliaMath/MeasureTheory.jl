using Test
using StatsFuns
using Base.Iterators: take
using Random
using LinearAlgebra
# using DynamicIterators: trace, TimeLift
using TransformVariables: transform, as𝕀
import TransformVariables
const TV = TransformVariables
import Distributions
const Dists = Distributions
using FillArrays

using MeasureTheory
using MeasureBase.Interface
using Aqua
using IfElse
using ForwardDiff
using InfiniteArrays
# using JET

@testset "Parameter names" begin
    # θ is a scale by any convention, and β is too for InverseGamma
    @test Gamma(k = 2.0, θ = 3.0) == Gamma(α = 2.0, theta = 3.0) == Gamma(k = 2.0, σ = 3.0)
    @test InverseGamma(α = 2.0, β = 3.0) == InverseGamma(α = 2.0, θ = 3.0) == InverseGamma(k = 2.0, σ = 3.0)

    # For Gamma, β is a rate in some books and a scale in others
    @test_throws ArgumentError Gamma(α = 2.0, β = 0.5)
    @test_throws "λ for a rate or σ for a scale" Gamma(α = 2.0, β = 0.5)
    @test_throws "λ for a rate or σ for a scale" Gamma(shape = 2.0, beta = 0.5)

    # Names that a measure doesn't have
    @test_throws ArgumentError Normal(μ = 1.0, sgima = 2.0)
    @test_throws "Normal doesn't accept the parameters (sgima, μ)" Normal(μ = 1.0, sgima = 2.0)
    @test_throws "(μ, σ²)" Normal(μ = 1.0, sgima = 2.0)
    @test_throws "Poisson doesn't accept the parameters (rate_)" Poisson(rate_ = 2.0)
    @test_throws "(μ, σ², κ, ν)" NormalInvChiSq(μ = 1.0)
    @test_throws "Normal doesn't accept the parameters (foo)" HalfNormal(foo = 1.0)
end

@testset "Code quality (Aqua.jl)" begin
    Aqua.test_all(MeasureTheory, ambiguities = false)
    ext_fd = Base.get_extension(MeasureTheory, :MeasureTheoryForwardDiffExt)
    ext_inf = Base.get_extension(MeasureTheory, :MeasureTheoryInfiniteArraysExt)
    ext_tv = Base.get_extension(MeasureTheory, :MeasureTheoryTransformVariablesExt)
    ext_d = Base.get_extension(MeasureTheory, :MeasureTheoryDistributionsExt)
    ext_dtv = Base.get_extension(MeasureTheory, :MeasureTheoryDistributionsTransformVariablesExt)
    ext_dinf = Base.get_extension(MeasureTheory, :MeasureTheoryDistributionsInfiniteArraysExt)
    @test ext_fd isa Module
    @test ext_inf isa Module
    @test ext_tv isa Module
    @test ext_d isa Module
    @test ext_dtv isa Module
    @test ext_dinf isa Module
    for sym in (:ForwardDiff, :InfiniteArrays, :TransformVariables, :Distributions, :TV, :Dists, :MLStyle, :PositiveFactorizations)
        @test !isdefined(MeasureTheory, sym)
    end
    Aqua.test_ambiguities(MeasureTheory)
    @test isempty(
        Test.detect_ambiguities(
            MeasureTheory,
            ext_fd,
            ext_inf,
            ext_tv,
            ext_d,
            ext_dtv,
            ext_dinf;
            recursive = true,
        ),
    )
end

# @testset "Code linting (JET.jl)" begin
#     JET.test_package(MeasureTheory; target_defined_modules = true)
# end

# Aqua._test_ambiguities(
#     Aqua.aspkgids(MeasureTheory);
#     exclude = [Random.AbstractRNG],
#     # packages::Vector{PkgId};
#     # color::Union{Bool, Nothing} = nothing,
#     # exclude::AbstractArray = [],
#     # # Options to be passed to `Test.detect_ambiguities`:
#     # detect_ambiguities_options...,
# )

function draw2(μ)
    x = rand(μ)
    y = rand(μ)
    while x == y
        y = rand(μ)
    end
    return (x, y)
end

x = randn(10, 3)
Σ = cholesky(x' * x)
Λ = cholesky(inv(Σ))
σ = MeasureTheory.getL(Σ)
λ = MeasureTheory.getL(Λ)

test_measures = Any[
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

@testset "testvalue" begin
    for μ in test_measures
        @info "testing $μ"
        test_interface(μ)
    end

    # @testset "testvalue(::Chain)" begin
    #     mc = Chain(x -> Normal(μ = x), Normal(μ = 0.0))
    #     r = testvalue(mc)
    #     @test logdensity_def(mc, Iterators.take(r, 10)) isa AbstractFloat
    # end
end

@testset "Parameterized Measures" begin
    @testset "Binomial" begin
        D = Binomial{(:n, :p)}
        par = merge((n = 20,), transform(asparams(D, (n = 20,)), randn(1)))
        d = D(par)
        (n, p) = (par.n, par.p)
        logitp = logit(p)
        probitp = norminvcdf(p)
        y = rand(d)

        ℓ = logdensity_def(Binomial(; n, p), y)
        @test ℓ ≈ logdensity_def(Binomial(; n, logitp), y)
        @test ℓ ≈ logdensity_def(Binomial(; n, probitp), y)

        # rng = ResettableRNG(Random.MersenneTwister()
        @test rand(Binomial(n = 0, p = 1.0)) == 0
        @test rand(Binomial(n = 10, p = 1.0)) == 10
        @test logdensityof(Binomial(n, p), y) ≈ binomlogpdf(n, p, y)
    end

    @testset "Exponential" begin
        r = rand(MersenneTwister(123), Exponential(2))
        @test r ≈ rand(MersenneTwister(123), Exponential(β = 2))
        @test r ≈ rand(MersenneTwister(123), Exponential(λ = 0.5))
        @test r ≈ rand(MersenneTwister(123), Exponential(logβ = log(2)))
        @test r ≈ rand(MersenneTwister(123), Exponential(logλ = log(0.5)))

        ℓ = logdensity_def(Exponential(2), r)
        @test ℓ ≈ logdensity_def(Exponential(β = 2), r)
        @test ℓ ≈ logdensity_def(Exponential(λ = 0.5), r)
        @test ℓ ≈ logdensity_def(Exponential(logβ = log(2)), r)
        @test ℓ ≈ logdensity_def(Exponential(logλ = log(0.5)), r)
    end

    @testset "NegativeBinomial" begin
        D = NegativeBinomial{(:r, :p)}
        par = transform(asparams(D), randn(2))
        d = D(par)
        (r, p) = (par.r, par.p)
        logitp = logit(p)
        λ = p * r / (1 - p)
        logλ = log(λ)
        y = rand(d)

        ℓ = logdensity_def(NegativeBinomial(; r, p), y)
        @test ℓ ≈ logdensity_def(NegativeBinomial(; r, logitp), y)
        @test ℓ ≈ logdensity_def(NegativeBinomial(; r, λ), y)
        @test ℓ ≈ logdensity_def(NegativeBinomial(; r, logλ), y)

        sample1 = rand(MersenneTwister(123), NegativeBinomial(; r, λ))
        sample2 = rand(MersenneTwister(123), NegativeBinomial(; r, logλ))
        @test sample1 == sample2
        @test logdensityof(NegativeBinomial(r, p), y) ≈ nbinomlogpdf(r, 1 - p, y)
    end

    @testset "Poisson" begin
        sample1 = rand(MersenneTwister(123), Poisson(; logλ = log(100)))
        sample2 = rand(MersenneTwister(123), Poisson(; λ = 100))
        @test sample1 == sample2
        @test invsmf(Poisson(3), 0.5) == 3
        @test invsmf(Poisson(), 0.5) == 1
        @test smf(Poisson(3), 3) ≈ Dists.cdf(Dists.Poisson(3), 3)
        @test smf(Poisson(logλ = log(3.0)), 2) ≈ smf(Poisson(3.0), 2)
        @test TV.inverse_eltype(MeasureTheory.asConst(10), Int) === Union{}
    end

    @testset "Normal" begin
        D = Normal{(:μ, :σ)}
        par = transform(asparams(D), randn(2))
        d = D(par)
        @test paramsof(d) == par

        μ = par.μ
        σ = par.σ
        σ² = σ^2
        τ = 1 / σ²
        logσ = log(σ)
        y = rand(d)

        ℓ = logdensityof(Normal(; μ, σ), y)
        @test ℓ ≈ logdensityof(Normal(; μ, σ²), y)
        @test ℓ ≈ logdensityof(Normal(; μ, τ), y)
        @test ℓ ≈ logdensityof(Normal(; μ, logσ), y)

        @test logdensity_rel(Normal(2, 3), Normal(1, 4), y) ≈
              logdensityof(Normal(2, 3), y) - logdensityof(Normal(1, 4), y)
        @test logdensity_rel(Normal(2, 3), Normal(1, 3), y) ≈
              logdensityof(Normal(2, 3), y) - logdensityof(Normal(1, 3), y)

        test_transport(Normal(2, 3), Normal())
        test_transport(Normal(μ = -1.0, logσ = 0.5), Normal(μ = 2.0, τ = 0.25))
        test_transport(AffinePushfwd((μ = 3.0, σ = 2.0), Normal()), Normal())
        test_transport(For(j -> Normal(j, 2.0), 1:3), Normal()^3)
        test_transport(For((i, j) -> Normal(i + j, 0.5), 2, 3), Normal()^(2, 3))
    end

    @testset "BetaPrime" begin
        d = BetaPrime(2.0, 3.0)
        @test d == BetaPrime(α = 2.0, β = 3.0)
        @test d == BetaPrime(a = 2.0, b = 3.0)
        @test d == BetaPrime(alpha = 2.0, beta = 3.0)
        @test d == BetaPrime(alpha = 2.0, betaPrime = 3.0)
        y = rand(d)
        @test logdensityof(d, y) ≈ logdensityof(Dists.BetaPrime(2.0, 3.0), y)
    end

    @testset "Gamma" begin
        k = 2.5
        σ = 1.6
        λ = inv(σ)
        μ = k * σ
        ϕ = inv(k)
        y = rand(Gamma(k, σ))

        @test logdensityof(Gamma(), y) ≈ logdensityof(Exponential(), y)
        @test logdensityof(Gamma(k), y) ≈ logdensityof(Dists.Gamma(k, 1.0), y)
        @test logdensityof(Gamma(k, σ), y) ≈ logdensityof(Dists.Gamma(k, σ), y)
        @test logdensityof(Gamma(k, σ), y) ≈ logdensityof(Gamma(; k, λ), y)
        @test logdensityof(Gamma(k, σ), y) ≈ logdensityof(Gamma(; μ, ϕ), y)

        @test mean(Gamma()) ≈ 1.0
        @test var(Gamma()) ≈ 1.0
        @test std(Gamma()) ≈ 1.0

        @test mean(Gamma(k)) ≈ k
        @test var(Gamma(k)) ≈ k
        @test std(Gamma(k)) ≈ sqrt(k)

        for g in (Gamma(k, σ), Gamma(; k, λ), Gamma(; μ, ϕ))
            @test mean(g) ≈ μ
            @test var(g) ≈ k * σ^2
            @test std(g) ≈ sqrt(k) * σ
        end
    end

    @testset "SnedecorF" begin
        d = SnedecorF(3.0, 5.0)
        y = rand(d)
        @test logdensityof(d, y) ≈ logdensityof(Dists.FDist(3.0, 5.0), y)
    end

    @testset "NormalInvChiSq" begin
        d = NormalInvChiSq(1.5, 4.0, 2.0, 5.0)
        @test (d ▷ Normal) == StudentT(5.0, 1.5, sqrt(4.0 * 1.5))
    end

    @testset "LKJCholesky" begin
        D = LKJCholesky{(:k, :η)}
        par = transform(asparams(D, (k = 4,)), randn(1))
        d = D(merge((k = 4,), par))
        # @test params(d) == par

        η = par.η
        logη = log(η)

        y = rand(d)
        η = par.η
        ℓ = logdensity_def(LKJCholesky(4, η), y)
        @test ℓ ≈ logdensity_def(LKJCholesky(k = 4, logη = logη), y)
    end
end

@testset "mkernel and mbind" begin
    κ = mkernel(Dirac)
    @test rand(κ(1.1)) == 1.1

    k1 = mkernel() do x
        Normal(x, x^2)
    end
    @test k1(3) == Normal(3, 9)

    f = x -> Normal(x, 2.0)
    joint = mbind(f, Normal(), tuple)
    @test joint == (Normal() ▷ mkernel(f, tuple))
    xy = rand(joint)
    @test logdensityof(joint, xy) ≈
          logdensityof(Normal(), xy[1]) + logdensityof(Normal(xy[1], 2.0), xy[2])
end

@testset "For" begin
    FORDISTS = [
        For(1:10) do j
            Normal(μ = j)
        end
        For(4, 3) do μ, σ
            Normal(μ, σ)
        end
        For(1:4, 1:4) do μ, σ
            Normal(μ, σ)
        end
        For(eachrow(rand(4, 2))) do x
            Normal(x[1], x[2])
        end
        For(rand(4), rand(4)) do μ, σ
            Normal(μ, σ)
        end
    ]

    for d in FORDISTS
        @info "testing $d"
        @test logdensity_def(d, rand(d)) isa Float64
    end
end

function MeasureTheory.:(⋅)(μ::Normal, kernel)
    m = kernel(μ)
    Normal(μ = m.μ.μ, σ = sqrt(m.μ.σ^2 + m.σ^2))
end
struct AffinePushfwdMap{S,T}
    B::S
    β::T
end
(a::AffinePushfwdMap)(x) = a.B * x + a.β
function (a::AffinePushfwdMap)(p::Normal)
    Normal(μ = a.B * mean(p) + a.β, σ = sqrt(a.B * p.σ^2 * a.B'))
end

# @testset "DynamicFor" begin
#     mc = Chain(Normal(μ = 0.0)) do x
#         Normal(μ = x)
#     end
#     r = rand(mc)

#     # Check that `r` is now deterministic
#     @test logdensity_def(mc, take(r, 100)) == logdensity_def(mc, take(r, 100))

#     d2 = For(r) do x
#         Normal(μ = x)
#     end

#     @test let r2 = rand(d2)
#         logdensity_def(d2, take(r2, 100)) == logdensity_def(d2, take(r2, 100))
#     end
# end

@testset "Product of Diracs" begin
    x = randn(3)
    t = as(productmeasure(Dirac.(x)))
    @test transform(t, []) == x
end

# using DynamicIterators: trace, TimeLift

# @testset "Univariate chain" begin
#     ξ0 = 1.
#     x = 1.2
#     P0 = 1.0

#     Φ = 0.8
#     β = 0.1
#     Q = 0.2

#     μ = Normal(μ=ξ0, σ=sqrt(P0))
#     kernel = MeasureTheory.kernel(Normal; μ=AffinePushfwdMap(Φ, β), σ=MeasureTheory.AsConst(Q))

#     @test (μ ⋅ kernel).μ == Normal(μ = 0.9, σ = 0.824621).μ

#     chain = Chain(kernel, μ)

#     dyniterate(iter::TimeLift, ::Nothing) = dyniterate(iter, 0=>nothing)
#     tr1 = trace(TimeLift(chain), nothing, u -> u[1] > 15)
#     tr2 = trace(TimeLift(rand(Random.GLOBAL_RNG, chain)), nothing, u -> u[1] > 15)
#     collect(Iterators.take(chain, 10))
#     collect(Iterators.take(rand(Random.GLOBAL_RNG, chain), 10))
# end

@testset "rootmeasure/logpdf" begin
    x = rand(Normal())
    @test logdensity_rel(Normal(), rootmeasure(Normal()), x) ≈ logdensityof(Normal(), x)
end

@testset "Transforms" begin
    t = as𝕀
    @testset "pushfwd with tvtransform" begin
        μ = Normal()
        ν = pushfwd(tvtransform(t), μ)
        @test ν isa PushforwardMeasure
        @test ν == (tvtransform(t) ⋄ μ)
        @test as(ν) == t
        x = rand(μ)
        @test logdensity_def(μ, x) ≈ logdensity_def(pushfwd(tvtransform(TV.inverse(t)), ν), x)
        test_transport(ν, μ)
        test_transport(pushfwd(tvtransform(TV.asℝ₊), Normal()), Normal())
        test_transport(pushfwd(tvtransform(Ordered(3)), Normal()^3), Normal()^3)
        @test isnan(transport_to(Normal(), pushfwd(tvtransform(TV.asℝ₊), Normal()))(-1.0))
    end

    @testset "pullbck with tvtransform" begin
        ν = Uniform()
        μ = pullbck(tvtransform(t), ν)
        @test μ isa PushforwardMeasure
        @test μ == (ν ⊙ tvtransform(t))
        @test as(μ) == TV.asℝ
        y = rand(ν)
        @test logdensity_def(ν, y) ≈ logdensity_def(pullbck(tvtransform(TV.inverse(t)), μ), y)

        d_dir = Dirichlet([2.0, 3.0, 4.0])
        pb_dir = pullbck(tvtransform(as(d_dir)), d_dir)
        @test rootmeasure(pb_dir) == MeasureBase.LebesgueBase()^2
        z_dir = [0.2, -0.4]
        y_dir, lj_dir = TV.transform_and_logjac(as(d_dir), z_dir)
        @test logdensityof(pb_dir, z_dir) ≈ logdensityof(d_dir, y_dir) + lj_dir

        pf_simp = pushfwd(tvtransform(as(d_dir)), Normal()^2)
        @test rootmeasure(pf_simp) == Lebesgue(MeasureBase.StdSimplex(3))
        @test logdensity_rel(pf_simp, d_dir, y_dir) ≈ logdensityof(pf_simp, y_dir) - logdensityof(d_dir, y_dir)

        rt_dir = pushfwd(tvtransform(as(d_dir)), pb_dir)
        @test rootmeasure(rt_dir) == Lebesgue(MeasureBase.StdSimplex(3))
        @test logdensityof(rt_dir, y_dir) ≈ logdensityof(d_dir, y_dir)

        pb_non_simplex = pullbck(tvtransform(as(d_dir)), Normal()^3)
        @test pb_non_simplex.style isa MeasureBase.PushfwdRootMeasure
    end

    @testset "Pushforward and Pullback deprecations" begin
        @test (@test_deprecated Pushforward(TV.asℝ₊, Normal())) == pushfwd(tvtransform(TV.asℝ₊), Normal())
        @test (@test_deprecated Pushforward(TV.asℝ₊, MeasureBase.LebesgueBase(), MeasureTheory.Static.False())) ==
              pushfwd(tvtransform(TV.asℝ₊), MeasureBase.LebesgueBase(), MeasureBase.PushfwdRootMeasure())
        @test (@test_deprecated Pullback(TV.as𝕀, Uniform())) == pullbck(tvtransform(TV.as𝕀), Uniform())
        @test (@test_deprecated Pullback(TV.as𝕀, MeasureBase.LebesgueBase(), false)) ==
              pullbck(tvtransform(TV.as𝕀), MeasureBase.LebesgueBase(), MeasureBase.PushfwdRootMeasure())
    end
end

@testset "Likelihood" begin
    dps = [(Normal(), 2.0)
    # (Pushforward(as((μ=asℝ,)), Normal()^1), (μ=2.0,))
    ]

    ℓs = [
        Likelihood(Normal{(:μ,)}, 3.0),
        # Likelihood(kernel(Normal, x -> (μ=x, σ=2.0)), 3.0)
    ]

    for (d, p) in dps
        for ℓ in ℓs
            @test logdensityof(∫(ℓ, d), p) ≈ logdensityof(d, p) + logdensityof(ℓ.k(p), ℓ.x)
        end
    end
end

@testset "Reproducibility" begin

    function repro(D::Type, args, nt = NamedTuple())
        t = asparams(D{args}, nt)
        d = D(transform(t, randn(TV.dimension(t))))
        r(d) = rand(Random.MersenneTwister(1), d)
        logdensityof(d, r(d)) == logdensityof(d, r(d))
    end

    function repro(d0::AbstractMeasure, nt = NamedTuple())
        t = asparams(d0, nt)
        C = MeasureTheory.ConstructionBase.constructorof(typeof(d0))
        d = C(transform(t, randn(TV.dimension(t))))
        r(d) = rand(Random.MersenneTwister(1), d)
        logdensityof(d, r(d)) == logdensityof(d, r(d))
    end

    @testset "Bernoulli" begin
        @test repro(Bernoulli, (:p,))
    end
    @testset "Binomial" begin
        @test repro(Binomial, (:n, :p), (n = 10,))
    end

    @testset "Beta" begin
        @test repro(Beta, (:α, :β))
    end

    @testset "BetaBinomial" begin
        @test repro(BetaBinomial, (:n, :α, :β), (n = 10,))
    end

    @testset "Cauchy" begin
        @test repro(Cauchy, (:μ, :σ))
    end

    @testset "Dirichlet" begin
        @test repro(Dirichlet(ones(3)))
    end

    @testset "Exponential" begin
        @test repro(Exponential, (:λ,))
    end

    @testset "Gumbel" begin
        @test repro(Gumbel, (:μ, :β))
    end

    @testset "InverseGamma" begin
        @test repro(InverseGamma, (:shape, :σ))
    end

    @testset "Laplace" begin
        @test repro(Laplace, (:μ, :σ))
    end

    @testset "LKJCholesky" begin
        @test repro(LKJCholesky, (:k, :η), (k = 3,))
    end

    @testset "Multinomial" begin
        @test repro(Multinomial(10, fill(1 / 3, 3)), (n = 10,))
    end

    @testset "MvNormal" begin
        @test repro(MvNormal(μ = zeros(3)))

        σ = LowerTriangular(randn(3, 3))
        Σ = σ * σ'
        d = MvNormal(σ = σ)
        x = rand(d)
        @test logdensityof(d, x) ≈ logdensityof(Dists.MvNormal(Σ), x)
        @test logdensityof(MvNormal(zeros(3), σ), x) ≈ logdensityof(d, x)
    end

    @testset "NegativeBinomial" begin
        @test repro(NegativeBinomial, (:r, :p))
    end

    @testset "Normal" begin
        @test repro(Normal, (:μ, :σ))
    end

    @testset "Poisson" begin
        @test repro(Poisson, (:λ,))
    end

    @testset "StudentT" begin
        @test repro(StudentT, (:ν, :μ))
    end

    @testset "Uniform" begin
        @test repro(Uniform, ())
    end
end

@testset "ProductMeasure" begin
    d = For(1:10) do j
        Poisson(exp(j))
    end
    x = Vector{Int16}(undef, 10)
    @test rand!(d, x) isa Vector
    @test rand(d) isa Vector

    @testset "Indexed by Generator" begin
        d = For((j^2 for j in 1:10)) do i
            Poisson(i)
        end
        x = Vector{Int16}(undef, 10)
        @test rand!(d, x) isa Vector
        # @test rand(d) isa MeasureTheory.RealizedSamples
    end

    @testset "Indexed by multiple Ints" begin
        d = For(2, 3) do μ, σ
            Normal(μ, σ)
        end
        x = Matrix{Float16}(undef, 2, 3)
        @test rand!(d, x) isa Matrix{Float16}
        @test rand(MeasureBase.GenContext{Float16}(Random.default_rng()), d) isa Matrix{Float16}
    end
end

@testset "Show methods" begin
    @testset "PowerMeasure" begin
        @test repr(Lebesgue(ℝ)^5) == "Lebesgue(ℝ) ^ 5"
        @test repr(Lebesgue(ℝ)^(3, 2)) == "Lebesgue(ℝ) ^ (3, 2)"
    end
end

@testset "Half measures" begin
    @testset "HalfNormal" begin
        d = Normal(σ = 3)
        h = HalfNormal(3)
        x = rand(h)
        @test densityof(h, x) ≈ 2 * densityof(d, x)
    end

    @testset "HalfCauchy" begin
        d = Cauchy(σ = 3)
        h = HalfCauchy(3)
        x = rand(h)
        @test densityof(h, x) ≈ 2 * densityof(d, x)
    end

    @testset "HalfStudentT" begin
        d = StudentT(ν = 2, σ = 3)
        h = HalfStudentT(2, 3)
        x = rand(h)
        @test densityof(h, x) ≈ 2 * densityof(d, x)
    end
end

@testset "MvNormal" begin
    Q, R = qr(randn(4, 2))
    D = Diagonal(sign.(diag(R)))
    Q = Matrix(Q) * D
    R = D * R

    z = randn(2)

    ℓ = logdensityof(MvNormal((σ = R,)), z)
    @test ℓ ≈ logdensityof(Dists.MvNormal(R * R'), z)
    @test ℓ ≈ logdensityof(MvNormal((σ = Q * R,)), Q * z)
end

@testset "AffinePushfwd" begin
    testmeasures = [
        (Normal, NamedTuple())
        (Cauchy, NamedTuple())
        (Laplace, NamedTuple())
        (StudentT, (ν = 3,))
    ]

    using Test
    function test_noerrors(d)
        x = rand(d)
        @test logdensityof(d, x) isa Real
        @test logdensity_def(d, x) isa Real
    end

    for (M, nt) in testmeasures
        for p in [(μ = 1,), (μ = 1, σ = 2), (μ = 1, λ = 2), (σ = 2,), (λ = 2,)]
            d = M(merge(nt, p))
            @info "Testing $d"
            test_noerrors(d)
        end
        # for n in 1:3
        #     @show n
        #     for k in 1:n
        #         @show k
        #         pars = [(μ=randn(n),), (μ=randn(n),σ=randn(n,k)), (μ=randn(n),λ=randn(k,n)), (σ=randn(n,k),), (λ=randn(k,n),)]
        #         for p in pars
        #             @show p
        #             d = M(merge(nt, p))
        #             test_noerrors(d)
        #         end
        #     end
        # end
    end
end

@testset "AffineTransform" begin
    f = AffineTransform((μ = 3, σ = 2))
    @test f(inverse(f)(1)) == 1
    @test inverse(f)(f(1)) == 1

    f = AffineTransform((μ = 3, λ = 2))
    @test f(inverse(f)(1)) == 1
    @test inverse(f)(f(1)) == 1

    f = AffineTransform((σ = 2,))
    @test f(inverse(f)(1)) == 1
    @test inverse(f)(f(1)) == 1

    f = AffineTransform((λ = 2,))
    @test f(inverse(f)(1)) == 1
    @test inverse(f)(f(1)) == 1

    f = AffineTransform((μ = 3,))
    @test f(inverse(f)(1)) == 1
    @test inverse(f)(f(1)) == 1

    f = AffineTransform((σ = [1 2; 2 1],))
    @test f(inverse(f)([1 2; 2 1])) == [1 2; 2 1]
    @test inverse(f)(f([1 2; 2 1])) == [1 2; 2 1]
end

@testset "AffinePushfwd" begin
    unif = ∫(x -> 0 < x < 1, Lebesgue(ℝ))
    f1 = AffineTransform((μ = 3.0, σ = 2.0))
    f2 = AffineTransform((μ = 3.0, λ = 2.0))
    f3 = AffineTransform((μ = 3.0,))
    f4 = AffineTransform((σ = 2.0,))
    f5 = AffineTransform((λ = 2.0,))

    for f in [f1, f2, f3, f4, f5]
        par = getfield(f, :par)
        @test AffinePushfwd(par)(unif) == AffinePushfwd(f, unif)
        @test densityof(AffinePushfwd(f, AffinePushfwd(inverse(f), unif)), 0.5) == 1
    end

    d = ∫exp(x -> -x^2, Lebesgue(ℝ))

    μ = randn(3)
    # σ = LowerTriangular(randn(3, 3))
    σ = let x = randn(10, 3)
        cholesky(x' * x).L
    end
    λ = inv(σ)

    x = randn(3)

    @test logdensity_def(AffinePushfwd((μ = μ, σ = σ), d^3), x) ≈
          logdensity_def(AffinePushfwd((μ = μ, λ = λ), d^3), x)
    @test logdensity_def(AffinePushfwd((σ = σ,), d^3), x) ≈
          logdensity_def(AffinePushfwd((λ = λ,), d^3), x)
    @test logdensity_def(AffinePushfwd((μ = μ,), d^3), x) ≈ logdensity_def(d^3, x - μ)

    d = ∫exp(x -> -x^2, Lebesgue(ℝ))
    a = AffinePushfwd((σ = [1 0]',), d^1)
    x = [randn(), 1.0 + abs(randn())]
    y = randn(1)
    @test MeasureBase.unsafe_logdensityof(a, x) ≈ logdensityof(d, inverse(a.f)(x)[1])
    @test !insupportof(a, x)
    @test logdensityof(a, x) == -Inf
    @test logdensityof(a, a.f(y)) ≈ logdensityof(d^1, y)

    b = AffinePushfwd((λ = [1 0]'',), d^1)
    @test MeasureBase.unsafe_logdensityof(b, x) ≈ logdensityof(d, inverse(b.f)(x)[1])
    @test !insupportof(b, x)
    @test logdensityof(b, x) == -Inf
    @test logdensityof(b, b.f(y)) ≈ logdensityof(d^1, y)
end

@testset "IfElseMeasure" begin
    p = rand()
    x = randn()

    @test let
        a = logdensityof(IfElse.ifelse(Bernoulli(p), Normal(), Normal()), x)
        b = logdensityof(Normal(), x)
        a ≈ b
    end

    @test let
        a = logdensityof(IfElse.ifelse(Bernoulli(p), Normal(2, 3), Normal()), x)
        b = logdensityof(p * Normal(2, 3) + (1 - p) * Normal(), x)
        a ≈ b
    end
end

@testset "https://github.com/JuliaMath/MeasureTheory.jl/issues/217" begin
    d = For(rand(3), rand(3)) do x, y
        Normal(x, y)
    end

    x = rand(d)

    @test logdensityof(d, x) isa Real
end

@testset "Normal smf" begin
    @test smf(Normal(0, 1), 0) == 0.5
    @test smf.((Normal(0, 1),), [0, 0]) == [0.5, 0.5]
end

affinepars_1d = [
    (;)
    (μ = randn(),)
    (σ = randn(),)
    (λ = randn(),)
    (μ = randn(), σ = randn())
    (μ = randn(), λ = randn())
]

smf_measures =
    [
        [Bernoulli(), Bernoulli(rand()), Bernoulli(logitp = randn())]
        [Beta(0.5 + 2 * rand(), 0.5 + 2 * rand())]
        [BetaPrime(0.5 + 2 * rand(), 0.5 + 2 * rand())]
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
        [ScaledInvChiSq(5.0, 1.5), SnedecorF(4.0, 6.0), HalfLaplace(1.5)]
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
        Cauchy.(affinepars_1d)
        Laplace.(affinepars_1d)
        Normal.(affinepars_1d)
        StudentT.(merge.(Ref((ν = 1 + 2 * rand(),)), affinepars_1d))
    ] |> vcat

@testset "smf" begin
    for μ in smf_measures
        test_smf(μ)
    end
end

@testset "more interface tests" begin
    for μ in smf_measures
        test_interface(μ)
    end
end

@testset "MeasureBase.proxy always returns AbstractMeasure" begin
    for μ in vcat(test_measures, smf_measures)
        if applicable(MeasureBase.proxy, μ)
            @test MeasureBase.proxy(μ) isa AbstractMeasure
        end
    end
end

@testset "No shadowed external bindings" begin
    checked_modules = [
        Base,
        MeasureBase,
        MeasureTheory.Statistics,
        MeasureTheory.InverseFunctions,
        MeasureTheory.DensityInterface,
        MeasureTheory.ConstructionBase,
        MeasureTheory.Random,
        MeasureTheory.LinearAlgebra,
        MeasureTheory.SpecialFunctions,
        MeasureTheory.LogExpFunctions,
        MeasureTheory.ChangesOfVariables,
        MeasureTheory.IfElse,
        MeasureTheory.KeywordCalls,
        MeasureTheory.Static,
        MeasureTheory.FillArrays,
        MeasureTheory.MappedArrays,
        MeasureTheory.ConstantRNGs,
        MeasureTheory.Pretty,
        MeasureTheory.StatsFuns,
        MeasureTheory.StaticArraysCore,
        ForwardDiff,
    ]
    shadowed = Tuple{Symbol,Symbol,Symbol}[]
    pkg_modules = Module[MeasureTheory]
    for ext_name in (
        :MeasureTheoryForwardDiffExt,
        :MeasureTheoryInfiniteArraysExt,
        :MeasureTheoryTransformVariablesExt,
        :MeasureTheoryDistributionsExt,
        :MeasureTheoryDistributionsTransformVariablesExt,
        :MeasureTheoryDistributionsInfiniteArraysExt,
    )
        ext_m = Base.get_extension(MeasureTheory, ext_name)
        ext_m isa Module && push!(pkg_modules, ext_m)
    end
    for pkg_m in pkg_modules, m in checked_modules, s in names(pkg_m; all = true)
        s in (nameof(pkg_m), :eval, :include) && continue
        startswith(String(s), "#") && continue
        if isdefined(m, s) && (m === MeasureBase || s in names(m))
            if getfield(pkg_m, s) !== getfield(m, s)
                push!(shadowed, (nameof(pkg_m), nameof(m), s))
            end
        end
    end
    @test isempty(shadowed)
end

function _collect_colon_imports!(out, ex, relfile, line = 1)
    ex isa Expr || return out
    if ex.head === :import && any(a -> a isa Expr && a.head === :(:), ex.args)
        push!(out, (relfile, line, string(ex)))
    end
    cur_line = line
    for a in ex.args
        if a isa LineNumberNode
            cur_line = a.line
        elseif a isa Expr
            _collect_colon_imports!(out, a, relfile, cur_line)
        end
    end
    return out
end

@testset "No colon in import statements" begin
    # Verify detector catches both single-line and multi-line symbol imports, while allowing `import Pkg` and `using Pkg: sym`
    probe = Tuple{String,Int,String}[]
    _collect_colon_imports!(probe, Meta.parseall("import Foo\nusing Foo: bar\nimport Baz:\n    qux\n"), "probe.jl")
    @test length(probe) == 1 && probe[1][2] == 3

    pkg_root = pkgdir(MeasureTheory)
    colon_imports = Tuple{String,Int,String}[]
    for subdir in ("src", "ext", "test")
        dir = joinpath(pkg_root, subdir)
        isdir(dir) || continue
        for (root, _, files) in walkdir(dir), f in files
            endswith(f, ".jl") || continue
            full = joinpath(root, f)
            rel = relpath(full, pkg_root)
            ast = Meta.parseall(read(full, String); filename = rel)
            _collect_colon_imports!(colon_imports, ast, rel)
        end
    end
    @test isempty(colon_imports)
end

@testset "PR #274 fresh review regressions" begin
    # 1. MvNormal with Cholesky precision Λ uses upper factor U (U' * U == Λ)
    Λ_mat = [5.0 2.0; 2.0 1.0]
    Σ_mat = inv(Λ_mat)
    μ_vec = [1.5, -0.5]
    x_mv = [1.0, 0.5]
    d_Λ = MvNormal(Λ = cholesky(Λ_mat))
    d_μΛ = MvNormal(μ = μ_vec, Λ = cholesky(Λ_mat))
    @test logdensityof(d_Λ, x_mv) ≈ logdensityof(Dists.MvNormal(Σ_mat), x_mv)
    @test logdensityof(d_μΛ, x_mv) ≈ logdensityof(Dists.MvNormal(μ_vec, Σ_mat), x_mv)
    @test cov(d_Λ) ≈ Σ_mat

    # 2. Sorted tie multiplicities, testvalue in Ordered domain, and Ordered edge cases
    sb2 = Sorted(Bernoulli(0.5), 2)
    @test sum(densityof(sb2, v) for v in ([0, 0], [0, 1], [1, 1])) ≈ 1.0
    sb3 = Sorted(Bernoulli(0.3), 3)
    @test sum(densityof(sb3, v) for v in ([0, 0, 0], [0, 0, 1], [0, 1, 1], [1, 1, 1])) ≈ 1.0
    sn3 = Sorted(Normal(), 3)
    tv_sn3 = testvalue(sn3)
    @test issorted(tv_sn3; lt = <)
    @test TV.transform(as(sn3), TV.inverse(as(sn3), tv_sn3)) ≈ tv_sn3
    @test TV.transform(Ordered(0), Float64[]) == Float64[]
    @test eltype(TV.transform(Ordered(TV.asℝ, 2), zeros(Float32, 2))) === Float32
    y_sat, ℓ_sat = TV.transform_and_logjac(Ordered(TV.as𝕀, 3), [50.0, 0.0, 0.0])
    @test issorted(y_sat) && ℓ_sat == -Inf

    # 3. Uniform(a, b) exact endpoints and out-of-support neighbors
    @test insupportof(Uniform(2.1, 2.4), 2.1)
    @test insupportof(Uniform(2.1, 2.4), 2.4)
    @test isfinite(logdensityof(Uniform(2.1, 2.4), 2.4))
    @test !insupportof(Uniform(3.1, 3.8), nextfloat(3.8))
    @test logdensityof(Uniform(3.1, 3.8), nextfloat(3.8)) == -Inf
    @test insupportof(Uniform(-1.0, 0.1), invsmf(Uniform(-1.0, 0.1), 1.0))

    # 4. AffinePushfwd basemeasure on interval Lebesgue and scalar scale over PowerMeasure
    d_int = AffinePushfwd((μ = 10.0, σ = 2.0), Lebesgue(MeasureBase.IntervalSets.ClosedInterval(0.0, 1.0)))
    @test insupportof(d_int, 11.0) && insupportof(basemeasure(d_int), 11.0)
    @test logdensityof(AffinePushfwd((λ = 0.5,), Normal()^2), [1.0, 2.0]) ≈
          logdensityof(Normal(λ = 0.5)^2, [1.0, 2.0])
    @test logdensityof(AffinePushfwd((σ = 2.0,), Normal()^2), [1.0, 2.0]) ≈
          logdensityof(Normal(σ = 2.0)^2, [1.0, 2.0])
    @test logdensityof(AffinePushfwd((μ = [1.0, -1.0], σ = 2.0), Normal()^2), [1.5, 0.5]) ≈
          logdensityof(productmeasure([Normal(1.0, 2.0), Normal(-1.0, 2.0)]), [1.5, 0.5])
    @test !insupportof(Normal(2.0, 3.0), [1.0, 2.0])
    @test !insupportof(MvNormal(μ = zeros(3)), [1.0, 2.0])

    # 5. Binomial smf edge cases and _clamp_count with Bool / narrow integers
    @test smf(Binomial(10, 1.0), 10) == 1.0
    @test smf(Binomial(10, 0.0), -1) == 0.0
    @test smf(Binomial(10, 0.3), Inf) == 1.0
    @test isnan(smf(Binomial(10, 0.3), NaN))
    @test logdensityof(Binomial(10, 0.3), false) ≈ logdensityof(Binomial(10, 0.3), 0)
    @test logdensityof(BetaBinomial(10, 2, 3), true) ≈ logdensityof(BetaBinomial(10, 2, 3), 1)
    @test logdensityof(Binomial(200, 0.3), Int8(5)) ≈ logdensityof(Binomial(200, 0.3), 5)

    # 6. NormalInvChiSq extreme σ and IfElseMeasure with extreme logitp
    nic = NormalInvChiSq(0.0, 1.0, 1.0, 2.0)
    @test logdensityof(nic, (μ = 1.0, σ = 2.5)) ≈
          logdensityof(ScaledInvChiSq(2.0, 1.0), 2.5^2) + log(2) + log(2.5) +
          logdensityof(Normal(μ = 0.0, σ² = 2.5^2), 1.0)
    @test logdensityof(nic, (μ = 0.0, σ = 1e-200)) == -Inf
    @test isfinite(logdensityof(nic, (μ = 1.0, σ = 1e200)))
    @test !insupportof(nic, "not_a_namedtuple")
    @test logdensityof(nic, (μ = 0.0, σ = -1.0)) == -Inf
    @test_throws ArgumentError logdensityof(nic, "not_a_namedtuple")
    ie_hi = IfElse.ifelse(Bernoulli(logitp = 50.0), Dirac(1), Dirac(0))
    @test logdensityof(ie_hi, 0) ≈ -50.0
    b_tricky = Bernoulli(logitp = -0.176618)
    @test invsmf(b_tricky, 1, smf(b_tricky, 1, 0)) == 0
    @test smf(Bernoulli(logitp = -50.0), 0, 1) ≈ exp(-50.0)

    # 7. mkernel, asparams, AsConst inverse, For over Generator, and Half symmetry check
    @test mkernel(Normal)((μ = 0.0, σ = 1.0)) == Normal(0.0, 1.0)
    @test mkernel(Normal{(:μ,)})((μ = 2.0,)) == Normal(μ = 2.0)
    @test TV.dimension(MeasureTheory.asparams(Normal(2.0, 3.0))) == 2
    t_bin = MeasureTheory.asparams(Binomial{(:n, :p)}, (n = 10,))
    z_bin = TV.inverse(t_bin, (n = 10, p = 0.3))
    @test z_bin isa Vector{Float64}
    @test TV.transform(t_bin, z_bin).p ≈ 0.3
    fg = For(i -> Normal(σ = i), (j^2 for j in 1:3))
    @test length(rand(fg)) == 3
    @test basemeasure(fg) isa For
    f_het = For(j -> j == 1 ? Normal() : Normal(0.0, 2.0), 1:2)
    @test logdensityof(f_het, [0.5, -0.5]) ≈ logdensityof(Normal(), 0.5) + logdensityof(Normal(0.0, 2.0), -0.5)
    @test_throws ArgumentError HalfNormal(2.0, 3.0)

    # 8. pushfwd(tvtransform(...)) out-of-support safety and CorrCholesky round-trip
    pf_pos = pushfwd(tvtransform(TV.asℝ₊), Normal())
    @test !insupportof(pf_pos, -1.0)
    @test logdensityof(pf_pos, -1.0) == -Inf
    @test logdensityof(IfElse.ifelse(Bernoulli(0.5), pf_pos, Normal()), -1.0) ≈
          log(0.5) + logdensityof(Normal(), -1.0)
    cc = CorrCholesky(3)
    z_cc = [0.2, -0.4, 0.7]
    C_cc = TV.transform(cc, z_cc)
    @test C_cc isa Cholesky
    @test TV.inverse(cc, C_cc) ≈ z_cc
    @test TV.inverse(cc, C_cc.L) ≈ z_cc
    @test TV.inverse(cc, C_cc.U) ≈ z_cc
end

@testset "PR #274 review Part 2" begin
    # 11. Full-rank MvNormal / AffinePushfwd uses PowerMeasure{LebesgueBase} rootmeasure;
    #     lower-dimensional embeddings use SubspaceLebesgue with proper subspace checks.
    @test rootmeasure(MvNormal(μ = zeros(2))) == MeasureBase.LebesgueBase()^2
    @test rootmeasure(MvNormal(σ = LowerTriangular([2.0 0.0; 1.0 3.0]))) == MeasureBase.LebesgueBase()^2
    @test rootmeasure(MvNormal(Σ = cholesky(Symmetric([4.0 1.0; 1.0 2.0])))) == MeasureBase.LebesgueBase()^2
    @test logdensity_rel(MvNormal(μ = zeros(2)), Normal()^2, zeros(2)) ≈ 0.0
    d_mv1 = MvNormal(μ = [1.0, -1.0])
    d_mv2 = MvNormal(σ = [2.0 0.0; 0.5 1.5])
    x2 = [0.4, -0.2]
    @test logdensity_rel(d_mv1, d_mv2, x2) ≈ logdensityof(d_mv1, x2) - logdensityof(d_mv2, x2)
    d_mix_mv = IfElse.ifelse(Bernoulli(0.3), d_mv1, d_mv2)
    @test isfinite(logdensityof(d_mix_mv, x2))

    # Subspace SubspaceLebesgue: mutually singular lines reject logdensity_rel, same subspace succeeds
    sub_x1 = MvNormal(σ = reshape([1.0, 0.0], 2, 1))
    sub_x2 = MvNormal(σ = reshape([2.0, 0.0], 2, 1))
    sub_y1 = MvNormal(σ = reshape([0.0, 1.0], 2, 1))
    @test insupportof(sub_x1, [1.5, 0.0])
    @test !insupportof(sub_x1, [1.5, 0.5])
    @test logdensityof(sub_x1, [1.5, 0.5]) == -Inf
    @test all(isnan, MeasureBase.transport_to_std(MeasureBase.StdNormal, sub_x1, [1.5, 0.5]))
    @test logdensity_rel(sub_x1, sub_x2, [1.5, 0.0]) ≈
          logdensityof(sub_x1, [1.5, 0.0]) - logdensityof(sub_x2, [1.5, 0.0])
    @test_throws ArgumentError logdensity_rel(sub_x1, sub_y1, [0.0, 0.0])

    # Scale-aware tolerance on shifted SubspaceLebesgue at x == zeros(m)
    sub_shifted = MvNormal(μ = [3.0, 0.0], σ = reshape([1.0, 0.0], 2, 1))
    @test insupportof(sub_shifted, [0.0, 0.0])
    @test insupportof(basemeasure(sub_shifted), [0.0, 0.0])

    # Discrete parent under vector AffinePushfwd keeps discrete base measure (no bogus -logjac)
    d_disc_aff = AffinePushfwd((μ = [1, 2],), Poisson(2.0)^2)
    @test !(rootmeasure(d_disc_aff) isa MeasureTheory.SubspaceLebesgue)

    # Non-injective wide σ, rank-deficient tall σ, and mismatched parent dimensions throw on basemeasure
    d_wide = AffinePushfwd((σ = [1.0 0.0 1.0; 0.0 1.0 1.0],), Normal()^3)
    @test_throws ArgumentError basemeasure(d_wide)
    d_tall_rankdef = AffinePushfwd((σ = [0.1 0.3; 0.7 2.1; 1.3 3.9],), Normal()^2)
    @test_throws ArgumentError basemeasure(d_tall_rankdef)
    @test_throws DimensionMismatch basemeasure(AffinePushfwd((μ = zeros(2),), Normal()^3))
    @test_throws DimensionMismatch basemeasure(AffinePushfwd((σ = Diagonal(ones(2)),), Normal()^3))
    @test_throws DimensionMismatch basemeasure(AffinePushfwd((σ = ones(3, 2),), Normal()^3))

    # Negative-integer discrete support under negative-scale AffinePushfwd (both NoSMFInverse and full invsmf)
    d_neg_int = AffinePushfwd((μ = 0.5, σ = -0.25), asmeasure(Dists.DiscreteUniform(-3, 2)))
    @test smf(d_neg_int, -0.5) == 0.0
    @test smf(d_neg_int, 1.25) == 1.0
    @test issorted(smf.(Ref(d_neg_int), -0.5:0.25:1.5))
    @test invsmf(d_neg_int, 0.5) isa MeasureBase.NoSMFInverse
    d_neg_shifted_bin = AffinePushfwd((μ = 0.5, σ = -0.25), AffinePushfwd((μ = -3,), Binomial(6, 0.4)))
    test_smf(d_neg_shifted_bin)
    @test invsmf(d_neg_shifted_bin, 1.0) == 1.25

    # 12. Factorization (Cholesky & LU) passed directly to AffinePushfwd
    Σ_c = [4.0 1.2; 1.2 2.5]
    C_Σ = cholesky(Symmetric(Σ_c))
    d_af_chol_σ = AffinePushfwd((μ = [0.5, -0.5], σ = C_Σ), Normal()^2)
    @test cov(d_af_chol_σ) ≈ Σ_c
    @test length(rand(d_af_chol_σ)) == 2
    @test logdensityof(d_af_chol_σ, [0.8, -0.2]) ≈
          logdensityof(Dists.MvNormal([0.5, -0.5], Σ_c), [0.8, -0.2])

    Λ_c = [5.0 2.0; 2.0 1.0]
    d_af_chol_λ = AffinePushfwd((λ = cholesky(Symmetric(Λ_c)),), Normal()^2)
    @test cov(d_af_chol_λ) ≈ inv(Λ_c)
    @test logdensityof(d_af_chol_λ, [0.8, -0.2]) ≈
          logdensityof(Dists.MvNormal(inv(Λ_c)), [0.8, -0.2])

    A_lu = lu([2.0 0.5; -0.3 1.5])
    d_af_lu_σ = AffinePushfwd((σ = A_lu,), Normal()^2)
    d_af_mat_σ = AffinePushfwd((σ = [2.0 0.5; -0.3 1.5],), Normal()^2)
    @test cov(d_af_lu_σ) ≈ cov(d_af_mat_σ)
    @test logdensityof(d_af_lu_σ, [0.8, -0.2]) ≈ logdensityof(d_af_mat_σ, [0.8, -0.2])
    @test length(rand(d_af_lu_σ)) == 2
    @test MeasureTheory.solve(lu(ones(1, 1)), [3.0]) ≈ [3.0]

    @testset "AffinePushfwd batched kernels, getdof, Adapt, and SubspaceLebesgue (#279)" begin
        @test Base.isdeprecated(MeasureTheory, :OrthoLebesgue)

        μ2 = [0.5, -1.2]
        L2 = LowerTriangular([2.0 0.0; -0.6 1.5])
        U2 = UpperTriangular([1.5 0.4; 0.0 0.8])
        d_σ = AffinePushfwd((μ = μ2, σ = L2), Normal()^2)
        d_λ = AffinePushfwd((μ = μ2, λ = U2), Normal()^2)
        d_s = AffinePushfwd((μ = μ2, σ = 2.5), Normal()^2)
        d_chol = AffinePushfwd((μ = μ2, σ = cholesky(Symmetric(Matrix(L2 * L2')))), Normal()^2)
        d_lu = AffinePushfwd((μ = μ2, σ = lu(Matrix(L2))), Normal()^2)

        for d_af in (d_σ, d_λ, d_s, d_chol, d_lu)
            @test getdof(d_af) == 2
            @test MeasureBase.fast_dof(d_af) == 2
            @test MeasureBase.gettransform(d_af) == d_af.f
            test_interface(d_af)
            test_transport(d_af, Normal()^2)

            Y_mat = randn(2, 5)
            @test logdensities(d_af, Y_mat) ≈ [logdensityof(d_af, Y_mat[:, j]) for j in 1:5]
            Y_3d = randn(2, 3, 4)
            @test logdensities(d_af, Y_3d) ≈ [logdensityof(d_af, Y_3d[:, i, j]) for i in 1:3, j in 1:4]

            Z_std = randn(2, 4)
            Y_from = MeasureBase.batched_transport_from_std(MeasureBase.StdNormal, d_af, Z_std)
            @test size(Y_from) == (2, 4)
            @test MeasureBase.batched_transport_to_std(MeasureBase.StdNormal, d_af, Y_from) ≈ Z_std

            B32 = MeasureBase.batched_rand_impl(MeasureBase.GenContext{Float32}(), d_af, (3, 2))
            @test size(B32) == (2, 3, 2)
            @test eltype(B32) === Float32
        end

        # Adapt support
        d_f32 = MeasureBase.Adapt.adapt(Array{Float32}, AffinePushfwd((μ = [1.0, 2.0], σ = [2.0 0.0; 0.5 1.5]), Normal()^2))
        @test eltype(d_f32.μ) === Float32 && eltype(d_f32.σ) === Float32

        # Non-injective wide AffinePushfwd reports NoDOF
        @test getdof(d_wide) isa MeasureBase.NoDOF
        @test MeasureBase.fast_dof(d_wide) isa MeasureBase.NoDOF
        @test_throws ArgumentError logdensities(d_wide, randn(2, 3))

        # Multi-step basemeasure parent (Cauchy()^2) does not double-count base logweights
        d_cauchy2 = AffinePushfwd((μ = [1.0, -0.5], σ = Diagonal([2.0, 3.0])), Cauchy()^2)
        Yc = [1.5 -0.2 0.0; 0.4 -2.0 1.1]
        expected_c = [
            logdensityof(Cauchy(1.0, 2.0), Yc[1, j]) + logdensityof(Cauchy(-0.5, 3.0), Yc[2, j])
            for j in 1:3
        ]
        @test [logdensityof(d_cauchy2, Yc[:, j]) for j in 1:3] ≈ expected_c
        @test logdensities(d_cauchy2, Yc) ≈ expected_c

        # Tall rectangular subspace embedding batched logdensities & transport masking
        A_sub = [1.0 0.0; 0.0 2.0; 1.0 -1.0]
        μ_sub = [0.5, -0.5, 1.0]
        d_sub = AffinePushfwd((μ = μ_sub, σ = A_sub), Normal()^2)
        @test rootmeasure(d_sub) isa MeasureTheory.SubspaceLebesgue
        @test getdof(d_sub) == 2
        @test MeasureBase.fast_dof(d_sub) == 2
        z1, z2 = [0.3, -0.7], [-1.1, 0.4]
        y_on1 = d_sub.f(z1)
        y_off = y_on1 .+ [0.0, 0.0, 0.25]
        y_on2 = d_sub.f(z2)
        Y_sub = hcat(y_on1, y_off, y_on2)
        lds_sub = logdensities(d_sub, Y_sub)
        @test lds_sub[1] ≈ logdensityof(d_sub, y_on1)
        @test lds_sub[2] == -Inf
        @test lds_sub[3] ≈ logdensityof(d_sub, y_on2)
        lds_root = logdensities(rootmeasure(d_sub), Y_sub)
        @test lds_root == [0.0, -Inf, 0.0]
        U_sub = MeasureBase.batched_transport_to_std(MeasureBase.StdNormal, d_sub, Y_sub)
        @test U_sub[:, 1] ≈ z1
        @test all(isnan, U_sub[:, 2])
        @test U_sub[:, 3] ≈ z2
    end

    # 13. pushfwd / pullbck VectorTransform root-measure collapse
    pf_arr = pushfwd(tvtransform(as(Array, as𝕀, 3)), Normal()^3)
    @test rootmeasure(pf_arr) == MeasureBase.LebesgueBase()^3
    y_u3 = [0.25, 0.5, 0.75]
    @test logdensity_rel(pf_arr, Uniform()^3, y_u3) ≈ logdensityof(pf_arr, y_u3)

    pf_ord = pushfwd(tvtransform(Ordered(3)), Normal()^3)
    @test rootmeasure(pf_ord) == MeasureBase.LebesgueBase()^3
    y_ord = [-1.0, 0.2, 1.5]
    @test isfinite(logdensity_rel(pf_ord, Sorted(Normal(), 3), y_ord))

    # 14. Extreme floats, Multinomial testvalue with zero-prob category, For array-variate, discrete neg-scale smf
    @test logdensityof(Exponential(logλ = 1000.0), 0.0) == 1000.0
    @test logdensityof(Exponential(logβ = -1000.0), 0.0) == 1000.0
    @test ForwardDiff.derivative(x -> logdensity_def(Exponential(logλ = 2.0), x), 0.0) ≈ -exp(2.0)
    @test logdensityof(Poisson(logλ = -Inf), 0) == 0.0
    @test logdensityof(Poisson(logλ = -Inf), 1) == -Inf
    @test logdensity_def(Normal(σ² = 1e308), 2e154) ≈ -2.0
    @test logdensity_def(Normal(τ = 1e-308), 2e154) ≈ -2.0
    @test isfinite(MeasureBase.logdensity_rel_def(Normal(0.0, 1e-200), Normal(0.0, 1e200), 0.0))
    @test MeasureBase.logdensity_rel_def(Normal(1e200, 1e200), Normal(0.0, 1e200), 1e200) ≈ 0.5

    d_mn_zero = Multinomial(5, [0.0, 0.4, 0.6])
    @test insupportof(d_mn_zero, testvalue(d_mn_zero))
    @test isfinite(logdensityof(d_mn_zero, testvalue(d_mn_zero)))

    d_for_mv2d = For(2, 3) do i, j
        MvNormal(μ = [float(i), float(j)])
    end
    x_for_mv2d = rand(d_for_mv2d)
    @test isfinite(logdensityof(d_for_mv2d, x_for_mv2d))

    d_neg_bern = AffinePushfwd((σ = -1.0,), Bernoulli(0.3))
    @test smf(d_neg_bern, -1.5) == 0.0
    @test smf(d_neg_bern, -1.0) ≈ 0.3
    @test smf(d_neg_bern, -0.5) ≈ 0.3
    @test smf(d_neg_bern, 0.0) == 1.0
    @test invsmf(d_neg_bern, 0.3) == -1.0
    @test invsmf(d_neg_bern, 1.0) == 0.0
    @test !insupportof(Normal(1.0, 2.0), [2.0])
end

@testset "Moments (Poisson, Bernoulli, For, MvNormal, AffinePushfwd)" begin
    @test mean(Poisson()) == 1.0
    @test var(Poisson()) == 1.0
    @test std(Poisson()) == 1.0
    @test mean(Poisson(3.5)) ≈ 3.5
    @test var(Poisson(3.5)) ≈ 3.5
    @test std(Poisson(3.5)) ≈ sqrt(3.5)
    @test mean(Poisson(logλ = 0.8)) ≈ exp(0.8)
    @test var(Poisson(logλ = 0.8)) ≈ exp(0.8)
    @test std(Poisson(logλ = 0.8)) ≈ exp(0.4)

    @test std(Bernoulli(0.25)) ≈ sqrt(0.25 * 0.75)

    d_for_1d = For(1:4) do j
        Normal(float(j), 2.0 * j)
    end
    @test mean(d_for_1d) ≈ [1.0, 2.0, 3.0, 4.0]
    @test std(d_for_1d) ≈ [2.0, 4.0, 6.0, 8.0]
    @test var(d_for_1d) ≈ [4.0, 16.0, 36.0, 64.0]

    d_for_2d = For(2, 3) do i, j
        Poisson(float(i + j))
    end
    @test size(mean(d_for_2d)) == (2, 3)
    @test mean(d_for_2d) ≈ [2.0 3.0 4.0; 3.0 4.0 5.0]
    @test var(d_for_2d) ≈ [2.0 3.0 4.0; 3.0 4.0 5.0]
    @test std(d_for_2d) ≈ sqrt.([2.0 3.0 4.0; 3.0 4.0 5.0])

    d_for_gen = For((j^2 for j in 1:3)) do s
        Exponential(β = float(s))
    end
    @test mean(d_for_gen) ≈ [1.0, 4.0, 9.0]
    @test std(d_for_gen) ≈ [1.0, 4.0, 9.0]
    @test var(d_for_gen) ≈ [1.0, 16.0, 81.0]

    μv = [1.5, -0.5, 2.0]
    L = LowerTriangular([2.0 0.0 0.0; 0.5 1.5 0.0; -0.3 0.4 1.2])
    Σ = Matrix(L * L')
    λ = inv(Matrix(L))
    C_Σ = cholesky(Symmetric(Σ))
    C_Λ = cholesky(Symmetric(inv(Σ)))

    @test mean(MvNormal(μ = μv)) == μv
    @test cov(MvNormal(μ = μv)) ≈ Matrix(1.0I, 3, 3)
    @test var(MvNormal(μ = μv)) ≈ ones(3)
    @test std(MvNormal(μ = μv)) ≈ ones(3)

    for d_mv in (
        MvNormal(σ = L),
        MvNormal(λ = λ),
        MvNormal(Σ = C_Σ),
        MvNormal(Λ = C_Λ),
        MvNormal(μ = μv, σ = L),
        MvNormal(μ = μv, λ = λ),
        MvNormal(μ = μv, Σ = C_Σ),
        MvNormal(μ = μv, Λ = C_Λ),
    )
        expected_μ = hasproperty(d_mv, :μ) ? μv : zeros(3)
        @test mean(d_mv) ≈ expected_μ
        @test cov(d_mv) ≈ Σ
        @test var(d_mv) ≈ diag(Σ)
        @test std(d_mv) ≈ sqrt.(diag(Σ))
    end

    d_iso = AffinePushfwd((μ = μv, σ = -2.5), Normal()^3)
    @test mean(d_iso) ≈ μv
    @test std(d_iso) ≈ fill(2.5, 3)
    @test var(d_iso) ≈ fill(6.25, 3)
    @test cov(d_iso) ≈ 6.25 * Matrix(1.0I, 3, 3)
end

@testset "pairwise normal-normal" begin
    n0 = Normal(0, 0)
    n1 = Normal(0.0, 1.0)
    n2 = Normal(1.0, 2.0)
    @test MeasureTheory.convolve(n1, n0) == n1
    @test MeasureTheory.convolve(n1, n2) == MeasureTheory.convolve(n2, n1)
    @test convolve(Normal(1.5, 3.0), Normal(-0.5, 4.0)) == Normal(1.0, 5.0)
    @test convolve(Poisson(1.5), Poisson(logλ = 0.0)) == Poisson(2.5)
    @test convolve(Dirac(2.0), Dirac(-0.5)) == Dirac(1.5)
    @test logdensityof(convolve(Dirac(2.0), Exponential(1.0)), 3.5) ≈ logdensityof(Exponential(1.0), 1.5)

    c_gen = convolve(Exponential(2.0), Uniform(1.0, 3.0))
    @test c_gen isa Convolution
    @test c_gen == Convolution(Exponential(2.0), Uniform(1.0, 3.0))
    @test massof(c_gen) == 1.0
    @test testvalue(Float32, c_gen) isa Float32
    @test rand(MeasureBase.GenContext{Float32}(Random.default_rng()), c_gen) isa Float32
    @test mean(c_gen) ≈ mean(Exponential(2.0)) + mean(Uniform(1.0, 3.0))
    @test var(c_gen) ≈ var(Exponential(2.0)) + var(Uniform(1.0, 3.0))
    @test std(c_gen) ≈ hypot(std(Exponential(2.0)), std(Uniform(1.0, 3.0)))

    c_mv = convolve(MvNormal(μ = [1.0, -1.0]), MvNormal(σ = Diagonal([2.0, 3.0])))
    @test mean(c_mv) ≈ [1.0, -1.0]
    @test var(c_mv) ≈ [5.0, 10.0]
    @test std(c_mv) ≈ sqrt.([5.0, 10.0])
    @test cov(c_mv) ≈ Diagonal([5.0, 10.0])
end

@testset "Transport across MeasureTheory distributions (#277)" begin
    univariate_measures = [
        Uniform(),
        Uniform(2.0, 5.0),
        Exponential(),
        Exponential(β = 2.5),
        Exponential(logβ = 0.7),
        Exponential(λ = 1.5),
        Exponential(logλ = -0.4),
        Gumbel(),
        Gumbel(μ = 1.5),
        Gumbel(β = 2.0),
        Gumbel(μ = 1.5, β = 2.0),
        Cauchy(),
        Cauchy(1.0, 2.5),
        Cauchy(μ = -0.5, λ = 1.5),
        HalfCauchy(2.0),
        Laplace(),
        Laplace(1.0, 2.5),
        Laplace(μ = -0.5, λ = 1.5),
        StudentT(3.5),
        StudentT(3.5, 1.0, 2.0),
        StudentT(ν = 4.0, μ = -1.0, λ = 0.8),
        HalfStudentT(3.5, 2.0),
        Normal(),
        Normal(1.0, 2.0),
        Normal(σ² = 4.0),
        Normal(μ = 1.0, τ = 0.25),
        Normal(μ = 1.0, logσ = 0.5),
        HalfNormal(2.0),
        Gamma(),
        Gamma(2.5),
        Gamma(k = 2.5, σ = 1.8),
        Gamma(k = 2.5, λ = 0.7),
        Gamma(μ = 2.0, ϕ = 0.4),
        InverseGamma(2.5),
        InverseGamma(2.5, 1.8),
        ScaledInvChiSq(3.0, 1.5),
        Beta(2.0, 3.5),
        Beta(0.5, 0.7),
        BetaPrime(2.0, 3.5),
        SnedecorF(3.0, 5.0),
    ]

    for d in univariate_measures
        test_transport(d, Normal())
        f_from_norm = transport_to(d, Normal())
        z0 = 0.35
        _, ladj = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_from_norm, z0)
        @test log(abs(ForwardDiff.derivative(f_from_norm, z0))) ≈ ladj atol = 1e-6 rtol = 1e-6
    end

    # Out-of-support NaN checks
    @test isnan(transport_to(Normal(), Uniform(2.0, 5.0))(1.0))
    @test isnan(transport_to(Normal(), Exponential(2.0))(-0.5))
    @test isnan(transport_to(Normal(), Beta(2.0, 3.0))(1.5))
    @test isnan(transport_to(Normal(), Gamma(2.0))(-1.0))
    @test isnan(transport_to(Normal(), InverseGamma(2.0))(-1.0))
    @test isnan(transport_to(Normal(), Cauchy())(Inf))

    # MvNormal transports across all parameterizations (including subspace & unimodular Λ)
    Σ2 = Symmetric([4.0 1.0; 1.0 2.0])
    Λ2 = Symmetric([6.0 2.0; 2.0 1.5])
    for d_mv in [
        MvNormal(μ = [0.5, -1.0]),
        MvNormal(μ = [0.5, -1.0], σ = [2.0 0.0; -0.4 1.5]),
        MvNormal(μ = [0.5, -1.0], λ = [1.5 0.3; 0.0 0.8]),
        MvNormal(Σ = cholesky(Σ2)),
        MvNormal(Λ = cholesky(Λ2)),
    ]
        test_transport(d_mv, Normal()^2)
    end
    f_unimod = transport_to(MvNormal(Λ = cholesky(Symmetric([5.0 2.0; 2.0 1.0]))), Normal()^2)
    X_unimod = rand((Normal()^2)^3)
    _, ladjs_unimod = MeasureBase.transports_with_ladj(f_unimod, X_unimod)
    @test isapprox(ladjs_unimod, zeros(3); atol = 1e-12)
    d_mv_sub = MvNormal(μ = [1.0, 2.0], σ = reshape([1.0, -0.5], 2, 1))
    test_transport(d_mv_sub, Normal()^1)

    # Dirichlet transport + simplex chart Jacobian check
    for d_dir in [Dirichlet([2.0, 3.0, 4.0]), Dirichlet(3, 1.5)]
        test_transport(d_dir, Normal()^2)
        f_dir = transport_to(d_dir, MeasureBase.StdLogistic()^2)
        l0 = [0.3, -0.6]
        _, ladj_dir = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_dir, l0)
        J_dir = ForwardDiff.jacobian(l -> f_dir(l)[1:2], l0)
        @test first(logabsdet(J_dir)) ≈ ladj_dir atol = 1e-6 rtol = 1e-6
        @test all(isnan, transport_to(MeasureBase.StdLogistic()^2, d_dir)([0.5, 0.5, 0.5]))
    end

    # NormalInvChiSq transport + 2D Jacobian check
    d_nic = NormalInvChiSq(1.0, 2.0, 0.5, 4.0)
    test_transport(d_nic, Normal()^2)
    f_nic = transport_to(d_nic, MeasureBase.StdLogistic()^2)
    l_nic = [0.25, -0.4]
    _, ladj_nic = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_nic, l_nic)
    J_nic = ForwardDiff.jacobian(l -> (y = f_nic(l); [y.μ, y.σ]), l_nic)
    @test first(logabsdet(J_nic)) ≈ ladj_nic atol = 1e-6 rtol = 1e-6
    @test all(isnan, transport_to(Normal()^2, d_nic)((μ = 1.0, σ = -1.0)))

    # Sorted order-statistic Rényi transport + Jacobian check
    for d_sort in [
        Sorted(Normal(1.0, 2.0), 3),
        Sorted(Uniform(2.0, 5.0), 4),
        Sorted(Exponential(1.5), 3),
    ]
        k_s = getdof(d_sort)
        test_transport(d_sort, Normal()^k_s)
        f_sort = transport_to(d_sort, MeasureBase.StdExponential()^k_s)
        e0 = fill(0.4, k_s)
        _, ladj_sort = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_sort, e0)
        J_sort = ForwardDiff.jacobian(f_sort, e0)
        @test first(logabsdet(J_sort)) ≈ ladj_sort atol = 1e-6 rtol = 1e-6
    end
    @test all(isnan, transport_to(Normal()^3, Sorted(Normal(), 3))([2.0, 1.0, 3.0]))

    # LKJCholesky canonical-partial-correlation Beta transport + Jacobian check
    for d_lkj in [LKJCholesky(3, 2.0), LKJCholesky(k = 4, logη = 0.5)]
        m_lkj = getdof(d_lkj)
        f_lkj = transport_to(d_lkj, MeasureBase.StdLogistic()^m_lkj)
        z_lkj = collect(range(-0.6, 0.5; length = m_lkj))
        C_lkj = @inferred f_lkj(z_lkj)
        @test C_lkj isa Cholesky
        @test C_lkj.U' * C_lkj.U ≈ Symmetric(C_lkj.U' * C_lkj.U)
        @test diag(C_lkj.U' * C_lkj.U) ≈ ones(d_lkj.k)
        @test @inferred(inverse(f_lkj)(C_lkj)) ≈ z_lkj
        C2_lkj, ladj_fwd = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_lkj, z_lkj)
        z2_lkj, ladj_inv = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(inverse(f_lkj), C_lkj)
        @test C2_lkj.U ≈ C_lkj.U
        @test z2_lkj ≈ z_lkj
        @test ladj_fwd ≈ -ladj_inv
        strict_upper(z) = [f_lkj(z).U[i, j] for j in 2:d_lkj.k for i in 1:(j - 1)]
        J_lkj = ForwardDiff.jacobian(strict_upper, z_lkj)
        @test first(logabsdet(J_lkj)) ≈ ladj_fwd atol = 1e-6 rtol = 1e-6

        Z_batch = rand((MeasureBase.StdLogistic()^m_lkj)^3)
        Cs = MeasureBase.transports(f_lkj, Z_batch)
        @test length(Cs) == 3 && all(c -> c isa Cholesky, Cs)
        @test MeasureBase.transports(inverse(f_lkj), Cs) ≈ Z_batch
    end
    d_lkj1 = LKJCholesky(1, 2.0)
    @test getdof(d_lkj1) == 0
    @test (transport_to(d_lkj1, MeasureBase.StdLogistic()^0)(Float64[])).U ≈ ones(1, 1)
    bad_U = UpperTriangular([1.0 2.0; 0.0 1.0])
    @test all(isnan, transport_to(MeasureBase.StdLogistic()^1, LKJCholesky(2, 1.0))(bad_U))
end

@testset "For batching, type inference, and zero-allocation semantics (#275)" begin
    alloc1(f::F, a) where {F} = (f(a); @allocated f(a))
    alloc2(f::F, a, b) where {F} = (f(a, b); @allocated f(a, b))

    sigmas = [1.0, 2.0, 3.0, 4.0]
    mkfor(s) = For(j -> Normal(0.0, s[j]), eachindex(s))
    d1 = @inferred mkfor(sigmas)
    @test alloc1(mkfor, sigmas) == 0
    @test @inferred(basemeasure(d1)) isa For
    @test @inferred(rootmeasure(d1)) == MeasureBase.LebesgueBase()^4

    x1 = [0.2, -0.5, 1.1, -0.3]
    ℓ1 = @inferred logdensityof(d1, x1)
    @test ℓ1 ≈ sum(j -> logdensityof(Normal(0.0, sigmas[j]), x1[j]), 1:4)
    @test alloc2(logdensityof, d1, x1) == 0

    # Type constructor callable, empty tuple guard, & Generator concrete element inference
    mus = [0.5, -1.5, 2.0]
    sigs = [1.2, 0.8, 2.5]
    d_type = @inferred For(Normal, mus, sigs)
    @test d_type isa For{Normal{(:μ, :σ),Tuple{Float64,Float64}},Type{Normal}}
    @test_throws DimensionMismatch For(Normal, [1.0, 2.0], [1.0, 2.0, 3.0])
    @test_throws ArgumentError For(identity, ())

    fg = @inferred For(i -> Normal(σ = i), (j^2 for j in 1:3))
    @test fg isa For{Normal{(:σ,),Tuple{Int}}}
    xg = [0.1, -0.2, 0.3]
    @test isfinite(logdensity_def(fg, xg))
    @test logdensity_rel(fg, For(i -> Normal(σ = 2 * i), (j^2 for j in 1:3)), xg) ≈
          logdensityof(fg, xg) - logdensityof(For(i -> Normal(σ = 2 * i), (j^2 for j in 1:3)), xg)
    @test_throws ArgumentError logdensityof(fg, [0.1])
    @test_throws ArgumentError logdensity_def(fg, [0.1])
    @test_throws ArgumentError insupportof(fg, [0.1])

    fg_dirac = For(i -> Dirac(0.1 * i), (j for j in 1:2))
    @test insupportof(fg_dirac, rand(MeasureBase.GenContext{Float32}(), fg_dirac))

    fg_comp = @inferred For(xs -> MvNormal(μ = xs), ((first ∘ (v -> ([float(v), 0.0],)))(j) for j in 1:2))
    @test fg_comp isa For{<:MvNormal}

    # O(1) basemeasure collapses preserved
    d_c5 = For(_ -> Cauchy(), 1:5)
    @test MeasureBase.basemeasure_depth(d_c5) === MeasureBase.static(2)
    @test rootmeasure(d_c5) == MeasureBase.LebesgueBase()^5
    d_hn4 = For(j -> HalfNormal(float(j)), 1:4)
    @test rootmeasure(d_hn4) == MeasureBase.LebesgueBase()^4

    # Static fast_dof inference without touching marginals
    @test getdof(d1) == 4 && MeasureBase.fast_dof(d1) == 4
    d_dirac = For(j -> MeasureBase.Dirac(float(j)), 1:5)
    @test getdof(d_dirac) == 0 && MeasureBase.fast_dof(d_dirac) == 0
    d_pois = For(j -> Poisson(float(j)), 1:5)
    @test getdof(d_pois) isa MeasureBase.NoDOF && MeasureBase.fast_dof(d_pois) isa MeasureBase.NoDOF
    d_nic_for = For(j -> NormalInvChiSq(0.0, 1.0, 1.0, float(j + 1)), 1:3)
    @test getdof(d_nic_for) == 6 && MeasureBase.fast_dof(d_nic_for) == 6

    # 1D, 2D, and array-variate For batched densities, sampling, transports, and stream *_with_rest hooks
    d2d = @inferred For((i, j) -> Normal(float(i - j), 0.5 * j), 2, 3)
    test_interface(d1)
    test_interface(d2d)
    test_transport(d1, Normal()^4)
    test_transport(d2d, Normal()^(2, 3))
    @test_throws ArgumentError logdensity_def(d2d, randn(6))

    d_mv_for = For(j -> MvNormal(μ = [float(j), -float(j)]), 1:3)
    d_mv_for2 = For(j -> MvNormal(μ = [0.0, float(j)]), 1:3)
    test_transport(d_mv_for, Normal()^6)
    X_flat_mv = randn(2, 3)
    @test logdensity_def(d_mv_for, X_flat_mv) ≈
          sum(j -> logdensity_def(MvNormal(μ = [float(j), -float(j)]), X_flat_mv[:, j]), 1:3)
    @test logdensity_rel(d_mv_for, d_mv_for2, X_flat_mv) ≈
          logdensityof(d_mv_for, X_flat_mv) - logdensityof(d_mv_for2, X_flat_mv)
    d_empty_mv = For(j -> MvNormal(μ = [float(j), 0.0]), 1:0)
    @test logdensity_def(d_empty_mv, rand(d_empty_mv)) == 0.0

    X_batch = randn(2, 3, 5)
    @test logdensities(d2d, X_batch) ≈ [logdensityof(d2d, X_batch[:, :, k]) for k in 1:5]
    @test MeasureBase.batched_logdensity_def(d2d, X_batch) ≈
          [logdensity_def(d2d, X_batch[:, :, k]) for k in 1:5]

    B32 = MeasureBase.batched_rand_impl(MeasureBase.GenContext{Float32}(), d2d, (4,))
    @test size(B32) == (2, 3, 4) && eltype(B32) === Float32

    Z_std = randn(6, 4)
    Y_from = MeasureBase.batched_transport_from_std(MeasureBase.StdNormal, d2d, Z_std)
    @test size(Y_from) == (2, 3, 4)
    @test MeasureBase.batched_transport_to_std(MeasureBase.StdNormal, d2d, Y_from) ≈ Z_std

    stream_in = vcat(vec(x1), [9.0, 8.0])
    ℓ_s, a_s, rest_s = MeasureBase.logdensityof_with_rest(d1, stream_in)
    @test ℓ_s ≈ ℓ1 && a_s == x1 && rest_s == [9.0, 8.0]
    z_s, a_ts, rest_ts = MeasureBase.transport_to_std_with_rest(MeasureBase.StdNormal, d1, stream_in)
    @test rest_ts == [9.0, 8.0] && a_ts == x1
    y_back, z_rest = MeasureBase.transport_from_std_with_rest(MeasureBase.StdNormal, d1, vcat(z_s, [7.0]))
    @test y_back ≈ x1 && z_rest == [7.0]

    Z_streams = randn(10, 3)
    Y_sr, Z_sr_rest = MeasureBase.batched_transport_from_std_with_rest(MeasureBase.StdNormal, d1, Z_streams, (2,))
    @test size(Y_sr) == (4, 2, 3) && size(Z_sr_rest) == (2, 3)
    Z_back, X_sr_rest = MeasureBase.batched_transport_to_std_with_rest(
        MeasureBase.StdNormal,
        d1,
        vcat(reshape(Y_sr, 8, 3), Z_sr_rest),
        (2,),
    )
    @test Z_back ≈ Z_streams[1:8, :] && X_sr_rest ≈ Z_sr_rest

    # Argument checking & Adapt
    @test_throws ArgumentError MeasureBase.checked_arg(d1, [1.0, 2.0])
    @test_throws ArgumentError insupportof(d1, [1.0, 2.0])

    d_f64_idx = For(x -> Normal(x, 1.0f0), [1.0, 2.0, 3.0])
    d_f32_idx = MeasureBase.Adapt.adapt(Array{Float32}, d_f64_idx)
    @test d_f32_idx isa For{Normal{(:μ, :σ),Tuple{Float32,Float32}}}
    @test eltype(only(d_f32_idx.inds)) === Float32
end

@testset "Multivariate batched evaluation, sampling, and Adapt (#278)" begin
    # 1. MvNormal across all parameterizations + rectangular subspace MvNormal
    μv = [0.5, -1.2, 2.0]
    L = LowerTriangular([1.5 0.0 0.0; -0.4 0.8 0.0; 0.2 0.3 1.1])
    Σ = Matrix(L * L')
    C_Σ = cholesky(Symmetric(Σ))
    C_Λ = cholesky(Symmetric(inv(Σ)))
    U_λ = UpperTriangular(C_Λ.U)

    mvn_list = (
        MvNormal(μ = μv),
        MvNormal(σ = L),
        MvNormal(λ = U_λ),
        MvNormal(μ = μv, σ = L),
        MvNormal(μ = μv, λ = U_λ),
        MvNormal(Σ = C_Σ),
        MvNormal(Λ = C_Λ),
        MvNormal(μ = μv, Σ = C_Σ),
        MvNormal(μ = μv, Λ = C_Λ),
    )

    for d in mvn_list
        xs = rand(d^7)
        @test length(xs) == 7
        @test logdensities(d, xs) ≈ [logdensityof(d, x) for x in xs]

        X3 = randn(3, 4, 2)
        @test logdensities(d, X3) ≈ [logdensityof(d, X3[:, i, j]) for i in 1:4, j in 1:2]
        @test MeasureBase.batched_logdensity_def(d, X3) ≈
              [logdensity_def(d, X3[:, i, j]) for i in 1:4, j in 1:2]

        X_bad = copy(reshape(X3, 3, 8))
        X_bad[1, 2] = Inf
        X_bad[2, 5] = NaN
        ℓ_bad = logdensities(d, X_bad)
        @test ℓ_bad[2] == -Inf && ℓ_bad[5] == -Inf
        @test ℓ_bad[1] ≈ logdensityof(d, X_bad[:, 1])

        B32 = MeasureBase.batched_rand_impl(MeasureBase.GenContext{Float32}(), d, (5,))
        @test size(B32) == (3, 5) && eltype(B32) === Float32
        @test size(testvalue(d^3)) == (3,)
        @test size(logdensities(d, Matrix{Float64}(undef, 3, 0))) == (0,)

        Z_std = MeasureBase.batched_transport_to_std(MeasureBase.StdNormal, d, X3)
        @test size(Z_std) == (3, 4, 2)
        @test MeasureBase.batched_transport_from_std(MeasureBase.StdNormal, d, Z_std) ≈ X3
        Z_log = MeasureBase.batched_transport_to_std(MeasureBase.StdLogistic, d, X3)
        @test MeasureBase.batched_transport_from_std(MeasureBase.StdLogistic, d, Z_log) ≈ X3
    end

    @test eltype(MeasureBase.batched_transport_from_std(MeasureBase.StdNormal, MvNormal(μ = [1, 2]), [0 1; 1 0])) <: AbstractFloat

    # Rectangular low-rank MvNormal on affine subspace
    A_rect = [1.0 0.0; 0.5 1.5; -0.5 0.5]
    d_rect = MvNormal(μ = μv, σ = A_rect)
    xs_rect = rand(d_rect^5)
    @test all(x -> insupportof(d_rect, x), xs_rect)
    @test logdensities(d_rect, xs_rect) ≈ [logdensityof(d_rect, x) for x in xs_rect]
    X_rect_mix = hcat(collect(xs_rect[1]), μv .+ [0.1, 0.2, 0.9])
    ℓ_rect_mix = logdensities(d_rect, X_rect_mix)
    @test ℓ_rect_mix[1] ≈ logdensityof(d_rect, X_rect_mix[:, 1])
    @test ℓ_rect_mix[2] == -Inf

    # ForwardDiff through MvNormal logdensities
    X_mvn_fd = randn(3, 4)
    g_mvn_x = ForwardDiff.gradient(X -> sum(logdensities(MvNormal(μv, L), X)), X_mvn_fd)
    g_mvn_x_ref = ForwardDiff.gradient(
        X -> sum(j -> logdensityof(MvNormal(μv, L), X[:, j]), 1:4),
        X_mvn_fd,
    )
    @test g_mvn_x ≈ g_mvn_x_ref
    g_mvn_μ = ForwardDiff.gradient(m -> sum(logdensities(MvNormal(m, L), X_mvn_fd)), μv)
    g_mvn_μ_ref = ForwardDiff.gradient(
        m -> sum(j -> logdensityof(MvNormal(m, L), X_mvn_fd[:, j]), 1:4),
        μv,
    )
    @test g_mvn_μ ≈ g_mvn_μ_ref

    # 2. Dirichlet (standard, Fill, concentrated, small-α underflow-free, Float32, AD)
    for d_dir in (Dirichlet([1.5, 2.5, 0.8]), Dirichlet(4, 2.0), Dirichlet([50.0, 100.0, 150.0]))
        k = length(d_dir.α)
        xs_dir = rand(d_dir^9)
        @test length(xs_dir) == 9 && all(x -> insupportof(d_dir, x), xs_dir)
        @test logdensities(d_dir, xs_dir) ≈ [logdensityof(d_dir, x) for x in xs_dir]

        X_dir_2d = rand(d_dir^(3, 2))
        @test size(X_dir_2d) == (3, 2)
        @test logdensities(d_dir, X_dir_2d) ≈ [logdensityof(d_dir, X_dir_2d[i, j]) for i in 1:3, j in 1:2]

        B_dir32 = MeasureBase.batched_rand_impl(MeasureBase.GenContext{Float32}(), d_dir, (6,))
        @test size(B_dir32) == (k, 6) && eltype(B_dir32) === Float32
        @test all(j -> insupportof(d_dir, B_dir32[:, j]), 1:6)
        @test size(logdensities(d_dir, Matrix{Float64}(undef, k, 0))) == (0,)
    end

    # Small concentration α << 1 (including sub-Float32 Float64 α under Float32 context): pure-Julia log-space sampler avoids NaN underflow
    d_tiny = Dirichlet([1e-4, 1e-4, 1e-4])
    xs_tiny = rand(d_tiny^20)
    @test all(x -> all(isfinite, x) && insupportof(d_tiny, x), xs_tiny)
    B_subf32 = MeasureBase.batched_rand_impl(MeasureBase.GenContext{Float32}(), Dirichlet([1e-100, 1e-100, 1e-100]), (8,))
    @test eltype(B_subf32) === Float32 && all(j -> all(isfinite, @view(B_subf32[:, j])) && sum(@view(B_subf32[:, j])) ≈ 1.0f0, 1:8)

    # Out-of-simplex & boundary columns
    d_bnd = Dirichlet([0.5, 2.0, 1.0])
    X_bnd = [
        0.2  -0.1  0.3  0.0;
        0.3   0.6  0.3  0.0;
        0.5   0.5  0.5  1.0
    ]
    ℓ_bnd = logdensities(d_bnd, X_bnd)
    @test ℓ_bnd[1] ≈ logdensityof(d_bnd, X_bnd[:, 1])
    @test ℓ_bnd[2] == -Inf && ℓ_bnd[3] == -Inf && ℓ_bnd[4] == -Inf

    α_fd = [1.5, 2.5, 0.8]
    X_dir_fd = hcat([collect(x) for x in rand(Dirichlet(α_fd)^4)]...)
    @test ForwardDiff.gradient(a -> sum(logdensities(Dirichlet(a), X_dir_fd)), α_fd) ≈
          ForwardDiff.gradient(a -> sum(j -> logdensityof(Dirichlet(a), X_dir_fd[:, j]), 1:4), α_fd)

    # 3. Multinomial (including zero-probability category & out-of-support columns)
    for d_mn in (Multinomial(8, [0.2, 0.3, 0.5]), Multinomial(6, [0.0, 0.4, 0.6]))
        xs_mn = rand(d_mn^10)
        @test length(xs_mn) == 10 && all(x -> insupportof(d_mn, x), xs_mn)
        @test logdensities(d_mn, xs_mn) ≈ [logdensityof(d_mn, x) for x in xs_mn]

        X_mn_2d = rand(d_mn^(2, 3))
        @test size(X_mn_2d) == (2, 3)
        @test logdensities(d_mn, X_mn_2d) ≈ [logdensityof(d_mn, X_mn_2d[i, j]) for i in 1:2, j in 1:3]
        @test size(testvalue(d_mn^3)) == (3,)
        @test size(logdensities(d_mn, Matrix{Int}(undef, 3, 0))) == (0,)
    end

    d_mn0 = Multinomial(5, [0.0, 0.4, 0.6])
    X_mn_mix = [
        0.0  1.0  0.0  -1.0  0.0;
        2.0  2.0  2.5   3.0  2.0;
        3.0  2.0  2.5   3.0  4.0
    ]
    ℓ_mn_mix = logdensities(d_mn0, X_mn_mix)
    @test ℓ_mn_mix[1] ≈ logdensityof(d_mn0, [0, 2, 3])
    @test all(j -> ℓ_mn_mix[j] == -Inf, 2:5)

    p_fd = [0.2, 0.3, 0.5]
    X_mn_fd = [2 1 4; 3 5 0; 3 2 4]
    @test ForwardDiff.gradient(p -> sum(logdensities(Multinomial(8, p), X_mn_fd)), p_fd) ≈
          ForwardDiff.gradient(p -> sum(j -> logdensityof(Multinomial(8, p), X_mn_fd[:, j]), 1:3), p_fd)

    # 4. Sorted (continuous, discrete with ties, Dirac, Float32, AD)
    s_norm = Sorted(Normal(1.0, 2.0), 4)
    xs_sn = rand(s_norm^8)
    @test length(xs_sn) == 8 && all(x -> issorted(x) && insupportof(s_norm, x), xs_sn)
    @test logdensities(s_norm, xs_sn) ≈ [logdensityof(s_norm, x) for x in xs_sn]

    B_sn32 = MeasureBase.batched_rand_impl(MeasureBase.GenContext{Float32}(), s_norm, (3, 2))
    @test size(B_sn32) == (4, 3, 2) && eltype(B_sn32) === Float32
    @test all(issorted(@view(B_sn32[:, i, j])) for i in 1:3, j in 1:2)
    @test all(x -> issorted(x) && allunique(x), testvalue(s_norm^3))
    @test size(logdensities(s_norm, Matrix{Float64}(undef, 4, 0))) == (0,)

    # Discrete Sorted with ties + unsorted/out-of-support masking
    s_pois = Sorted(Poisson(1.5), 4)
    xs_sp = rand(s_pois^12)
    @test all(x -> insupportof(s_pois, x), xs_sp)
    @test logdensities(s_pois, xs_sp) ≈ [logdensityof(s_pois, x) for x in xs_sp]

    X_sp_mix = [
        0   1   2  -1;
        1   1   1   0;
        1   1   3   1;
        3   1   4   2
    ]
    ℓ_sp_mix = logdensities(s_pois, X_sp_mix)
    @test ℓ_sp_mix[1] ≈ logdensityof(s_pois, X_sp_mix[:, 1])
    @test ℓ_sp_mix[2] ≈ logdensityof(s_pois, X_sp_mix[:, 2])
    @test ℓ_sp_mix[3] == -Inf && ℓ_sp_mix[4] == -Inf

    s_dirac = Sorted(MeasureBase.Dirac(2.0), 3)
    @test all(==(fill(2.0, 3)), rand(s_dirac^4))

    X_sn_fd = hcat([collect(x) for x in xs_sn]...)
    @test ForwardDiff.gradient(
        θ -> sum(logdensities(Sorted(Normal(θ[1], θ[2]), 4), X_sn_fd)),
        [1.0, 2.0],
    ) ≈ ForwardDiff.gradient(
        θ -> sum(j -> logdensityof(Sorted(Normal(θ[1], θ[2]), 4), X_sn_fd[:, j]), 1:8),
        [1.0, 2.0],
    )

    # 5. Adapt across multivariate measures (including NormalInvChiSq)
    mvn_f32 = MeasureBase.Adapt.adapt(Array{Float32}, MvNormal(μ = μv, Σ = C_Σ))
    @test eltype(mvn_f32.μ) === Float32 && eltype(mvn_f32.Σ) === Float32
    mvn_L32 = MeasureBase.Adapt.adapt(Array{Float32}, MvNormal(μ = μv, σ = L))
    @test mvn_L32.σ isa LowerTriangular{Float32}
    dir_f32 = MeasureBase.Adapt.adapt(Array{Float32}, Dirichlet([1.0, 2.0, 3.0]))
    @test eltype(dir_f32.α) === Float32
    mn_f32 = MeasureBase.Adapt.adapt(Array{Float32}, Multinomial(5, [0.2, 0.3, 0.5]))
    @test mn_f32.n === 5 && eltype(mn_f32.p) === Float32
    lkj_adapt = MeasureBase.Adapt.adapt(Array{Float32}, LKJCholesky(3, 2.0))
    @test lkj_adapt == LKJCholesky(3, 2.0)
    nic_adapt = MeasureBase.Adapt.adapt(Array{Float32}, NormalInvChiSq(1.0, 2.0, 0.5, 4.0))
    @test nic_adapt == NormalInvChiSq(1.0, 2.0, 0.5, 4.0)
    s_f32 = MeasureBase.Adapt.adapt(Array{Float32}, Sorted(Dirichlet([1.0, 2.0]), 2))
    @test eltype(s_f32.μ.α) === Float32 && s_f32.n == 2
end

function _alloc3_for(f::F, a, b, c) where {F}
    return @allocated f(a, b, c)
end

@testset "TransformVariables.as bridges, Dual For logdensity, normalize_and_mass, and convolutions" begin
    # 1. TransformVariables.as bridges
    nt_prod = productmeasure((
        a = Normal(1.0, 2.0),
        b = Exponential(1.5),
        c = Beta(2.0, 3.0),
    ))
    t_nt = as(nt_prod)
    @test TV.dimension(t_nt) == 3
    v_nt, lj_nt = TV.transform_and_logjac(t_nt, [0.2, -0.4, 0.7])
    @test v_nt isa NamedTuple{(:a, :b, :c)}
    @test insupportof(nt_prod, v_nt)
    @test TV.inverse(t_nt, v_nt) ≈ [0.2, -0.4, 0.7]
    @test isfinite(lj_nt)

    nested_nt_prod = productmeasure((
        α = Normal(),
        sub = productmeasure((σ = Exponential(), p = Uniform(2.0, 5.0))),
    ))
    t_nested = as(nested_nt_prod)
    @test TV.dimension(t_nested) == 3
    v_nested = TV.transform(t_nested, [0.1, 0.3, -0.5])
    @test insupportof(nested_nt_prod, v_nested)
    @test TV.inverse(t_nested, v_nested) ≈ [0.1, 0.3, -0.5]

    wrapped_norm = MeasureBase.asmeasure(Dists.Normal(0.0, 1.0))
    @test wrapped_norm isa MeasureBase.AsMeasure
    @test as(wrapped_norm) === TV.asℝ
    t_wp = as(wrapped_norm^4)
    @test TV.dimension(t_wp) == 4
    @test TV.transform(t_wp, [1.0, 2.0, 3.0, 4.0]) == [1.0, 2.0, 3.0, 4.0]

    # TruncatedMeasure, NormalizedMeasure{<:TruncatedMeasure}, and interval RestrictedMeasure
    iv_op = MeasureBase.IntervalSets.:(..)
    tr_norm = truncate(Normal(), iv_op(-1.0, 2.0))
    norm_tr_norm = LinearAlgebra.normalize(tr_norm)
    for m_tr in (tr_norm, norm_tr_norm, restrict(in(iv_op(-1.0, 2.0)), Normal()))
        t_tr = as(m_tr)
        @test TV.dimension(t_tr) == 1
        for z in (-10.0, 0.0, 10.0)
            y = TV.transform(t_tr, z)
            @test -1.0 < y < 2.0
            @test insupportof(m_tr, y)
            @test TV.inverse(t_tr, y) ≈ z
        end
    end

    @test as(truncate(Normal(), iv_op(0.0, Inf))) === TV.asℝ₊
    @test as(truncate(Normal(), iv_op(0.0, 1.0))) === TV.as𝕀
    @test as(truncate(Normal(), iv_op(-Inf, Inf))) === TV.asℝ
    t_upper = as(truncate(Normal(), iv_op(-Inf, 3.0)))
    @test TV.transform(t_upper, 5.0) < 3.0

    # Parent-support intersection (e.g. Exponential on (0, ∞) truncated by [-2, 5] -> (0, 5))
    tr_exp = truncate(Exponential(), iv_op(-2.0, 5.0))
    t_exp = as(tr_exp)
    for z in (-15.0, 0.0, 15.0)
        y = TV.transform(t_exp, z)
        @test 0.0 < y < 5.0
        @test insupportof(tr_exp, y)
    end
    tr_beta = restrict(in(MeasureBase.IntervalSets.OpenInterval(0.2, 2.0)), Beta(2.0, 3.0))
    t_beta = as(tr_beta)
    for z in (-10.0, 0.0, 10.0)
        y = TV.transform(t_beta, z)
        @test 0.2 < y < 1.0
        @test insupportof(tr_beta, y)
    end
    @test_throws ArgumentError as(restrict(in(iv_op(-3.0, -1.0)), Exponential()))

    # 2. Zero-allocation For scalar logdensity under Float64 and ForwardDiff.Dual
    xs_for = collect(range(-1.0, 1.0; length = 16))
    ys_for = collect(range(-0.5, 1.2; length = 16))
    f_for_vec(θ, x, y) = logdensityof(For(xi -> Normal(θ[1] + θ[2] * xi, θ[3]), x), y)
    f_for_rng(θ, x, y) = logdensityof(For(i -> Normal(θ[1] + θ[2] * x[i], θ[3]), 1:16), y)
    f_for_2a(θ, x, y) = logdensityof(For((a, b) -> Normal(θ[1] * a + θ[2] * b, θ[3]), x, x), y)
    f_for_def(θ, x, y) = logdensity_def(For(xi -> Normal(θ[1] + θ[2] * xi, θ[3]), x), y)

    θ_f64 = (0.4, 1.3, 0.8)
    θ_dual = (
        ForwardDiff.Dual(0.4, 1.0, 0.0, 0.0),
        ForwardDiff.Dual(1.3, 0.0, 1.0, 0.0),
        ForwardDiff.Dual(0.8, 0.0, 0.0, 1.0),
    )
    ys_dual = [ForwardDiff.Dual(yi, 1.0) for yi in ys_for]

    for fn in (f_for_vec, f_for_rng, f_for_2a, f_for_def)
        _alloc3_for(fn, θ_f64, xs_for, ys_for)
        _alloc3_for(fn, θ_dual, xs_for, ys_for)
        _alloc3_for(fn, θ_f64, xs_for, ys_dual)
        @test _alloc3_for(fn, θ_f64, xs_for, ys_for) == 0
        @test _alloc3_for(fn, θ_dual, xs_for, ys_for) == 0
        @test _alloc3_for(fn, θ_f64, xs_for, ys_dual) == 0
    end

    @test ForwardDiff.gradient(
        v -> logdensityof(For(xi -> Normal(v[1] + v[2] * xi, v[3]), xs_for), ys_for),
        [0.4, 1.3, 0.8],
    ) ≈ ForwardDiff.gradient(
        v -> sum(i -> logdensityof(Normal(v[1] + v[2] * xs_for[i], v[3]), ys_for[i]), 1:16),
        [0.4, 1.3, 0.8],
    )

    # Non-1-based range, 2D CartesianIndices For, and empty Dual For
    d_shifted = For(i -> Normal(float(i), 1.0), 2:5)
    @test logdensityof(d_shifted, [2.0, 3.0, 4.0, 5.0]) ≈ 4 * logdensityof(Normal(), 0.0)
    @test_throws ArgumentError logdensityof(d_shifted, [2.0, 3.0])

    d_cart2d = For(2, 3) do i, j
        Normal(θ_dual[1] * i + θ_dual[2] * j, 1.0)
    end
    Y_2d = ones(2, 3)
    @test ForwardDiff.value(logdensityof(d_cart2d, Y_2d)) ≈
          sum(logdensityof(Normal(0.4 * i + 1.3 * j, 1.0), 1.0) for i in 1:2, j in 1:3)

    d_empty_dual = For(i -> Normal(θ_dual[1], 1.0), 1:0)
    val_empty_dual = logdensityof(d_empty_dual, Float64[])
    @test val_empty_dual isa ForwardDiff.Dual
    @test iszero(ForwardDiff.value(val_empty_dual))

    # 3. normalize_and_mass
    wm = weightedmeasure(-1.25, Beta(2.0, 5.0))
    nm_p, nm_m = normalize_and_mass(wm)
    @test nm_p == Beta(2.0, 5.0)
    @test nm_m ≈ exp(-1.25)

    tr_p, tr_m = normalize_and_mass(tr_norm)
    @test massof(tr_p) == 1
    @test tr_m ≈ smf(Normal(), -1.0, 2.0)

    sup_m = weightedmeasure(log(0.3), Normal(-1.0, 1.0)) + weightedmeasure(log(1.2), Normal(2.0, 1.0))
    sup_p, sup_tot = normalize_and_mass(sup_m)
    @test massof(sup_p) == 1
    @test sup_tot ≈ 1.5

    u_p, u_m = normalize_and_mass(Normal(1.0, 2.0))
    @test u_p == Normal(1.0, 2.0) && u_m == 1

    # 4. Closed-form convolutions (Gamma/Exponential, Binomial/Bernoulli, NegativeBinomial, MvNormal)
    @test convolve(Gamma(), Gamma()) == Gamma(k = 2)
    @test convolve(Exponential(), Exponential()) == Gamma(k = 2)
    @test convolve(Gamma(2), Gamma(3)) == Gamma(k = 5)
    @test convolve(Gamma(2, 1.5), Gamma(3, 1.5)) == Gamma(k = 5, σ = 1.5)
    @test convolve(Gamma(k = 2, λ = 4.0), Gamma(k = 3, λ = 4.0)) == Gamma(k = 5, λ = 4.0)
    @test convolve(Exponential(λ = 4.0), Gamma(k = 3, λ = 4.0)) == Gamma(k = 4, λ = 4.0)
    @test convolve(Exponential(β = 1.5), Gamma(3, 1.5)) == Gamma(k = 4, σ = 1.5)
    g_mis = convolve(Gamma(2, 1.5), Gamma(3, 2.5))
    @test g_mis isa Convolution
    @test mean(g_mis) ≈ 2 * 1.5 + 3 * 2.5

    @test convolve(Bernoulli(0.3), Bernoulli(0.3)) == Binomial(2, 0.3)
    @test convolve(Binomial(4, 0.3), Bernoulli(0.3)) == Binomial(5, 0.3)
    @test convolve(Bernoulli(0.3), Binomial(4, 0.3)) == Binomial(5, 0.3)
    @test convolve(Binomial(4, 0.3), Binomial(6, 0.3)) == Binomial(10, 0.3)
    @test convolve(Binomial(n = 4, logitp = -0.6), Bernoulli(logitp = -0.6)) ==
          Binomial(n = 5, logitp = -0.6)
    @test convolve(Binomial(n = 4, probitp = 0.25), Binomial(n = 3, probitp = 0.25)) ==
          Binomial(n = 7, probitp = 0.25)
    b_mis = convolve(Binomial(4, 0.2), Binomial(5, 0.7))
    @test b_mis isa Convolution && mean(b_mis) ≈ 4 * 0.2 + 5 * 0.7 && var(b_mis) ≈ 4 * 0.2 * 0.8 + 5 * 0.7 * 0.3
    for d_mom in (
        Binomial(),
        Binomial(8, 0.3),
        Binomial(n = 8, logitp = -0.5),
        Binomial(n = 8, probitp = 0.2),
        NegativeBinomial(r = 3.0, p = 0.4),
        NegativeBinomial(r = 3.0, logitp = -0.3),
        NegativeBinomial(r = 3.0, λ = 5.0),
        NegativeBinomial(r = 3.0, logλ = log(5.0)),
        Beta(2.5, 4.0),
        BetaBinomial(10, 2.5, 4.0),
    )
        @test mean(d_mom) ≈ mean(distproxy(d_mom))
        @test var(d_mom) ≈ var(distproxy(d_mom))
        @test std(d_mom) ≈ std(distproxy(d_mom))
    end

    nb1 = NegativeBinomial(r = 2.0, p = 0.35)
    nb2 = NegativeBinomial(r = 3.0, p = 0.35)
    nb_c = convolve(nb1, nb2)
    @test nb_c == NegativeBinomial(r = 5.0, p = 0.35)
    # Discrete PMF convolution check at k = 4
    pmf_sum = sum(exp(logdensityof(nb1, j) + logdensityof(nb2, 4 - j)) for j in 0:4)
    @test exp(logdensityof(nb_c, 4)) ≈ pmf_sum
    @test convolve(NegativeBinomial(r = 2.0, logitp = -0.4), NegativeBinomial(r = 3.0, logitp = -0.4)) ==
          NegativeBinomial(r = 5.0, logitp = -0.4)
    @test convolve(NegativeBinomial(r = 2.0, λ = 4.0), NegativeBinomial(r = 3.0, λ = 6.0)) ==
          NegativeBinomial(r = 5.0, λ = 10.0)
    nb_ll = convolve(
        NegativeBinomial(r = 2.0, logλ = log(4.0)),
        NegativeBinomial(r = 3.0, logλ = log(6.0)),
    )
    @test nb_ll isa NegativeBinomial{(:r, :logλ)} && nb_ll.r == 5.0 && exp(nb_ll.logλ) ≈ 10.0
    @test convolve(NegativeBinomial(r = 2.0, p = 0.2), NegativeBinomial(r = 3.0, p = 0.6)) isa Convolution

    mv1 = MvNormal(μ = [1.0, -2.0], σ = LowerTriangular([1.5 0.0; 0.4 0.8]))
    mv2 = MvNormal(μ = [-0.5, 3.0], Λ = cholesky(Symmetric([4.0 1.0; 1.0 2.0])))
    mv_c = convolve(mv1, mv2)
    @test mv_c isa MvNormal
    @test mean(mv_c) ≈ mean(mv1) + mean(mv2)
    @test Matrix(cov(mv_c)) ≈ Matrix(cov(mv1)) + Matrix(cov(mv2))
    @test_throws DimensionMismatch convolve(mv1, MvNormal(μ = [1.0, 2.0, 3.0]))
    mv_sing1 = MvNormal(σ = reshape([1.0, 2.0], 2, 1))
    mv_sing2 = MvNormal(σ = reshape([2.0, 4.0], 2, 1))
    mv_sc = convolve(mv_sing1, mv_sing2)
    @test mv_sc isa Convolution
    @test Matrix(cov(mv_sc)) ≈ Matrix(cov(mv_sing1)) + Matrix(cov(mv_sing2))
    @test_throws ArgumentError as(restrict(in(MeasureBase.IntervalSets.:(..)(Inf, Inf)), Normal()))
    @test_throws ArgumentError as(restrict(in(MeasureBase.IntervalSets.:(..)(-Inf, -Inf)), Normal()))

    # IndexCartesian For with distinct axes across index arrays
    d_cart_offset = For((a, b) -> Normal(a + b[1] + 10.0 * b[2], 1.0), ones(2, 3), CartesianIndices((2:3, 4:6)))
    Y_co = zeros(2, 3)
    @test logdensityof(d_cart_offset, Y_co) ≈
          sum(logdensityof(Normal(1.0 + (i + 1) + 10.0 * (j + 3), 1.0), 0.0) for i in 1:2, j in 1:3)

    # Dual-partial preservation in convolve when distinct parameters have equal primal values
    @test ForwardDiff.gradient(θ -> mean(convolve(Gamma(2.0, θ[1]), Gamma(3.0, θ[2]))), [1.5, 1.5]) ≈
          [2.0, 3.0]
    @test ForwardDiff.derivative(σ -> mean(convolve(Gamma(2.0, σ), Gamma(3.0, σ))), 1.5) ≈ 5.0
    @test ForwardDiff.gradient(θ -> mean(convolve(Binomial(4, θ[1]), Binomial(6, θ[2]))), [0.3, 0.3]) ≈
          [4.0, 6.0]
    @test ForwardDiff.gradient(
        θ -> mean(convolve(NegativeBinomial(r = 2.0, p = θ[1]), NegativeBinomial(r = 3.0, p = θ[2]))),
        [0.4, 0.4],
    ) ≈ [2.0 / (1 - 0.4)^2, 3.0 / (1 - 0.4)^2]

    # Underflow / overflow / link saturation safety in convolve
    @test convolve(Exponential(logλ = 1000.0), Exponential(logλ = 900.0)) isa Convolution
    @test convolve(Exponential(logβ = 1000.0), Exponential(logβ = 900.0)) isa Convolution
    @test convolve(Binomial(n = 4, logitp = 40.0), Binomial(n = 3, probitp = 9.0)) isa Convolution
    @test convolve(Binomial(n = 4, logitp = 40.0), Bernoulli(1.0)) isa Convolution

    # Collinear non-dyadic singular MvNormals must NOT spuriously pass Cholesky
    mv_nd1 = MvNormal(σ = reshape([0.1, 0.3], 2, 1))
    mv_nd2 = MvNormal(σ = reshape(2.5 .* [0.1, 0.3], 2, 1))
    @test convolve(mv_nd1, mv_nd2) isa Convolution
    mv_3d1 = MvNormal(σ = reshape([0.1, 0.3, 0.7], 3, 1))
    mv_3d2 = MvNormal(σ = reshape([0.4, -0.2, 0.5], 3, 1))
    @test convolve(mv_3d1, mv_3d2) isa Convolution
end

@testset "Categorical and CompoundNormal distributions" begin
    # 1. Categorical: (p,), (logp,), uniform Categorical(k), ForwardDiff.Dual, smf/invsmf, asparams (no as)
    probs = [0.15, 0.55, 0.30]
    d_cat = Categorical(probs)
    d_cat_lp = Categorical(logp = log.(probs) .+ 2.5) # unnormalized logits!
    d_cat_u = Categorical(4)

    @test d_cat == Categorical(p = probs)
    @test massof(d_cat) == 1
    @test basemeasure(d_cat) == MeasureBase.CountingBase()
    @test testvalue(d_cat) == 2
    @test testvalue(d_cat_lp) == 2
    @test all(k -> logdensityof(d_cat_u, k) ≈ -log(4.0), 1:4)

    for k in 1:3
        @test insupportof(d_cat, k)
        @test insupportof(d_cat, float(k))
        @test logdensityof(d_cat, k) ≈ log(probs[k])
        @test logdensityof(d_cat_lp, k) ≈ log(probs[k])
        @test logdensityof(d_cat, k) ≈ Dists.logpdf(distproxy(d_cat), k)
    end
    for bad in (0, 4, -2, 1.5, NaN, Inf, -Inf, true, false, nothing, "a")
        @test !insupportof(d_cat, bad)
        if bad isa Real
            @test logdensityof(d_cat, bad) == -Inf
            @test logdensityof(d_cat_lp, bad) == -Inf
        end
    end

    # Zero-probability categories never sampled, logdensity == -Inf
    d_cat_z = Categorical([0.0, 0.4, 0.6, 0.0])
    @test testvalue(d_cat_z) == 3
    @test logdensityof(d_cat_z, 1) == -Inf
    @test logdensityof(d_cat_z, 2) ≈ log(0.4)
    @test logdensityof(d_cat_z, 4) == -Inf
    draws_z = rand(d_cat_z^200)
    @test issubset(Set(draws_z), Set((2, 3)))
    @test logdensities(d_cat, [1, 2, 3, 0, 5]) ≈ [log(0.15), log(0.55), log(0.30), -Inf, -Inf]

    # smf & invsmf (2-arg and 3-arg)
    @test isnan(smf(d_cat, NaN))
    @test smf(d_cat, 0.9) == 0.0
    @test smf(d_cat, 1) ≈ 0.15
    @test smf(d_cat, 2.4) ≈ 0.70
    @test smf(d_cat, 3) == 1.0
    @test invsmf(d_cat, 0.0) == 1
    @test invsmf(d_cat, 0.10) == 1
    @test invsmf(d_cat, 0.20) == 2
    @test invsmf(d_cat, 0.70) == 2
    @test invsmf(d_cat, 0.71) == 3
    @test invsmf(d_cat, 1.0) == 3
    @test invsmf(d_cat_z, 0.1) == 2
    @test invsmf(d_cat_z, 1e-16) == 2
    @test invsmf(d_cat_z, 0.0) == 2
    @test invsmf(d_cat_z, 1.0) == 3
    @test invsmf(d_cat, 1.0, 0.55) == 2
    d_cat_tiny = Categorical([0.0, 1e-16, 1.0 - 1e-16])
    @test invsmf(d_cat_tiny, 3, smf(d_cat_tiny, 3, 2)) == 2
    d_cat_tail = Categorical(logp = [0.0, 0.0, -50.0])
    @test smf(d_cat_tail, 2, 3) > 0.0
    @test_throws ArgumentError Categorical(true)
    @test logdensityof(Categorical(logp = [Inf, 0.0]), 1) == -Inf
    d_cat_neginf = Categorical(logp = [-Inf, -0.5, -0.2, -Inf])
    @test testvalue(d_cat_neginf) == 3
    @test logdensityof(d_cat_neginf, 1) == -Inf && logdensityof(d_cat_neginf, 4) == -Inf
    @test issubset(Set(rand(d_cat_neginf^50)), Set((2, 3)))

    # asparams uses TV.UnitSimplex for :p and Array for :logp; as(::Categorical) is intentionally NOT defined!
    tp_cat = asparams(d_cat)
    @test TV.dimension(tp_cat) == 2
    p_tr = TV.transform(tp_cat, [0.3, -0.4]).p
    @test sum(p_tr) ≈ 1.0 && all(>(0), p_tr)
    tp_cat_lp = asparams(d_cat_lp)
    @test TV.dimension(tp_cat_lp) == 3
    @test_throws MethodError as(d_cat)

    # ForwardDiff.Dual probabilities & logits (auto-normalized without Float64 cast or tight sum-to-1 rejection!)
    g_cat_p = ForwardDiff.gradient(p -> logdensityof(Categorical(p), 2), probs)
    @test g_cat_p ≈ [0.0, inv(probs[2]), 0.0] .- inv(sum(probs))
    logits0 = [-0.5, 1.1, 0.2]
    g_cat_lp = ForwardDiff.gradient(l -> logdensityof(Categorical(logp = l), 2), logits0)
    w_soft = exp.(logits0) ./ sum(exp.(logits0))
    @test g_cat_lp ≈ [0.0, 1.0, 0.0] .- w_soft

    cat_f32 = MeasureBase.Adapt.adapt(Array{Float32}, d_cat)
    @test eltype(cat_f32.p) === Float32

    # 2. CompoundNormal: O(n) Sherman-Morrison-Woodbury logdensity, batches, transport_to, moments, AD, large τ/σ stability
    cn = CompoundNormal(1.2, 0.6, 0.9, 4)
    cn0 = CompoundNormal(τ = 0.6, σ = 0.9, n = 4)
    Σ_cn = 0.9^2 .* Matrix{Float64}(I, 4, 4) .+ 0.6^2 .* ones(4, 4)
    mvn_ref = MvNormal(μ = fill(1.2, 4), Σ = cholesky(Symmetric(Σ_cn)))
    mvn0_ref = MvNormal(μ = zeros(4), Σ = cholesky(Symmetric(Σ_cn)))

    yg = [1.0, 1.5, 0.8, 1.3]
    @test logdensityof(cn, yg) ≈ logdensityof(mvn_ref, yg)
    @test logdensityof(cn0, yg) ≈ logdensityof(mvn0_ref, yg)
    @test logdensity_rel(cn, Normal()^4, yg) ≈ logdensity_rel(mvn_ref, Normal()^4, yg)
    @test collect(mean(cn)) ≈ mean(mvn_ref)
    @test collect(var(cn)) ≈ var(mvn_ref)
    @test collect(std(cn)) ≈ std(mvn_ref)
    @test cov(cn) ≈ Matrix(cov(mvn_ref))
    @test getdof(cn) == 4 && MeasureBase.fast_dof(cn) == 4
    @test TV.dimension(as(cn)) == 4
    @test TV.dimension(asparams(cn, (n = 4,))) == 3

    # Batched evaluation, sampling, and transport
    test_transport(cn, Normal()^4)
    test_transport(cn0, Normal()^4)

    Y_cn_batch = randn(4, 7)
    @test logdensities(cn, Y_cn_batch) ≈ [logdensityof(cn, Y_cn_batch[:, j]) for j in 1:7]
    Y_cn_3d = randn(4, 2, 3)
    @test logdensities(cn, Y_cn_3d) ≈ [logdensityof(cn, Y_cn_3d[:, i, j]) for i in 1:2, j in 1:3]
    @test size(logdensities(cn, Matrix{Float64}(undef, 4, 0))) == (0,)

    B_cn32 = MeasureBase.batched_rand_impl(MeasureBase.GenContext{Float32}(), cn, (3, 2))
    @test size(B_cn32) == (4, 3, 2) && eltype(B_cn32) === Float32
    @test eltype(testvalue(Float32, cn)) === Float32
    cn_f32_0 = CompoundNormal(τ = 0.6f0, σ = 0.9f0, n = 3)
    @test eltype(mean(cn_f32_0)) === Float32 && typeof(logdensityof(cn_f32_0, zeros(Float32, 3))) === Float32

    # n == 1 equivalence with Normal(μ, hypot(τ, σ)) + out-of-support / extreme-scale safety
    cn1 = CompoundNormal(1.2, 0.6, 0.9, 1)
    test_transport(cn1, Normal()^1)
    @test logdensityof(cn1, [1.7]) ≈ logdensityof(Normal(1.2, hypot(0.6, 0.9)), 1.7)
    for bad_cn in (
        CompoundNormal(0.0, 0.5, -1.0, 3),
        CompoundNormal(0.0, -0.5, 1.0, 3),
        CompoundNormal(0.0, 0.5, 0.0, 1),
        CompoundNormal(NaN, 0.5, 1.0, 3),
        CompoundNormal(0.0, 0.5, 1.0, -1),
    )
        y_probe = fill(0.2, MeasureTheory._cn_safe_n(bad_cn))
        @test !insupportof(bad_cn, y_probe)
        @test logdensityof(bad_cn, y_probe) == -Inf
        @test_throws DomainError rand(bad_cn)
        if bad_cn.n == 3
            @test all(isnan, MeasureBase.transport_from_std(MeasureBase.StdNormal, bad_cn, [0.1, 0.2, 0.3]))
        end
    end
    cn_tiny_σ = CompoundNormal(0.0, 1.0, 1e-200, 3)
    @test isfinite(logdensityof(cn_tiny_σ, [1.0, 1.0, 1.0]))
    @test logdensityof(cn_tiny_σ, [1.0, 2.0, 1.0]) == -Inf

    # n == 0 degenerate edge case
    cn_empty = CompoundNormal(1.2, 0.6, 0.9, 0)
    @test logdensityof(cn_empty, Float64[]) == 0.0
    @test rand(cn_empty) == Float64[]

    # Extreme τ ≫ σ (1e5 vs 1e-3): orthogonal sum-of-squares avoids catastrophic cancellation
    cn_stiff = CompoundNormal(0.0, 1.0e5, 1.0e-3, 3)
    y_stiff = [1.0e5 + 1.0e-3, 1.0e5 - 2.0e-3, 1.0e5 + 1.0e-3]
    bf_τ, bf_σ = BigFloat(1.0e5), BigFloat(1.0e-3)
    bf_y = BigFloat.(y_stiff)
    bf_Σ = bf_σ^2 .* Matrix{BigFloat}(I, 3, 3) .+ bf_τ^2 .* ones(BigFloat, 3, 3)
    bf_ld = Float64(-BigFloat(0.5) * (3 * log(2 * BigFloat(π)) + log(det(bf_Σ)) + dot(bf_y, bf_Σ \ bf_y)))
    @test isapprox(logdensityof(cn_stiff, y_stiff), bf_ld; rtol = 1e-13)

    # ForwardDiff w.r.t. (μ, τ, σ) and y, plus closed-form convolution
    @test ForwardDiff.gradient(
        θ -> logdensityof(CompoundNormal(θ[1], θ[2], θ[3], 4), yg),
        [1.2, 0.6, 0.9],
    ) ≈ ForwardDiff.gradient(
        θ -> logdensityof(
            MvNormal(
                μ = fill(θ[1], 4),
                Σ = cholesky(Symmetric(θ[3]^2 .* Matrix{eltype(θ)}(I, 4, 4) .+ θ[2]^2 .* ones(eltype(θ), 4, 4))),
            ),
            yg,
        ),
        [1.2, 0.6, 0.9],
    )
    @test ForwardDiff.gradient(y -> logdensityof(cn, y), yg) ≈
          ForwardDiff.gradient(y -> logdensityof(mvn_ref, y), yg)

    cn_b = CompoundNormal(-0.4, 0.8, 1.2, 4)
    cn_conv = convolve(cn, cn_b)
    @test cn_conv isa CompoundNormal
    @test collect(mean(cn_conv)) ≈ collect(mean(cn)) + collect(mean(cn_b))
    @test cov(cn_conv) ≈ cov(cn) + cov(cn_b)
end

struct UntypedMeasure <: AbstractMeasure
    parent::Any
end
MeasureBase.basemeasure(u::UntypedMeasure) = basemeasure(u.parent)
MeasureBase.logdensity_def(u::UntypedMeasure, x) = MeasureBase.logdensity_def(u.parent, x)
MeasureBase.insupportof(u::UntypedMeasure, x) = MeasureBase.insupportof(u.parent, x)
MeasureBase.mspace_flatsize(::Type{UntypedMeasure}) = ()
MeasureBase.logsmf(u::UntypedMeasure, x) = MeasureBase.logsmf(u.parent, x)
MeasureBase.logcsmf(u::UntypedMeasure, x) = MeasureBase.logcsmf(u.parent, x)

@testset "Censored densities: values, derivatives in the bounds, and allocations" begin
    parents = (Normal(0.3, 1.2), Exponential(0.8), Poisson(2.5), Laplace(0.0, 1.0), Uniform(0.0, 2.0), zero_inflate(Normal(0.3, 1.2), 0.2))
    for μ in parents, (lo, hi) in ((-1.0, 1.0), (0.0, 3.0), (-Inf, 1.0), (0.0, Inf))
        c = censor(μ, lo, hi)
        xs = [-Inf, -3.0, -1.0, 0.0, 0.3, 1.0, 2.0, 3.0, 7.0, Inf, NaN]
        # The definition: a superposition of two atoms and the interior
        s = MeasureTheory._censor_superposition(c)
        @test all(x -> isapprox(logdensityof(c, x), logdensityof(s, x); atol = 1e-12), xs)
        ys = [0.3, clamp(0.0, lo, hi), 1.0]
        @test logdensityof(c^3, ys) ≈ sum(y -> logdensityof(c, y), ys)
        # Attaching a derivative to a bound or to the point doesn't change the value
        for x in (-1.0, 0.0, 1.0, 3.0), sign in (1.0, -1.0)
            want = logdensityof(c, x)
            isfinite(lo) && @test ForwardDiff.value(logdensityof(censor(μ, ForwardDiff.Dual(lo, sign), hi), x)) == want
            isfinite(hi) && @test ForwardDiff.value(logdensityof(censor(μ, lo, ForwardDiff.Dual(hi, sign)), x)) == want
        end
    end

    # The type of the density doesn't depend on which part holds the point
    @test all(x -> logdensityof(censor(Normal(0.3, 1.2), 0, 1.0), x) isa Float64, Float32[-1, 0, 0.5, 1, 2])
    nested = censor(censor(Normal(0.3, 1.2), -2.0, 2.0), -1.0, 1.0)
    for x in (-1.0, 0.3, 1.0), sign in (1.0, -1.0)
        ℓ = logdensityof(nested, ForwardDiff.Dual(x, sign))
        @test ℓ isa ForwardDiff.Dual && ForwardDiff.value(ℓ) == logdensityof(nested, x)
    end

    # Also if the type of the parent's density can't be inferred
    for x in (-1.0, 0.0, 0.5), sign in (1.0, -1.0)
        want = logdensityof(censor(Normal(0.3, 1.2), x, 3.0), x)
        c = censor(UntypedMeasure(Normal(0.3, 1.2)), ForwardDiff.Dual(x, sign), 3.0)
        @test Base.promote_op(logdensityof, typeof(c), Float64) === Any
        @test ForwardDiff.value(logdensityof(c, x)) == want
        @test ForwardDiff.value(logdensityof(c^2, [x, x])) == 2want
    end

    # At a bound, the density is a tail mass, whose derivative follows from the parent's density
    μ = Normal(0.3, 1.2)
    hazard(lo) = exp(logdensityof(μ, lo) - MeasureBase.logsmf(μ, lo))
    @test ForwardDiff.derivative(lo -> logdensityof(censor(μ, lo, 1.7), 0.4), 0.4) ≈ hazard(0.4)
    @test ForwardDiff.derivative(hi -> logdensityof(censor(μ, 0.1, hi), 1.3), 1.3) ≈
          -exp(logdensityof(μ, 1.3) - MeasureBase.logcsmf(μ, 1.3))
    @test ForwardDiff.derivative(lo -> logdensityof(censor(μ, lo, 1.7)^2, [0.4, 1.0]), 0.4) ≈ hazard(0.4)

    # Julia 1.10 doesn't inline `logdensityof` here and boxes its arguments, so call the method itself
    ld_mean(m) = MeasureBase.logdensityof_impl(censor(Normal(m, 1.2), 0.1, 1.5), 0.4)
    slope(m) = ForwardDiff.derivative(ld_mean, m)
    allocs(f::F, m) where {F} = (f(m); @allocated f(m))
    @test allocs(slope, 0.3) == 0
end

@testset "Markov chain and Categorical densities match their definitions" begin
    step(x) = Normal(0.9x, 1.0)
    xs = [0.2, 0.5, -0.1, 1.3]
    @test logdensityof(markov_chain(Normal(), step, 4), xs) ==
          foldl(+, (logdensityof(step(xs[t-1]), xs[t]) for t in 2:4); init = logdensityof(Normal(), xs[1]))
    # Steps after an impossible one are never evaluated: sqrt(-1.0) would throw
    root_step(x) = Exponential(sqrt(x))
    @test logdensityof(markov_chain(Exponential(1.0), root_step, 3), [1.0, -1.0, 1.0]) == -Inf
    @test ForwardDiff.derivative(b -> logdensityof(markov_chain(Exponential(b), root_step, 3), [1.0, -1.0, 1.0]), 1.0) isa Real

    for p in ([0.2, 0.3, 0.5], [2.0, 3.0, 5.0], [1, 0, 3], Float32[0.2, 0.3, 0.5])
        d = Categorical(p)
        @test [logdensityof(d, k) for k in 1:3] ≈ log.(p ./ sum(p))
        l = Categorical(logp = log.(p))
        @test [logdensityof(l, k) for k in 1:3] ≈ log.(p ./ sum(p))
        @test all(x -> logdensityof(d, x) == logdensityof(l, x) == -Inf, (0, 4, 1.5, NaN, Inf, true))
    end
    @test all(p -> logdensityof(Categorical(p), 1) == -Inf, ([0.0, 0.0], [NaN, 1.0], [-0.1, 1.1], [Inf, 1.0]))
    @test all(l -> logdensityof(Categorical(logp = l), 1) == -Inf, ([-Inf, -Inf], [NaN, 0.0], [Inf, 0.0]))
end

@testset "Composable mixture, contamination, zero_inflate, MissingAtRandom, truncated, and censor decorators" begin
    # 1. mixture (vector and tuple forms), ForwardDiff.Dual weights, and mixed continuous+atomic roots
    mix_vec = mixture([0.3, 0.7], [Normal(-1.0, 0.5), Normal(2.0, 0.8)])
    mix_tup = mixture((0.3, 0.7), (Normal(-1.0, 0.5), Normal(2.0, 0.8)))
    @test massof(mix_vec) ≈ 1.0
    @test massof(mix_tup) ≈ 1.0
    @test logdensityof(mix_vec, 0.4) ≈
          log(0.3 * exp(logdensityof(Normal(-1.0, 0.5), 0.4)) + 0.7 * exp(logdensityof(Normal(2.0, 0.8), 0.4)))
    @test logdensityof(mix_tup, 0.4) ≈ logdensityof(mix_vec, 0.4)
    @test logdensities(mix_vec, [-1.0, 0.4, 2.0]) ≈ [logdensityof(mix_vec, x) for x in (-1.0, 0.4, 2.0)]
    @test_throws ArgumentError mixture([0.3, 0.3], [Normal(), Normal()])
    @test_throws DomainError mixture([-0.2, 1.2], [Normal(), Normal()])

    g_mix = ForwardDiff.gradient(
        w -> logdensityof(mixture(w, [Normal(-1.0, 0.5), Normal(2.0, 0.8)]), 0.4),
        [0.3, 0.7],
    )
    p1 = exp(logdensityof(Normal(-1.0, 0.5), 0.4))
    p2 = exp(logdensityof(Normal(2.0, 0.8), 0.4))
    @test g_mix ≈ [p1, p2] ./ (0.3 * p1 + 0.7 * p2)

    # 2. contaminate and zero_inflate (direct and curried |> forms, continuous + atomic MeasureJoin)
    c_norm = Normal(0.0, 1.0) |> contaminate(Normal(0.0, 10.0), 0.05)
    @test c_norm == contaminate(Normal(0.0, 1.0), Normal(0.0, 10.0), 0.05)
    @test massof(c_norm) ≈ 1.0
    @test logdensityof(c_norm, 0.5) ≈
          log(0.95 * exp(logdensityof(Normal(0.0, 1.0), 0.5)) + 0.05 * exp(logdensityof(Normal(0.0, 10.0), 0.5)))

    # Continuous zero_inflate: at x == 0.0, Dirac(0.0) dominates Lebesgue -> log(0.2); at x != 0 -> log(0.8) + logd(Normal)
    zi_norm = Normal(0.0, 1.0) |> zero_inflate(0.2)
    @test massof(zi_norm) ≈ 1.0
    @test logdensityof(zi_norm, 0.0) ≈ log(0.2)
    @test logdensityof(zi_norm, 1.2) ≈ log(0.8) + logdensityof(Normal(0.0, 1.0), 1.2)
    @test ForwardDiff.derivative(p -> logdensityof(zero_inflate(Normal(), p), 0.0), 0.2) ≈ 1 / 0.2
    @test ForwardDiff.derivative(p -> logdensityof(zero_inflate(Normal(), p), 1.2), 0.2) ≈ -1 / 0.8

    # Discrete zero_inflate: at k == 0, both share Counting root -> log(0.2 + 0.8 * P(X == 0))!
    zi_pois = Poisson(3.0) |> zero_inflate(0.2)
    @test logdensityof(zi_pois, 0) ≈ log(0.2 + 0.8 * exp(logdensityof(Poisson(3.0), 0)))
    @test logdensityof(zi_pois, 2) ≈ log(0.8) + logdensityof(Poisson(3.0), 2)

    # 3. MissingAtRandom / missing_at_random (direct, curried, boundaries p = 0 / p = 1, ForwardDiff.Dual)
    mar = Normal(1.0, 2.0) |> missing_at_random(0.15)
    @test mar == MissingAtRandom(Normal(1.0, 2.0), 0.15)
    @test massof(mar) ≈ 1.0
    @test insupportof(mar, missing)
    @test insupportof(mar, 0.5)
    @test logdensityof(mar, missing) ≈ log(0.15)
    @test logdensityof(mar, 0.5) ≈ log(0.85) + logdensityof(Normal(1.0, 2.0), 0.5)
    draws_mar = [rand(Xoshiro(i), mar) for i in 1:400]
    @test any(ismissing, draws_mar) && any(x -> x isa Float64, draws_mar)
    @test ForwardDiff.derivative(p -> logdensityof(missing_at_random(Normal(), p), missing), 0.25) ≈ 4.0
    @test ForwardDiff.derivative(p -> logdensityof(missing_at_random(Normal(), p), 0.3), 0.25) ≈ -1 / 0.75

    mar0 = missing_at_random(Normal(), 0.0)
    @test !insupportof(mar0, missing) && logdensityof(mar0, missing) == -Inf
    @test logdensityof(mar0, 0.5) ≈ logdensityof(Normal(), 0.5)
    # Nested dropout: missing if either stage drops the value
    mar_nested = missing_at_random(missing_at_random(Normal(), 0.1), 0.2)
    @test logdensityof(mar_nested, missing) ≈ log(0.28)
    @test exp(logdensityof(mar_nested, missing)) + exp(logdensityof(mar_nested, 0.3) - logdensityof(Normal(), 0.3)) ≈ 1
    @test insupportof(missing_at_random(missing_at_random(Normal(), 0.1), 0.0), missing)

    # One transform covers a mixture if all its components share a domain
    @test as(mixture([0.4, 0.6], [Normal(-1.0, 0.5), Normal(2.0, 0.8)])) == TV.asℝ
    @test as(contaminate(Exponential(1.0), Gamma(2.0, 1.0), 0.1)) == TV.asℝ₊
    @test_throws ArgumentError as(mixture((0.5, 0.5), (Normal(), Exponential(1.0))))
    @test_throws ArgumentError as(zero_inflate(Normal(), 0.2))

    mar1 = missing_at_random(Normal(), 1.0)
    @test insupportof(mar1, missing) && !insupportof(mar1, 0.5)
    @test logdensityof(mar1, missing) == 0.0 && logdensityof(mar1, 0.5) == -Inf
    @test rand(mar1) === missing && @inferred(testvalue(mar)) == 1.0

    # 4. truncated vs censor (OpenInterval interior: continuous, discrete, mixed, lo == hi collapse, extreme tails)
    tr = Normal(0.0, 1.0) |> truncated(-1.0, 1.5)
    cs = Normal(0.0, 1.0) |> censor(-1.0, 1.5)
    @test massof(tr) == 1
    @test massof(cs) == 1
    @test logdensityof(tr, -1.5) == -Inf && logdensityof(cs, -1.5) == -Inf
    @test logdensityof(tr, 2.0) == -Inf && logdensityof(cs, 2.0) == -Inf
    @test logdensityof(tr, 0.2) > logdensityof(Normal(), 0.2)
    @test logdensityof(cs, 0.2) ≈ logdensityof(Normal(), 0.2)
    @test logdensityof(cs, -1.0) ≈ log(smf(Normal(), -1.0))
    @test logdensityof(cs, 1.5) ≈ log(MeasureBase.csmf(Normal(), 1.5))
    @test logdensities(cs, [-1.5, -1.0, 0.2, 1.5, 2.0]) ≈
          [-Inf, log(smf(Normal(), -1.0)), logdensityof(Normal(), 0.2), log(MeasureBase.csmf(Normal(), 1.5)), -Inf]
    @test smf(cs, -1.2) == 0.0
    @test smf(cs, -1.0) ≈ smf(Normal(), -1.0)
    @test smf(cs, 0.3) ≈ smf(Normal(), 0.3)
    @test smf(cs, 1.5) == 1.0

    # Discrete censoring: strictly disjoint {1}, OpenInterval(1, 4) = {2, 3}, {4} — zero double counting!
    d_pois = Poisson(2.5)
    cs_pois = censor(d_pois, 1, 4)
    p_le1 = exp(logdensityof(d_pois, 0)) + exp(logdensityof(d_pois, 1))
    p_2 = exp(logdensityof(d_pois, 2))
    p_3 = exp(logdensityof(d_pois, 3))
    p_ge4 = 1.0 - (p_le1 + p_2 + p_3)
    @test exp(logdensityof(cs_pois, 1)) ≈ p_le1
    @test exp(logdensityof(cs_pois, 2)) ≈ p_2
    @test exp(logdensityof(cs_pois, 3)) ≈ p_3
    @test exp(logdensityof(cs_pois, 4)) ≈ p_ge4
    @test sum(exp(logdensityof(cs_pois, k)) for k in 1:4) ≈ 1.0
    @test logdensityof(cs_pois, 0) == -Inf && logdensityof(cs_pois, 5) == -Inf

    # Mixed censoring at an existing atom (`zero_inflate(Normal(), 0.2)` censored at [0.0, 1.5])
    cs_zi = censor(zi_norm, 0.0, 1.5)
    @test exp(logdensityof(cs_zi, 0.0)) ≈ 0.2 + 0.8 * 0.5
    @test logdensityof(cs_zi, 0.7) ≈ log(0.8) + logdensityof(Normal(), 0.7)
    @test exp(logdensityof(cs_zi, 1.5)) ≈ 0.8 * MeasureBase.csmf(Normal(), 1.5)

    # Point-collapsed lo == hi (both unit-mass and weighted measures!)
    @test censor(Normal(), 2.5, 2.5) == Dirac(2.5)
    cs_w_pt = censor(weightedmeasure(log(3.5), Normal()), 2.5, 2.5)
    @test massof(cs_w_pt) ≈ 3.5 && logdensityof(cs_w_pt, 2.5) ≈ log(3.5)

    # Extreme tail censoring preserves finite log-mass without Float64 underflow
    cs_tail = censor(Normal(), -20.0, 20.0)
    @test isfinite(logdensityof(cs_tail, -20.0))
    @test isfinite(logdensityof(cs_tail, 20.0))

    # Composed pipeline: Normal |> contaminate |> censor |> missing_at_random
    pipe =
        Normal(50.0, 25.0) |>
        contaminate(Normal(50.0, 100.0), 0.1) |>
        censor(0.0, 100.0) |>
        missing_at_random(0.08)
    @test massof(pipe) ≈ 1.0
    @test logdensityof(pipe, missing) ≈ log(0.08)
    @test isfinite(logdensityof(pipe, 0.0))
    @test isfinite(logdensityof(pipe, 50.0))
    @test isfinite(logdensityof(pipe, 100.0))
    @test logdensityof(pipe, -1.0) == -Inf

    # Additional PR 4 edge-case regressions:
    # - mixture(Vector, Tuple) with Dual weights & mixed roots
    g_mix_vt = ForwardDiff.gradient(
        w -> logdensityof(mixture(w, (Normal(0.0, 1.0), Dirac(0.0))), 0.0),
        [0.4, 0.6],
    )
    @test g_mix_vt ≈ [0.0, inv(0.6)]

    # - MissingAtRandom batched sampling, batched logdensities, logdensity_rel, and Dual massof
    mar_batch = rand(mar^20)
    @test mar_batch isa Vector{Union{Missing,Float64}} && length(mar_batch) == 20
    @test logdensities(mar, [0.5, missing, 1.2]) ≈
          [logdensityof(mar, 0.5), logdensityof(mar, missing), logdensityof(mar, 1.2)]
    mar_ref = missing_at_random(Normal(0.0, 1.0), 0.25)
    @test logdensity_rel(mar, mar_ref, missing) ≈ log(0.15 / 0.25)
    @test logdensity_rel(mar, mar_ref, 0.5) ≈ logdensityof(mar, 0.5) - logdensityof(mar_ref, 0.5)
    @test ForwardDiff.derivative(p -> massof(missing_at_random(Normal(), p)), 0.3) == 0.0

    # - Half-infinite censoring (continuous & discrete preserving Int draws)
    cs_half_hi = censor(Normal(), -Inf, 1.5)
    @test !insupportof(cs_half_hi, -Inf) && logdensityof(cs_half_hi, -Inf) == -Inf
    @test logdensityof(cs_half_hi, 0.0) ≈ logdensityof(Normal(), 0.0)
    @test logdensityof(cs_half_hi, 1.5) ≈ MeasureBase.logcsmf(Normal(), 1.5)
    cs_pois_lo = censor(Poisson(3.0), 2, Inf)
    @test rand(cs_pois_lo) isa Int && eltype(rand(cs_pois_lo^5)) === Int
    @test exp(logdensityof(cs_pois_lo, 2)) ≈ smf(Poisson(3.0), 2)

    # - Non-scalar rejection on censor fast paths & zero-mass lo == hi collapse
    @test_throws ArgumentError censor(MvNormal(μ = zeros(2)), 1.0, 1.0)
    @test_throws ArgumentError censor(MvNormal(μ = zeros(2)), -Inf, Inf)
    cs_zero = censor(weightedmeasure(-Inf, Normal()), 2.5, 2.5)
    @test massof(cs_zero) == 0.0 && logdensityof(cs_zero, 2.5) == -Inf

    # - ForwardDiff across discrete / boundary-atom / Dual-bound censor
    @test isfinite(ForwardDiff.derivative(λ -> logdensityof(censor(Poisson(λ), 1, 4), 4), 2.5))
    @test ForwardDiff.derivative(p -> logdensityof(censor(Bernoulli(p), -1, 0), 0), 0.0) ≈ 0.0
    @test ForwardDiff.derivative(w -> logdensityof(censor(weightedmeasure(w, Normal()), 2.5, 2.5), 2.5), 0.0) ≈ 1.0
    @test ForwardDiff.derivative(lo -> logdensityof(censor(Normal(), lo, 1.5), lo), -0.5) ≈
          exp(logdensityof(Normal(), -0.5)) / smf(Normal(), -0.5)
    @test rand(censor(Normal(), ForwardDiff.Dual(-1.0, 1.0), 1.5)) isa Real
end

@testset "Sequential MarkovChain, Autoregressive, and projective infinite measures" begin
    # 0. Guardrail: DynamicIterators-free implementation and Project.toml
    proj_txt = read(joinpath(@__DIR__, "..", "Project.toml"), String)
    @test !occursin("DynamicIterators", proj_txt)
    @test !isdefined(MeasureTheory, :DynamicIterators)
    @test !isfile(joinpath(@__DIR__, "..", "src", "realized.jl"))
    @test !isfile(joinpath(@__DIR__, "..", "src", "resettable-rng.jl"))

    # 1. MarkovChain / markov_chain (continuous, discrete, do-block, AD, Float32, out-of-support)
    @test_throws ArgumentError MarkovChain(Normal(), x -> Normal(x, 1.0), 0)
    mc_ar1 = markov_chain(Normal(0.0, 1.2), x -> Normal(0.75 * x, 0.5), 4)
    mc_do = markov_chain(Normal(0.0, 1.2), 4) do x
        Normal(0.75 * x, 0.5)
    end
    @test mc_ar1 isa MarkovChain && mc_do isa MarkovChain
    @test massof(mc_ar1) == 1.0
    @test basemeasure(mc_ar1) == MeasureBase.LebesgueBase()^4

    xs_mc = [0.4, -0.2, 0.3, 0.1]
    expected_mc_ld =
        logdensityof(Normal(0.0, 1.2), xs_mc[1]) +
        sum(t -> logdensityof(Normal(0.75 * xs_mc[t - 1], 0.5), xs_mc[t]), 2:4)
    @test logdensityof(mc_ar1, xs_mc) ≈ expected_mc_ld
    @test logdensity_rel(mc_ar1, Normal()^4, xs_mc) ≈ expected_mc_ld - logdensityof(Normal()^4, xs_mc)
    @test !insupportof(mc_ar1, [1.0, 2.0])
    @test_throws ArgumentError logdensityof(mc_ar1, [1.0, 2.0])
    @test logdensityof(mc_ar1, [0.4, Inf, 0.3, 0.1]) == -Inf

    # TransformVariables.as bridge for MarkovChain
    mc_pos = MarkovChain(Exponential(1.5), x -> Gamma(2.0, x), 3)
    t_mc = as(mc_pos)
    @test TV.dimension(t_mc) == 3
    v_mc = TV.transform(t_mc, [-0.5, 0.2, 0.8])
    @test insupportof(mc_pos, v_mc)
    # Out-of-support early exit before evaluating invalid Gamma(2.0, -1.0)
    @test logdensityof(mc_pos, [-1.0, 0.5, 0.5]) == -Inf

    # Float32 GenContext & discrete Counting MarkovChain
    x_mc32 = rand(MeasureBase.GenContext{Float32}(), MarkovChain(Normal(0.0f0, 1.0f0), x -> Normal(0.5f0 * x, 1.0f0), 5))
    @test length(x_mc32) == 5 && eltype(x_mc32) === Float32

    mc_disc = MarkovChain(Poisson(2.0), k -> Poisson(k + 0.5), 3)
    @test basemeasure(mc_disc) == MeasureBase.CountingBase()^3
    ks_mc = [2, 1, 3]
    @test logdensityof(mc_disc, ks_mc) ≈
          logdensityof(Poisson(2.0), 2) + logdensityof(Poisson(2.5), 1) + logdensityof(Poisson(1.5), 3)
    @test logdensityof(mc_disc, [2, -1, 3]) == -Inf

    P_cat = ([0.8, 0.2], [0.3, 0.7])
    mc_cat = MarkovChain(Categorical([0.6, 0.4]), s -> Categorical(P_cat[s]), 3)
    @test basemeasure(mc_cat) == MeasureBase.CountingBase()^3
    @test logdensityof(mc_cat, [1, 2, 2]) ≈ log(0.6) + log(0.2) + log(0.7)
    @test logdensityof(mc_cat, [1, 3, 2]) == -Inf

    # ForwardDiff gradients w.r.t. transition parameters and trajectory states
    g_mc_θ = ForwardDiff.gradient(
        θ -> logdensityof(MarkovChain(Normal(0.0, θ[1]), x -> Normal(θ[2] * x, θ[3]), 4), xs_mc),
        [1.2, 0.75, 0.5],
    )
    g_mc_θ_ref = ForwardDiff.gradient(
        θ ->
            logdensityof(Normal(0.0, θ[1]), xs_mc[1]) +
            sum(t -> logdensityof(Normal(θ[2] * xs_mc[t - 1], θ[3]), xs_mc[t]), 2:4),
        [1.2, 0.75, 0.5],
    )
    @test g_mc_θ ≈ g_mc_θ_ref
    @test ForwardDiff.gradient(y -> logdensityof(mc_ar1, y), xs_mc) ≈
          ForwardDiff.gradient(
              y ->
                  logdensityof(Normal(0.0, 1.2), y[1]) +
                  sum(t -> logdensityof(Normal(0.75 * y[t - 1], 0.5), y[t]), 2:4),
              xs_mc,
          )

    # 2. Autoregressive & interpolate_kernels (local per-token vs global sequence mixture!)
    @test_throws ArgumentError Autoregressive(ctx -> Normal(), Float64[], -1)
    ar0 = autoregressive(ctx -> Normal(), [1.0, 2.0], 0)
    @test massof(ar0) == 1.0
    @test insupportof(ar0, Float64[])
    @test logdensityof(ar0, Float64[]) == 0.0
    @test rand(ar0) == Float64[]

    k_mean = ctx -> Normal(isempty(ctx) ? 0.0 : 0.6 * sum(ctx) / length(ctx), 0.4)
    k_last = ctx -> Normal(isempty(ctx) ? 0.0 : -0.5 * last(ctx), 0.9)
    @test_throws DomainError interpolate_kernels(k_mean, k_last, 1.2)

    λ_w = 0.35
    k_interp = interpolate_kernels(k_mean, k_last, λ_w)
    pfx = [0.8, -0.4]
    # At length n = 1, local kernel interpolation coincides with global 2-component sequence mixture
    ar1_loc = autoregressive(k_interp, pfx, 1)
    seq1 = [0.5]
    glob1 = log(
        λ_w * exp(logdensityof(autoregressive(k_mean, pfx, 1), seq1)) +
        (1 - λ_w) * exp(logdensityof(autoregressive(k_last, pfx, 1), seq1)),
    )
    @test logdensityof(ar1_loc, seq1) ≈ glob1

    # At length n = 3, per-step convex kernel interpolation strictly diverges from global sequence mixture
    ar3_loc = autoregressive(k_interp, pfx, 3)
    seq3 = [0.5, -0.2, 0.7]
    manual_loc3 =
        logdensityof(k_interp(pfx), seq3[1]) +
        logdensityof(k_interp(vcat(pfx, seq3[1:1])), seq3[2]) +
        logdensityof(k_interp(vcat(pfx, seq3[1:2])), seq3[3])
    glob3 = log(
        λ_w * exp(logdensityof(autoregressive(k_mean, pfx, 3), seq3)) +
        (1 - λ_w) * exp(logdensityof(autoregressive(k_last, pfx, 3), seq3)),
    )
    @test logdensityof(ar3_loc, seq3) ≈ manual_loc3
    @test abs(logdensityof(ar3_loc, seq3) - glob3) > 1e-3

    # Context-dependent interpolation weight λ(ctx) & ForwardDiff through λ
    k_ctx_interp = interpolate_kernels(k_mean, k_last, ctx -> inv(1.0 + length(ctx)))
    ar_ctx = autoregressive(k_ctx_interp, pfx, 2)
    @test length(rand(ar_ctx)) == 2
    @test isfinite(logdensityof(ar_ctx, [0.2, -0.1]))
    g_ar_λ = ForwardDiff.derivative(
        w -> logdensityof(autoregressive(interpolate_kernels(k_mean, k_last, w), pfx, 2), [0.5, -0.2]),
        0.35,
    )
    @test isfinite(g_ar_λ)

    # 3. Projective InfiniteIID & MemoizedSequence
    inf_norm = InfiniteIID(Normal(1.0, 2.0))
    @test massof(inf_norm) == 1.0
    @test_throws ArgumentError logdensityof(inf_norm, [1.0, 2.0])

    seq_draw = rand(Xoshiro(42), inf_norm)
    @test seq_draw isa MemoizedSequence
    v_billion = seq_draw[10^9]
    @test v_billion isa Float64
    @test seq_draw[10^9] === v_billion
    slice_vals = seq_draw[[1, 37, 1, 10^9, 37]]
    @test slice_vals[1] === slice_vals[3]
    @test slice_vals[2] === slice_vals[5]
    @test slice_vals[4] === v_billion

    seq_f32 = rand(MeasureBase.GenContext{Float32}(Xoshiro(7)), InfiniteIID(Normal(0.0f0, 1.0f0)))
    @test seq_f32[5] isa Float32

    proj_iid = project_finite(inf_norm, [10, 37, 10, 10^9, 37])
    @test proj_iid.distinct_indices == [10, 37, 10^9]
    @test proj_iid.slot_map == [1, 2, 1, 3, 2]
    @test logdensityof(proj_iid.measure, [0.5, -0.3, 1.8]) ≈
          logdensityof(Normal(1.0, 2.0)^3, [0.5, -0.3, 1.8])

    # 4. Projective InfiniteGaussianProcess & MemoizedGPRealization
    @test_throws ArgumentError InfiniteGaussianProcess(x -> 0.0, (a, b) -> exp(-(a - b)^2); jitter = -1e-6)
    rbf_gp(ℓ, σ) = InfiniteGaussianProcess(
        x -> 0.5 * sin(x),
        (x, y) -> σ^2 * exp(-0.5 * ((x - y) / ℓ)^2);
        jitter = 1e-8,
    )
    gp = rbf_gp(1.2, 0.8)
    @test massof(gp) == 1.0
    @test_throws ArgumentError logdensityof(gp, [0.1, 0.2])

    f_gp = rand(Xoshiro(123), gp)
    @test f_gp isa MemoizedGPRealization
    y_at_1 = f_gp(1.0)
    @test f_gp(1.0) === y_at_1 && f_gp[1.0] === y_at_1
    ys_grid = f_gp[[0.0, 1.0, 2.0, 1.0]]
    @test ys_grid[2] === y_at_1 && ys_grid[4] === y_at_1
    # Smoothness: ultra-nearby query x = 1.0 + 1e-6 should stay close to f(1.0)
    @test abs(f_gp(1.0 + 1e-6) - y_at_1) < 0.05

    proj_gp = project_finite(gp, [0.0, 1.5, 0.0, 3.0])
    @test proj_gp.distinct_indices == [0.0, 1.5, 3.0]
    @test proj_gp.slot_map == [1, 2, 1, 3]
    @test proj_gp.measure isa MvNormal
    y_obs = [0.2, 0.6, -0.1]
    @test isfinite(logdensityof(proj_gp.measure, y_obs))

    # ForwardDiff gradient w.r.t. GP kernel hyperparameters through project_finite
    g_gp = ForwardDiff.gradient(
        θ -> logdensityof(project_finite(rbf_gp(θ[1], θ[2]), [0.0, 1.5, 3.0]).measure, y_obs),
        [1.2, 0.8],
    )
    @test length(g_gp) == 2 && all(isfinite, g_gp)

    proj_gp_empty = project_finite(gp, Float64[])
    @test isempty(proj_gp_empty.distinct_indices) && logdensityof(proj_gp_empty.measure, Float64[]) == 0.0

    # Additional PR 3 edge-case regressions:
    # - Out-of-support early exit with ForwardDiff.Dual inside mc.transition
    d_dual_tr = MarkovChain(Exponential(1.5), x -> Gamma(ForwardDiff.Dual(2.0, 1.0), x), 3)
    v_oot = logdensityof(d_dual_tr, [-1.0, 0.5, 0.5])
    @test v_oot isa ForwardDiff.Dual && ForwardDiff.value(v_oot) == -Inf

    # - Boundary λ = 0.0 and λ = 1.0 in interpolate_kernels (even with mixed Dirac + Lebesgue!)
    k_b0 = interpolate_kernels(ctx -> Dirac(0.0), ctx -> Normal(0.0, 1.0), 0.0)
    k_b1 = interpolate_kernels(ctx -> Dirac(0.0), ctx -> Normal(0.0, 1.0), 1.0)
    @test logdensityof(k_b0(Float64[]), 0.0) ≈ logdensityof(Normal(0.0, 1.0), 0.0)
    @test logdensityof(k_b1(Float64[]), 0.0) == 0.0

    # - Heterogeneous step widening (Dirac(0) initial -> Normal float transitions)
    mc_het = MarkovChain(Dirac(0), x -> Normal(x + 0.5, 1.0), 3)
    @test eltype(rand(mc_het)) === Float64 && eltype(testvalue(mc_het)) === Float64

    # - Float32 MemoizedGPRealization at nearby points + -0.0 / integer / invalid GP checks
    f_gp32 = rand(MeasureBase.GenContext{Float32}(Xoshiro(99)), rbf_gp(1.0f0, 0.8f0))
    y32_a = f_gp32(0.0f0)
    y32_b = f_gp32(1.0f-4)
    y32_c = f_gp32(1.0f0)
    @test all(x -> x isa Float32 && isfinite(x), (y32_a, y32_b, y32_c))
    @test insupportof(gp, f_gp) && !insupportof(gp, [1.0, 2.0])
    @test insupportof(inf_norm, seq_draw) && !insupportof(inf_norm, [1.0, 2.0])
    @test_throws DomainError f_gp(NaN)
    @test length(project_finite(gp, [0.0, -0.0]).distinct_indices) == 1
    @test project_finite(gp, [1, 2, 1]).slot_map == [1, 2, 1]
    bad_gp = InfiniteGaussianProcess(x -> 0.0, (x, y) -> -1.0)
    @test_throws DomainError rand(bad_gp)(0.0)
    @test_throws DomainError project_finite(bad_gp, [0.0])
end

@testset "Batch A: OrderStatistic and new parameterizations (#69, #104)" begin
    # 1. OrderStatistic validation, continuous, discrete, and mixed (censored) measures
    @test_throws ArgumentError OrderStatistic(Normal(), 0, 1)
    @test_throws ArgumentError OrderStatistic(Normal(), 5, 0)
    @test_throws ArgumentError OrderStatistic(Normal(), 5, 6)
    @test_throws ArgumentError OrderStatistic(Normal(), 5, true)
    @test_throws ArgumentError OrderStatistic(Normal()^2, 3, 1)
    @test_throws ArgumentError OrderStatistic(weightedmeasure(0.5, Normal()), 3, 1)

    # Continuous OrderStatistic: Uniform(0, 1) r-th of n is Beta(r, n - r + 1)
    for (n_os, r_os) in ((5, 1), (5, 3), (5, 5), (1, 1))
        os_u = OrderStatistic(Uniform(0.0, 1.0), n_os, r_os)
        b_ref = Beta(r_os, n_os - r_os + 1)
        for x_u in (0.05, 0.25, 0.5, 0.9)
            @test logdensityof(os_u, x_u) ≈ logdensityof(b_ref, x_u)
            @test smf(os_u, x_u) ≈ smf(b_ref, x_u)
            @test MeasureBase.csmf(os_u, x_u) ≈ MeasureBase.csmf(b_ref, x_u)
        end
        @test logdensityof(os_u, -0.1) == -Inf
        @test logdensityof(os_u, 1.2) == -Inf
        @test as(os_u) == as(Uniform(0.0, 1.0))
        test_transport(os_u, Normal())
    end
    @test as(OrderStatistic(Uniform(), 5, 3)) == as𝕀
    # Boundary density of min/max Uniform(0, 1)
    @test exp(logdensityof(OrderStatistic(Uniform(0.0, 1.0), 4, 1), 0.0)) ≈ 4.0
    @test exp(logdensityof(OrderStatistic(Uniform(0.0, 1.0), 4, 4), 1.0)) ≈ 4.0

    # Continuous OrderStatistic on shifted/scaled Normal: transport + ForwardDiff Jacobian & AD wrt params
    os_norm = OrderStatistic(Normal(1.2, 0.8), 6, 4)
    test_transport(os_norm, Normal())
    f_os = transport_to(os_norm, Normal())
    z_os = 0.4
    _, ladj_os = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_os, z_os)
    @test log(abs(ForwardDiff.derivative(f_os, z_os))) ≈ ladj_os atol = 1e-6 rtol = 1e-6
    # Extreme tail round-trip stability
    for l_ext in (-30.0, 30.0)
        x_ext = MeasureBase.transport_from_std(MeasureBase.StdLogistic, os_norm, l_ext)
        @test isfinite(x_ext)
        @test MeasureBase.transport_to_std(MeasureBase.StdLogistic, os_norm, x_ext) ≈ l_ext rtol = 1e-6
    end
    g_os = ForwardDiff.gradient(
        θ -> logdensityof(OrderStatistic(Normal(θ[1], θ[2]), 5, 2), 0.7),
        [1.0, 1.5],
    )
    @test length(g_os) == 2 && all(isfinite, g_os)
    @test eltype(rand(MeasureBase.GenContext{Float32}(Xoshiro(11)), OrderStatistic(Normal(0.0f0, 1.0f0), 5, 2))) === Float32

    # Discrete OrderStatistic: probabilities sum to 1 and match exact CDF differences + ForwardDiff
    d_cat = Categorical([0.15, 0.35, 0.30, 0.20])
    for r_c in 1:6
        os_cat = OrderStatistic(d_cat, 6, r_c)
        pmf_os = [exp(logdensityof(os_cat, k)) for k in 1:4]
        @test sum(pmf_os) ≈ 1.0 atol = 1e-13
        for k in 1:4
            F_hi = smf(d_cat, k)
            F_lo = smf(d_cat, k - 1)
            ref_p = StatsFuns.betacdf(r_c, 6 - r_c + 1, F_hi) - StatsFuns.betacdf(r_c, 6 - r_c + 1, F_lo)
            @test pmf_os[k] ≈ ref_p atol = 1e-13
        end
    end
    # Large n > 32 discrete OrderStatistic + ForwardDiff wrt discrete parameter p
    os_bin40 = OrderStatistic(Binomial(4, 0.35), 40, 25)
    @test sum(exp(logdensityof(os_bin40, k)) for k in 0:4) ≈ 1.0 atol = 1e-11
    g_os_disc = ForwardDiff.derivative(
        p -> logdensityof(OrderStatistic(Bernoulli(p), 5, 3), true),
        0.4,
    )
    # P(X_(3) = 1) for Bernoulli(p), n=5: X_(3)=1 iff #{1s} >= 3, so d/dp log I_p(3, 3) = (p^2 (1-p)^2 / B(3, 3)) / I_p(3, 3)
    @test g_os_disc ≈
          (0.4^2 * 0.6^2) /
          (exp(MeasureTheory.SpecialFunctions.logbeta(3, 3)) * StatsFuns.betacdf(3, 3, 0.4)) atol = 1e-10

    # Mixed continuous + boundary-atom OrderStatistic on censor(Normal(), lo, hi): total mass integrates + sums to 1!
    cm = censor(Normal(0.2, 1.0), -0.5, 0.8)
    os_cm = OrderStatistic(cm, 4, 2)
    p_lo = exp(MeasureBase.logdensity_rel(os_cm, Dirac(-0.5), -0.5))
    p_hi = exp(MeasureBase.logdensity_rel(os_cm, Dirac(0.8), 0.8))
    # Midpoint Riemann check of interior integral + boundary atoms = 1
    xs_mid = range(-0.5 + 0.65e-4, 0.8 - 0.65e-4; length = 10_000)
    dx_mid = step(xs_mid)
    int_mass = sum(exp(MeasureBase.logdensity_rel(os_cm, MeasureBase.LebesgueBase(), x)) for x in xs_mid) * dx_mid
    @test p_lo + int_mass + p_hi ≈ 1.0 atol = 1e-5

    # 2. Extra parameterizations on Beta, BetaPrime, BetaBinomial, Dirichlet, Bernoulli, Multinomial, Gamma, InverseGamma, HalfLaplace
    b_mn = Beta(μ = 0.3, ν = 20.0)
    b_lmn = Beta(logitμ = StatsFuns.logit(0.3), kappa = 20.0)
    b_ab = Beta(6.0, 14.0)
    @test mean(b_mn) ≈ 0.3 && mean(b_lmn) ≈ 0.3
    @test var(b_mn) ≈ var(b_ab) && var(b_lmn) ≈ var(b_ab)
    @test logdensityof(b_mn, 0.42) ≈ logdensityof(b_ab, 0.42)
    @test logdensityof(b_lmn, 0.42) ≈ logdensityof(b_ab, 0.42)
    @test transform(asparams(Beta{(:μ, :ν)}), [0.2, -0.3]) isa NamedTuple{(:μ, :ν)}
    @test transform(asparams(Beta{(:logitμ, :ν)}), [0.2, -0.3]) isa NamedTuple{(:logitμ, :ν)}

    bp_mn = BetaPrime(μ = 2.5, df = 5.0)
    bp_ab = BetaPrime(12.5, 6.0)
    @test mean(bp_mn) ≈ 2.5 && mean(bp_ab) ≈ 2.5
    @test var(bp_mn) ≈ var(bp_ab)
    @test logdensityof(bp_mn, 1.7) ≈ logdensityof(bp_ab, 1.7)
    @test isnan(mean(BetaPrime(2.0, 0.8))) && isnan(var(BetaPrime(2.0, 1.8)))

    bb_mn = BetaBinomial(n = 12, μ = 0.25, ν = 16.0)
    bb_lmn = BetaBinomial(n = 12, logitμ = StatsFuns.logit(0.25), df = 16.0)
    bb_ab = BetaBinomial(12, 4.0, 12.0)
    @test mean(bb_mn) ≈ 3.0 && mean(bb_lmn) ≈ 3.0
    @test var(bb_mn) ≈ var(bb_ab) && std(bb_mn) ≈ sqrt(var(bb_ab))
    @test logdensityof(bb_mn, 4) ≈ logdensityof(bb_ab, 4)
    @test logdensityof(bb_lmn, 4) ≈ logdensityof(bb_ab, 4)

    dir_mn = Dirichlet(μ = [0.2, 0.3, 0.5], ν = 15.0)
    dir_a = Dirichlet([3.0, 4.5, 7.5])
    x_simp = [0.25, 0.35, 0.40]
    @test logdensityof(dir_mn, x_simp) ≈ logdensityof(dir_a, x_simp)
    @test mean(dir_mn) ≈ [0.2, 0.3, 0.5]
    @test var(dir_mn) ≈ var(Dists.Dirichlet([3.0, 4.5, 7.5]))
    @test cov(dir_mn) ≈ cov(Dists.Dirichlet([3.0, 4.5, 7.5]))
    test_transport(dir_mn, Normal()^2)
    @test transform(asparams(dir_mn), [0.1, -0.2, 0.3]) isa NamedTuple{(:μ, :ν)}

    bern_pr = Bernoulli(probitp = 0.5)
    @test logdensityof(bern_pr, true) ≈ logdensityof(Bernoulli(StatsFuns.normcdf(0.5)), true)
    @test logdensityof(bern_pr, false) ≈ logdensityof(Bernoulli(StatsFuns.normcdf(0.5)), false)
    @test convolve(bern_pr, bern_pr) == Binomial(n = 2, probitp = 0.5)

    lp_mn = [-0.5, 0.4, 1.1]
    p_mn = exp.(lp_mn) ./ sum(exp.(lp_mn))
    mn_lp = Multinomial(n = 6, logp = lp_mn)
    mn_p = Multinomial(n = 6, p = p_mn)
    @test logdensityof(mn_lp, [1, 2, 3]) ≈ logdensityof(mn_p, [1, 2, 3])
    X_mn = [1 0; 2 6; 3 0]
    @test logdensities(mn_lp, X_mn) ≈ logdensities(mn_p, X_mn)
    @test mean(mn_lp) ≈ mean(mn_p) && cov(mn_lp) ≈ cov(mn_p)
    # Zero-probability category in Multinomial(n, logp) with 0 count does not NaN
    @test isfinite(logdensityof(Multinomial(n = 4, logp = [0.0, -Inf, 1.0]), [1, 0, 3]))
    @test logdensityof(Multinomial(n = 4, logp = [0.0, -Inf, 1.0]), [1, 1, 2]) == -Inf
    g_mn_lp = ForwardDiff.gradient(v -> logdensityof(Multinomial(n = 5, logp = v), [1, 2, 2]), lp_mn)
    @test length(g_mn_lp) == 3 && all(isfinite, g_mn_lp)

    # Consistent (μ, ϕ) across Gamma and InverseGamma: identical mean μ and variance ϕ*μ²
    ig_mp = InverseGamma(μ = 10.0, ϕ = 0.25)
    ga_mp = Gamma(μ = 10.0, ϕ = 0.25)
    @test mean(ig_mp) ≈ 10.0 && var(ig_mp) ≈ 25.0
    @test mean(ga_mp) ≈ 10.0 && var(ga_mp) ≈ 25.0
    @test logdensityof(InverseGamma(k = 3.0, λ = 2.0), 0.8) ≈
          logdensityof(InverseGamma(3.0, 0.5), 0.8)
    @test logdensityof(InverseGamma(k = 3.0, logσ = log(0.5)), 0.8) ≈
          logdensityof(InverseGamma(3.0, 0.5), 0.8)
    @test logdensityof(Gamma(k = 3.0, logσ = log(1.5)), 0.8) ≈
          logdensityof(Gamma(3.0, 1.5), 0.8)
    @test logdensityof(Gamma(k = 3.0, logλ = log(2.0)), 0.8) ≈
          logdensityof(Gamma(k = 3.0, λ = 2.0), 0.8)
    @test logdensityof(HalfLaplace(2.0), 1.3) ≈ logdensityof(Exponential(β = 2.0), 1.3)
    @test mean(Laplace(1.5, 2.0)) ≈ 1.5 && var(Laplace(1.5, 2.0)) ≈ 8.0
    @test mean(Gumbel(1.0, 2.0)) ≈ 1.0 + 2.0 * Base.MathConstants.eulergamma
    @test var(Gumbel(1.0, 2.0)) ≈ 4.0 * π^2 / 6
    @test mean(StudentT(4.0, 1.5, 2.0)) ≈ 1.5 && var(StudentT(4.0, 1.5, 2.0)) ≈ 8.0
    @test isnan(mean(StudentT(1.0))) && isinf(var(StudentT(1.5)))
    @test mean(ScaledInvChiSq(6.0, 2.0)) ≈ 3.0 && mean(SnedecorF(4.0, 6.0)) ≈ 1.5

    # 3. Adversarial review regressions (extreme log-scales, Γ(0) poles, Fill cov, discrete tiny-p invsmf, Dual OrderStatistic, BetaPrime tails, Float32 inference, Int overflow)
    @test isfinite(logdensityof(Gamma(k = 2.0, logσ = 800.0), 1.0))
    @test isfinite(logdensityof(Gamma(k = 2.0, logλ = -800.0), 1.0))
    @test isfinite(logdensityof(InverseGamma(k = 2.0, logσ = -800.0), 1.0))
    @test isfinite(logdensityof(InverseGamma(k = 2.0, logλ = 800.0), 1.0))
    @test isfinite(logdensityof(InverseGamma(k = 2.0, logσ = 700.0), 1e305))
    @test convolve(Gamma(k = 2.0, logσ = 800.0), Gamma(k = 3.0, logσ = 800.0)) ==
          Gamma(k = 5.0, logσ = 800.0)
    @test convolve(Gamma(k = 2.0, logλ = -800.0), Gamma(k = 3.0, logλ = -800.0)) ==
          Gamma(k = 5.0, logλ = -800.0)

    @test isfinite(logdensityof(Beta(logitμ = 800.0, ν = 2.0), 0.5))
    @test isfinite(logdensityof(Beta(logitμ = -800.0, ν = 2.0), 0.5))
    @test logdensityof(BetaBinomial(n = 5, logitμ = 800.0, ν = 10.0), 5) ≈ 0.0 atol = 1e-12
    @test logdensityof(BetaBinomial(n = 5, logitμ = 800.0, ν = 10.0), 4) ≈
          log(50.0 / 14.0) - 800.0 atol = 1e-10
    @test logdensityof(BetaBinomial(n = 5, μ = 0.0, ν = 10.0), 0) ≈ 0.0 atol = 1e-12
    @test logdensityof(BetaBinomial(n = 5, μ = 0.0, ν = 10.0), 2) == -Inf

    # Immutable FillArrays / SVector covariance on Dirichlet and Multinomial
    @test Matrix(cov(Dirichlet(3, 2.0))) ≈ Matrix(cov(Dirichlet([2.0, 2.0, 2.0])))
    @test Matrix(cov(Multinomial(6, FillArrays.Fill(1 / 3, 3)))) ≈
          Matrix(cov(Multinomial(6, [1 / 3, 1 / 3, 1 / 3])))
    @test testvalue(Multinomial(MeasureBase.static(4), [0.2, 0.8])) == [0, 4]
    @test logdensities(Multinomial(1e20, [0.5, 0.5]), [0 1; 1 0]) == [-Inf, -Inf]

    # Discrete OrderStatistic & BetaBinomial tiny-p invsmf Galois preservation
    os_tiny_cat = OrderStatistic(Categorical([0.0, 0.5, 0.5]), 3, 1)
    @test invsmf(os_tiny_cat, 1e-16) == 2
    os_tiny_p = OrderStatistic(Categorical([0.0, 1e-16, 1.0 - 1e-16]), 1, 1)
    @test invsmf(os_tiny_p, 1e-16) == 2
    @test invsmf(os_tiny_p, 3, smf(os_tiny_p, 3, 2)) == 2

    # ForwardDiff wrt x on OrderStatistic(Beta(2, 3), 5, 2) (logdensityof & both transport directions)
    os_beta = OrderStatistic(Beta(2.0, 3.0), 5, 2)
    x_ob = 0.37
    fd_ob = ForwardDiff.derivative(x -> logdensityof(os_beta, x), x_ob)
    num_ob = (logdensityof(os_beta, x_ob + 1e-7) - logdensityof(os_beta, x_ob - 1e-7)) / 2e-7
    @test fd_ob ≈ num_ob rtol = 1e-6
    f_ob_fwd = transport_to(os_beta, Normal())
    f_ob_inv = transport_to(Normal(), os_beta)
    _, ladj_ob_fwd = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_ob_fwd, 0.3)
    _, ladj_ob_inv = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_ob_inv, x_ob)
    @test log(abs(ForwardDiff.derivative(f_ob_fwd, 0.3))) ≈ ladj_ob_fwd rtol = 1e-6
    @test log(abs(ForwardDiff.derivative(f_ob_inv, x_ob))) ≈ ladj_ob_inv rtol = 1e-6

    # Deep-tail OrderStatistic logsmf/logcsmf & invlogsmf/invlogcsmf round-trip
    os_n5 = OrderStatistic(Normal(), 5, 2)
    lp_deep = MeasureBase.logsmf(os_n5, -40.0)
    lq_deep = MeasureBase.logcsmf(os_n5, 40.0)
    @test isfinite(lp_deep)
    @test MeasureBase.invlogsmf(os_n5, lp_deep) ≈ -40.0 rtol = 1e-6
    @test isfinite(lq_deep)
    @test MeasureBase.invlogcsmf(os_n5, lq_deep) ≈ 40.0 rtol = 1e-6

    # Float32 inference on OrderStatistic
    os_f32 = OrderStatistic(Normal(0.0f0, 1.0f0), 5, 2)
    @test @inferred(invsmf(os_f32, 0.3f0)) isa Float32
    @test @inferred(MeasureBase.invcsmf(os_f32, 0.3f0)) isa Float32
    @test @inferred(MeasureBase.invlogsmf(os_f32, -1.2f0)) isa Float32
    @test @inferred(MeasureBase.invlogcsmf(os_f32, -1.2f0)) isa Float32
    @test @inferred(rand(MeasureBase.GenContext{Float32}(Xoshiro(7)), OrderStatistic(Normal(), 5, 2))) isa Float32

    # BetaPrime kappa alias, extreme upper tail smf/csmf/invcsmf, and tiny-shape log-space sampling
    @test BetaPrime(μ = 2.0, kappa = 5.0) == BetaPrime(μ = 2.0, ν = 5.0)
    bp2 = BetaPrime(2.0, 2.0)
    @test MeasureBase.csmf(bp2, 1e17) > 0.0
    @test isfinite(MeasureBase.invcsmf(bp2, 1e-25)) && MeasureBase.invcsmf(bp2, 1e-25) > 1e11
    bp_tiny = BetaPrime(1e-5, 1e-5)
    @test all(x -> isfinite(x) || x > 0, [rand(Xoshiro(i), bp_tiny) for i in 1:50])
    @test !any(isnan, [rand(Xoshiro(i), bp_tiny) for i in 1:50])

    # Integer overflow prevention in variance formulas
    @test var(Beta(100_000, 100_000)) > 0
    @test var(BetaPrime(100_000, 100_000)) > 0
    @test var(BetaBinomial(100_000, 100_000, 100_000)) > 0
    @test var(InverseGamma(100_000, 100_000)) > 0
    @test var(ScaledInvChiSq(100_000, 100_000)) > 0
    @test var(SnedecorF(100_000, 100_000)) > 0
end

@testset "Batch B: Continuous univariate distributions" begin
    # Principle-of-least-surprise keyword-only 2-arg guard on LogNormal & LogitNormal
    @test_throws MethodError LogNormal(0.0, 1.0)
    @test_throws MethodError LogitNormal(0.0, 1.0)

    # Consistent (μ, ϕ) on LogNormal matches Gamma(μ, ϕ) mean and variance
    ln_mp = LogNormal(μ = 10.0, ϕ = 0.25)
    ga_mp = Gamma(μ = 10.0, ϕ = 0.25)
    @test mean(ln_mp) ≈ 10.0 && var(ln_mp) ≈ 25.0
    @test mean(ga_mp) ≈ 10.0 && var(ga_mp) ≈ 25.0

    # Parity with Distributions.jl logpdf, mean, var across all families with Dists equivalents
    parity_pairs = [
        (Logistic(), Dists.Logistic(), 0.7),
        (Logistic(1.2, 0.8), Dists.Logistic(1.2, 0.8), 0.7),
        (Logistic(μ = 1.2, λ = 1.25), Dists.Logistic(1.2, 0.8), 0.7),
        (LogNormal(), Dists.LogNormal(0.0, 1.0), 1.4),
        (LogNormal(μ_log = 0.6, σ_log = 0.8), Dists.LogNormal(0.6, 0.8), 1.4),
        (LogNormal(μ_log = 0.6, λ_log = 1.25), Dists.LogNormal(0.6, 0.8), 1.4),
        (LogNormal(μ_log = 0.6, σ²_log = 0.64), Dists.LogNormal(0.6, 0.8), 1.4),
        (LogNormal(μ_log = 0.6, τ_log = 1.0 / 0.64), Dists.LogNormal(0.6, 0.8), 1.4),
        (LogNormal(μ_log = 0.6, logσ_log = log(0.8)), Dists.LogNormal(0.6, 0.8), 1.4),
        (LogitNormal(), Dists.LogitNormal(0.0, 1.0), 0.35),
        (LogitNormal(μ_logit = 0.4, σ_logit = 0.9), Dists.LogitNormal(0.4, 0.9), 0.35),
        (LogitNormal(μ_logit = 0.4, λ_logit = 1 / 0.9), Dists.LogitNormal(0.4, 0.9), 0.35),
        (Weibull(2.3, 1.7), Dists.Weibull(2.3, 1.7), 1.2),
        (Weibull(k = 2.3, λ = 1 / 1.7), Dists.Weibull(2.3, 1.7), 1.2),
        (ChiSq(4.5), Dists.Chisq(4.5), 2.1),
        (InvChiSq(6.0), Dists.InverseGamma(3.0, 0.5), 0.3),
        (Chi(4.5), Dists.Chi(4.5), 1.4),
        (InverseGaussian(1.8, 3.2), Dists.InverseGaussian(1.8, 3.2), 1.1),
        (InverseGaussian(μ = 1.8, ϕ = 1 / 3.2), Dists.InverseGaussian(1.8, 3.2), 1.1),
        (Pareto(3.2, 1.5), Dists.Pareto(3.2, 1.5), 2.4),
        (SkewNormal(0.8, 1.4, -2.2), Dists.SkewNormal(0.8, 1.4, -2.2), 0.5),
        (SkewNormal(μ = 0.8, λ = 1 / 1.4, α = -2.2), Dists.SkewNormal(0.8, 1.4, -2.2), 0.5),
        (Kumaraswamy(2.2, 3.4), Dists.Kumaraswamy(2.2, 3.4), 0.42),
        (Rayleigh(1.7), Dists.Rayleigh(1.7), 1.3),
        (Frechet(3.5, 1.6), Dists.Frechet(3.5, 1.6), 2.2),
        (VonMises(0.4, 2.5), Dists.VonMises(0.4, 2.5), 0.7),
        (Arcsine(-1.0, 3.0), Dists.Arcsine(-1.0, 3.0), 0.6),
        (TriangularDist(-1.0, 3.0), Dists.SymTriangularDist(1.0, 2.0), 0.4),
        (TriangularDist(-1.0, 3.0, 0.2), Dists.TriangularDist(-1.0, 3.0, 0.2), 0.8),
        (GeneralizedNormal(0.5, 1.4, 2.3), Dists.PGeneralizedGaussian(0.5, 1.4, 2.3), 1.1),
    ]
    for (m, dist_ref, x_test) in parity_pairs
        @test logdensityof(m, x_test) ≈ Dists.logpdf(dist_ref, x_test) atol = 1e-11
        if !(m isa Union{LogitNormal,VonMises})
            @test mean(m) ≈ Dists.mean(dist_ref) atol = 1e-11
            @test var(m) ≈ Dists.var(dist_ref) atol = 1e-11
        end
    end

    # Lomax & LogLogistic closed-form density + moments + ChiSq convolution
    @test logdensityof(Lomax(3.5, 2.0), 1.2) ≈ log(3.5 / 2.0) - 4.5 * log1p(1.2 / 2.0)
    @test mean(Lomax(3.5, 2.0)) ≈ 2.0 / 2.5 && var(Lomax(3.5, 2.0)) ≈ 4.0 * 3.5 / (2.5^2 * 1.5)
    @test logdensityof(LogLogistic(3.5, 2.0), 1.4) ≈
          log(3.5 / 2.0) + 2.5 * log(1.4 / 2.0) - 2 * log1p((1.4 / 2.0)^3.5)
    @test mean(LogLogistic(3.5, 2.0)) ≈ 2.0 * (π / 3.5) / sin(π / 3.5)
    @test convolve(ChiSq(3.0), ChiSq(4.5)) == ChiSq(7.5)

    # Transports to Normal() + ForwardDiff logabsdet Jacobian checks across all continuous families
    transport_batch_b = [
        Logistic(0.5, 1.5),
        HalfLogistic(1.5),
        LogNormal(μ = 2.5, ϕ = 0.3),
        LogitNormal(μ_logit = -0.3, σ_logit = 0.8),
        Weibull(2.2, 1.6),
        ChiSq(4.0),
        InvChiSq(5.0),
        Chi(3.5),
        InverseGaussian(1.8, 3.0),
        Pareto(2.8, 1.4),
        Lomax(2.8, 1.6),
        SkewNormal(0.5, 1.3, 1.8),
        Kumaraswamy(2.0, 3.0),
        LogLogistic(3.0, 1.5),
        Rayleigh(1.6),
        Frechet(3.2, 0.5, 1.4),
        Arcsine(-1.0, 3.0),
        TriangularDist(-1.0, 3.0, 0.4),
        GeneralizedNormal(0.4, 1.3, 2.2),
        HalfGeneralizedNormal(2.2, 1.3),
    ]
    for d_tr in transport_batch_b
        test_transport(d_tr, Normal())
        f_tr = transport_to(d_tr, Normal())
        z0 = 0.35
        _, ladj_tr = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_tr, z0)
        @test log(abs(ForwardDiff.derivative(f_tr, z0))) ≈ ladj_tr atol = 1e-6 rtol = 1e-6
    end

    # Extreme numerical & ForwardDiff AD checks:
    # - VonMises at κ = 5000 (no besseli overflow) + ForwardDiff gradient wrt (μ, κ)
    @test isfinite(logdensityof(VonMises(0.2, 5000.0), 0.2))
    g_vm = ForwardDiff.gradient(θ -> logdensityof(VonMises(θ[1], θ[2]), 0.6), [0.2, 3.5])
    @test length(g_vm) == 2 && all(isfinite, g_vm)
    # - SkewNormal in deep negative tail (α * x = -60) under ForwardDiff (no Φ underflow NaN)
    g_sn = ForwardDiff.gradient(
        θ -> logdensityof(SkewNormal(θ[1], θ[2], θ[3]), -5.0),
        [0.0, 1.0, 12.0],
    )
    @test length(g_sn) == 3 && all(isfinite, g_sn)
    # - InverseGaussian smf at large λ / μ = 2000 (no exp(2λ/μ)*Φ NaN)
    @test isfinite(smf(InverseGaussian(0.5, 1000.0), 0.45))
    # - Logistic 2nd derivative at x = 0 (smooth C^∞ without abs(0) kink)
    h0 = ForwardDiff.derivative(
        x -> ForwardDiff.derivative(y -> logdensityof(Logistic(), y), x),
        0.0,
    )
    @test h0 ≈ -0.5

    # Adversarial review regressions across Batch B continuous distributions:
    # 1. GeneralizedNormal transport AD at median z = 0 and parameter AD at x = 0
    f_gn = transport_to(GeneralizedNormal(0.0, 1.0, 2.0), Normal())
    @test ForwardDiff.derivative(f_gn, 0.0) ≈ inv(sqrt(2.0)) rtol = 1e-6
    @test ForwardDiff.derivative(b -> logdensityof(GeneralizedNormal(b), 0.0), 2.0) ≈
          (1 / 2.0) - MeasureTheory.SpecialFunctions.digamma(0.5) * (-0.25)

    # 2. Deep open-unit / boundary variates (no 1e-16 clamping!) on LogitNormal, Kumaraswamy, Arcsine, TriangularDist
    @test logdensityof(LogitNormal(), 1e-20) ≈ Dists.logpdf(Dists.LogitNormal(0.0, 1.0), 1e-20) rtol = 1e-10
    @test ForwardDiff.derivative(x -> logdensityof(LogitNormal(), x), 1e-20) != 0.0
    @test logdensityof(TriangularDist(0.0, 2.0, 1.0), 1e-20) ≈ log(1e-20) rtol = 1e-10
    @test isfinite(logdensityof(Arcsine(-100.0, 1.0), prevfloat(1.0)))
    @test isfinite(logdensityof(Kumaraswamy(1e-6, 2.0), 1.0 - 1e-12))
    @test isfinite(ForwardDiff.derivative(c -> MeasureBase.transport_from_std(MeasureBase.StdUniform, TriangularDist(0.0, 2.0, c), 0.3), 0.8))
    @test isfinite(logdensityof(TriangularDist(0.0, 2.0, 0.0), 0.0))
    @test isfinite(logdensityof(TriangularDist(0.0, 2.0, 2.0), 2.0))

    # 3. Frechet & LogLogistic extreme scale/subnormal safety (no _pos(Inf)==1 or (-Inf)-(-Inf)==NaN)
    @test logdensityof(Frechet(2.0, 1e-2), floatmax(Float64)) < -2000.0
    @test logdensityof(Frechet(2.0, 100.0), nextfloat(0.0)) == -Inf
    @test isfinite(logdensityof(LogLogistic(2.0, 100.0), nextfloat(0.0)))

    # 4. InverseGaussian extreme x/μ, small λ rand positivity, and large λ/μ = 2000 transport + AD
    @test !isnan(logdensityof(InverseGaussian(10.0, 1.0), floatmax(Float64)))
    @test isfinite(logdensityof(InverseGaussian(1e-110, 1.0), 1e-110))
    ig_smallλ = InverseGaussian(3.7, 1e-8)
    @test all(x -> insupportof(ig_smallλ, x), [rand(Xoshiro(i), ig_smallλ) for i in 1:50])
    ig_stiff = InverseGaussian(0.5, 1000.0)
    test_transport(ig_stiff, Normal())
    f_ig_stiff = transport_to(ig_stiff, Normal())
    _, ladj_ig = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_ig_stiff, 0.35)
    @test log(abs(ForwardDiff.derivative(f_ig_stiff, 0.35))) ≈ ladj_ig rtol = 1e-6

    # 5. SkewNormal negative-tail exactness (F(z; 1) === Φ(z)^2 at z = -8; α = 20, z = -0.5 > 0) + 2-arg constructors + Hessian
    @test smf(SkewNormal(1.0), -8.0) ≈ StatsFuns.normcdf(-8.0)^2 rtol = 1e-10
    @test MeasureBase.logsmf(SkewNormal(20.0), -0.5) > -70.0 && smf(SkewNormal(20.0), -0.5) > 0.0
    @test logdensityof(SkewNormal(μ = 1.0, α = 2.0), 0.5) ≈ logdensityof(SkewNormal(1.0, 1.0, 2.0), 0.5)
    @test logdensityof(SkewNormal(σ = 2.0, α = -1.5), 0.5) ≈ logdensityof(SkewNormal(0.0, 2.0, -1.5), 0.5)
    H_sn = ForwardDiff.hessian(θ -> logdensityof(SkewNormal(θ[1], θ[2], θ[3]), -3.0), [0.0, 1.0, 15.0])
    @test all(isfinite, H_sn)
    H_vm = ForwardDiff.hessian(θ -> logdensityof(VonMises(θ[1], θ[2]), 0.5), [0.2, 3.5])
    @test all(isfinite, H_vm)

    # 6. Large-shape variance stability on Chi, Weibull, Frechet, LogLogistic, plus Pareto boundary AD & VonMises Float32/huge-κ rand
    @test std(Chi(1e10)) > 0 && isfinite(std(Chi(1e17)))
    @test std(Weibull(1e8)) > 0 && std(Frechet(1e8)) > 0 && std(LogLogistic(1e8)) > 0
    @test ForwardDiff.derivative(x -> logdensityof(Pareto(2.0, 1.5), x), 1.5) ≈ -3.0 / 1.5
    @test isnan(MeasureBase.transport_from_std(MeasureBase.StdExponential, Weibull(), 0.0))
    vm_f32_draws = [rand(MeasureBase.GenContext{Float32}(Xoshiro(i)), VonMises()) for i in 1:200]
    @test all(x -> x isa Float32 && insupportof(VonMises(), x), vm_f32_draws)
    @test insupportof(VonMises(0.2, 1e18), rand(Xoshiro(1), VonMises(0.2, 1e18)))
    @test MeasureBase.csmf(Logistic(1.2, 0.8), 0.7) ≈ 1 - smf(Logistic(1.2, 0.8), 0.7)
end

@testset "Batch C: Discrete univariate distributions" begin
    # 1. Geometric: matches NegativeBinomial(1, p), supports (μ,) and (logμ,), and omits ambiguous λ
    @test_throws ArgumentError Geometric(λ = 2.0)
    for k in 0:8
        @test logdensityof(Geometric(0.35), k) ≈ logdensityof(NegativeBinomial(1, 0.35), k)
        @test logdensityof(Geometric(logitp = 0.6), k) ≈ logdensityof(Geometric(logμ = 0.6), k)
        @test logdensityof(Geometric(μ = 2.5), k) ≈ logdensityof(NegativeBinomial(r = 1, λ = 2.5), k)
        @test logdensityof(Geometric(probitp = 0.4), k) ≈ logdensityof(Geometric(StatsFuns.normcdf(0.4)), k)
    end
    @test mean(Geometric(0.4)) ≈ 0.4 / 0.6 && var(Geometric(0.4)) ≈ 0.4 / 0.6^2
    @test mean(Geometric(μ = 3.5)) ≈ 3.5 && var(Geometric(μ = 3.5)) ≈ 3.5 * 4.5
    @test mean(Geometric(logμ = log(3.5))) ≈ 3.5 && var(Geometric(logμ = log(3.5))) ≈ 3.5 * 4.5
    @test convolve(Geometric(0.4), Geometric(0.4)) == NegativeBinomial(r = 2, p = 0.4)
    @test convolve(Geometric(μ = 2.5), Geometric(μ = 2.5)) == NegativeBinomial(r = 2, λ = 5.0)
    @test convolve(NegativeBinomial(3, 0.4), Geometric(0.4)) == NegativeBinomial(r = 4, p = 0.4)
    g_geom = ForwardDiff.derivative(m -> logdensityof(Geometric(μ = m), 3), 2.5)
    @test isfinite(g_geom)

    # 2. DiscreteUniform
    du = DiscreteUniform(-2, 4)
    @test all(k -> exp(logdensityof(du, k)) ≈ 1 / 7, -2:4)
    @test logdensityof(du, -3) == -Inf && logdensityof(du, 5) == -Inf && logdensityof(du, 1.5) == -Inf
    @test mean(du) ≈ 1.0 && var(du) ≈ (49 - 1) / 12
    @test logdensityof(DiscreteUniform(5), 3) ≈ -log(5.0)

    # 3. Hypergeometric: (ns, nf, n) and (N, K, n) parity with Distributions.jl
    hg1 = Hypergeometric(7, 9, 6)
    hg2 = Hypergeometric(N = 16, K = 7, n = 6)
    dhg = Dists.Hypergeometric(7, 9, 6)
    for k in 0:6
        @test logdensityof(hg1, k) ≈ Dists.logpdf(dhg, k) atol = 1e-12
        @test logdensityof(hg2, k) ≈ Dists.logpdf(dhg, k) atol = 1e-12
    end
    @test mean(hg1) ≈ Dists.mean(dhg) && var(hg1) ≈ Dists.var(dhg)

    # 4. Skellam: parity with Distributions.jl, large-rate overflow safety, ForwardDiff, convolve
    sk1 = Skellam(3.2, 1.8)
    sk2 = Skellam(logλ1 = log(3.2), logλ2 = log(1.8))
    dsk = Dists.Skellam(3.2, 1.8)
    for k in -6:8
        @test logdensityof(sk1, k) ≈ Dists.logpdf(dsk, k) atol = 1e-11
        @test logdensityof(sk2, k) ≈ Dists.logpdf(dsk, k) atol = 1e-11
    end
    @test mean(sk1) ≈ 1.4 && var(sk1) ≈ 5.0
    @test convolve(Skellam(2.0, 1.0), Skellam(3.0, 4.0)) == Skellam(5.0, 5.0)
    # Large λ1 = λ2 = 10^5 does not overflow besseli!
    @test isfinite(logdensityof(Skellam(1e5, 1e5), 0))
    g_sk = ForwardDiff.gradient(θ -> logdensityof(Skellam(θ[1], θ[2]), -2), [3.2, 1.8])
    @test length(g_sk) == 2 && all(isfinite, g_sk)

    # 5. DiscreteLaplace: sums to 1 over Z, matches moments, ForwardDiff AD
    dl = DiscreteLaplace(2, 1.8)
    @test sum(exp(logdensityof(dl, k)) for k in -200:200) ≈ 1.0 atol = 1e-12
    @test mean(dl) ≈ 2.0
    emp_var = sum((k - 2.0)^2 * exp(logdensityof(dl, k)) for k in -200:200)
    @test var(dl) ≈ emp_var atol = 1e-10
    @test logdensityof(DiscreteLaplace(2, 1.8), 5) ≈ logdensityof(DiscreteLaplace(μ = 2, λ = 1 / 1.8), 5)
    @test logdensityof(DiscreteLaplace(2, 1.8), 5) ≈ logdensityof(DiscreteLaplace(μ = 2, p = exp(-1 / 1.8)), 5)
    g_dl = ForwardDiff.derivative(s -> logdensityof(DiscreteLaplace(s), -3), 1.8)
    @test isfinite(g_dl)

    # 6. Adversarial review regressions across all 5 Batch C distributions
    # - DiscreteLaplace: small-q invsmf no hang, upper-tail 3-arg invsmf negative Δq, 3-arg smf, boundary p=0 / σ=0 / λ=Inf
    dl0 = DiscreteLaplace()
    @test invsmf(dl0, 1e-16) isa Int && smf(dl0, invsmf(dl0, 1e-16)) >= 1e-16
    @test smf(dl0, 45, 46) > 0.0
    @test invsmf(dl0, 45, -1e-21) <= 45 && isfinite(invsmf(dl0, 45, -1e-21))
    @test invsmf(dl0, 1e20, 0.0) == typemax(Int)
    @test logdensityof(DiscreteLaplace(μ = 2, p = 0.0), 2) == 0.0
    @test logdensityof(DiscreteLaplace(μ = 2, p = 0.0), 3) == -Inf
    @test logdensityof(DiscreteLaplace(μ = 2, σ = 0.0), 2) == 0.0
    @test logdensityof(DiscreteLaplace(μ = 2, λ = Inf), 2) == 0.0
    @test ForwardDiff.derivative(p -> logdensityof(DiscreteLaplace(p = p), 0), 0.0) ≈ -2.0
    @test ForwardDiff.derivative(p -> var(DiscreteLaplace(p = p)), 0.0) ≈ 2.0
    @test !insupportof(DiscreteLaplace(p = -0.5), 0) && logdensityof(DiscreteLaplace(p = -0.5), 0) == -Inf
    @test !insupportof(DiscreteLaplace(p = 1.0), 0) && logdensityof(DiscreteLaplace(p = 1.0), 0) == -Inf
    @test_throws ArgumentError DiscreteLaplace(true, 1.5)
    @test_throws DomainError rand(DiscreteLaplace(p = -0.2))

    # - Geometric: 3-arg invsmf negative Δq, a = ±Inf, extreme upper tail q = 1 - 2*eps(), large y & large μ, link saturation convolve
    g05 = Geometric(0.5)
    @test invsmf(g05, 5, smf(g05, 5, 3)) == 3
    @test invsmf(g05, Inf, 1.0) == Inf
    @test invsmf(g05, Inf, -0.25) == 1
    @test invsmf(Geometric(0.0), -1, 1.5) == Inf
    @test smf(Geometric(0.99), invsmf(Geometric(0.99), 1 - 2 * eps(Float64))) >= 1 - 2 * eps(Float64)
    @test smf(Geometric(0.99), invsmf(Geometric(0.99), 1 - 2 * eps(Float64)) - 1) < 1 - 2 * eps(Float64)
    @test invsmf(g05, 50, smf(g05, 50, 55)) == 55
    @test !isnan(logdensityof(Geometric(μ = 3.0), floatmax(Float64)))
    @test logdensityof(Geometric(μ = 1e16), 100) ≈ logdensityof(NegativeBinomial(r = 1, λ = 1e16), 100) rtol = 1e-10
    @test !insupportof(Geometric(-0.5), 0) && !insupportof(Geometric(1.0), 0) && !insupportof(Geometric(0.5), true)
    @test_throws DomainError rand(Geometric(-0.5))
    @test convolve(Geometric(probitp = 9.0), Geometric(probitp = 12.0)) isa Convolution
    @test convolve(Geometric(probitp = -40.0), Geometric(probitp = -50.0)) isa Convolution

    # - Skellam: large float / typemin(Int), λ == 0 ForwardDiff gradient, Float32 @inferred, logλ = -800, |k| = 300 Olver asymptotic, nested Dual Hessian
    @test isfinite(logdensityof(sk1, 1e20)) && logdensityof(sk1, 1e20) < -1e21
    @test isfinite(logdensityof(sk1, typemin(Int))) && logdensityof(sk1, typemin(Int)) < -1e19
    @test logdensityof(sk1, floatmax(Float64)) == -Inf
    @test testvalue(Skellam(1e20, 1.0)) == (Int(1) << (8 * sizeof(Int) - 4))
    g_sk_zero = ForwardDiff.gradient(θ -> logdensityof(Skellam(θ[1], θ[2]), 0), [3.0, 0.0])
    @test g_sk_zero ≈ [-1.0, 2.0]
    @test ForwardDiff.derivative(λ -> logdensityof(Skellam(λ, 0.0), 0), 0.0) ≈ -1.0
    @test @inferred(MeasureBase.logdensity_def(Skellam(3.0f0, 2.0f0), 1)) isa Float32
    @test @inferred(logdensityof(Skellam(3.0f0, 2.0f0), 1.0f0)) isa Float32
    @test logdensityof(Skellam(logλ1 = -800.0, logλ2 = -800.0), 1) ≈ -800.0
    @test isfinite(logdensityof(sk1, 300))
    g_sk_300 = ForwardDiff.gradient(θ -> logdensityof(Skellam(θ[1], θ[2]), 300), [3.2, 1.8])
    @test all(isfinite, g_sk_300)
    H_sk = ForwardDiff.hessian(θ -> logdensityof(Skellam(θ[1], θ[2]), 2), [3.2, 1.8])
    @test size(H_sk) == (2, 2) && all(isfinite, H_sk)
    sk_conv_log = convolve(Skellam(logλ1 = -800.0, logλ2 = -800.0), Skellam(logλ1 = -800.0, logλ2 = -800.0))
    @test sk_conv_log isa Skellam{(:logλ1, :logλ2)} && isfinite(logdensityof(sk_conv_log, 1))
    @test !insupportof(Skellam(-1.0, 2.0), 0) && logdensityof(Skellam(-1.0, 2.0), 0) == -Inf

    # - DiscreteUniform & Hypergeometric edge cases
    @test DiscreteUniform(5) == DiscreteUniform(b = 5)
    @test_throws ArgumentError DiscreteUniform(true)
    @test !insupportof(DiscreteUniform(1.5, 4.5), 2)
    du_big = DiscreteUniform(1, 10^16)
    @test invsmf(du_big, 10, smf(du_big, 10, 15)) == 15
    hg_zero = Hypergeometric(0, 0, 0)
    @test rand(hg_zero) == 0 && invsmf(hg_zero, 0.5) == 0 && mean(hg_zero) == 0.0
    @test MeasureBase.logdensity_def(hg1, nothing) isa Float64
    hg_tail = Hypergeometric(100, 100, 50)
    @test invsmf(hg_tail, 48, 0.0) == 48
    @test smf(hg_tail, 47, 48) > 0.0
    @test mean(Hypergeometric(10^10, 10^10, 10^10)) ≈ 5e9
end

@testset "Batch D: Multivariate and matrix-variate distributions" begin
    # 1. MvStudentT: parity with Distributions.MvTDist (spherical, NOT independent StudentT^k!),
    # all 9 parameterizations, batching, moments, subspace embeddings, and Rosenblatt transport
    μ2 = [0.6, -1.1]
    L2 = LowerTriangular([2.0 0.0; -0.5 1.4])
    Σ2_mat = Matrix(L2 * L2')
    Σ2_chol = cholesky(Symmetric(Σ2_mat))
    Λ2_chol = cholesky(Symmetric(inv(Σ2_mat)))
    U2_prec = MeasureTheory.getU(Λ2_chol)

    d_mvt_ref = Dists.MvTDist(4.5, μ2, Σ2_mat)
    mvt_variants = [
        MvStudentT(4.5, μ2, L2),
        MvStudentT(ν = 4.5, μ = μ2, λ = U2_prec),
        MvStudentT(4.5, μ2, Σ2_chol),
        MvStudentT(ν = 4.5, μ = μ2, Λ = Λ2_chol),
    ]
    y2 = [1.3, -0.4]
    Y2_batch = [1.3 0.2 -0.8; -0.4 1.1 0.5]
    for mvt in mvt_variants
        @test logdensityof(mvt, y2) ≈ Dists.logpdf(d_mvt_ref, y2) atol = 1e-11
        @test logdensities(mvt, Y2_batch) ≈ [Dists.logpdf(d_mvt_ref, Y2_batch[:, j]) for j in 1:3] atol = 1e-11
        @test mean(mvt) ≈ μ2
        @test cov(mvt) ≈ (4.5 / 2.5) .* Σ2_mat
        @test var(mvt) ≈ diag(cov(mvt))
        test_transport(mvt, Normal()^2)
        f_mvt = transport_to(mvt, MeasureBase.StdLogistic()^2)
        l0 = [0.3, -0.5]
        _, ladj_mvt = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_mvt, l0)
        J_mvt = ForwardDiff.jacobian(f_mvt, l0)
        @test first(logabsdet(J_mvt)) ≈ ladj_mvt atol = 1e-6 rtol = 1e-6
    end
    # Confirm spherical MvStudentT != product of independent StudentT
    @test abs(logdensityof(MvStudentT(3.0, zeros(2)), [1.2, -1.5]) - logdensityof(StudentT(3.0)^2, [1.2, -1.5])) > 1e-2
    @test all(isnan, mean(MvStudentT(1.0, μ2, L2)))
    @test all(isinf, cov(MvStudentT(2.0, μ2, L2)))
    # Tall subspace MvStudentT transport & masking
    mvt_sub = MvStudentT(ν = 4.0, μ = [1.0, 2.0, 0.5], σ = [1.0 0.0; 0.0 1.5; 0.5 -1.0])
    test_transport(mvt_sub, Normal()^2)
    g_mvt = ForwardDiff.gradient(
        θ -> logdensityof(MvStudentT(θ[1], [θ[2], θ[3]], L2), y2),
        [4.5, 0.6, -1.1],
    )
    @test length(g_mvt) == 3 && all(isfinite, g_mvt)

    # 2. DirichletMultinomial: parity with Distributions.DirichletMultinomial, (n, μ, ν), Fill cov, batching, AD
    α_dm = [2.0, 3.0, 5.0]
    dm1 = DirichletMultinomial(8, α_dm)
    dm2 = DirichletMultinomial(n = 8, μ = [0.2, 0.3, 0.5], ν = 10.0)
    ddm = Dists.DirichletMultinomial(8, α_dm)
    x_dm = [2, 2, 4]
    @test logdensityof(dm1, x_dm) ≈ Dists.logpdf(ddm, x_dm) atol = 1e-11
    @test logdensityof(dm2, x_dm) ≈ Dists.logpdf(ddm, x_dm) atol = 1e-11
    @test mean(dm1) ≈ Dists.mean(ddm) && var(dm1) ≈ Dists.var(ddm) && cov(dm1) ≈ Dists.cov(ddm)
    # Symmetric Fill cov works without setindex! mutation error
    dm_sym = DirichletMultinomial(6, 3, 2.0)
    @test size(cov(dm_sym)) == (3, 3) && isapprox(cov(dm_sym), cov(DirichletMultinomial(6, fill(2.0, 3))))
    X_dm = [2 1 3; 2 3 9; 4 4 0]
    @test logdensities(dm1, X_dm) ≈ [Dists.logpdf(ddm, X_dm[:, 1]), Dists.logpdf(ddm, X_dm[:, 2]), -Inf]
    g_dm = ForwardDiff.gradient(a -> logdensityof(DirichletMultinomial(8, a), x_dm), α_dm)
    @test length(g_dm) == 3 && all(isfinite, g_dm)

    # 3. Wishart, InverseWishart, and PSDMatrix transform: parity with Distributions.jl, logdensity_rel, Bartlett transport, AD
    S2 = [2.5 0.6; 0.6 1.8]
    C2 = cholesky(Symmetric(S2))
    LS2 = MeasureTheory.getL(C2)
    U_invS2 = MeasureTheory.getU(cholesky(Symmetric(inv(S2))))
    X_spd = [3.2 0.7; 0.7 2.4]

    dw_ref = Dists.Wishart(5.5, S2)
    for w in (Wishart(5.5, S2), Wishart(5.5, C2), Wishart(ν = 5.5, σ = LS2), Wishart(ν = 5.5, λ = U_invS2))
        @test logdensityof(w, X_spd) ≈ Dists.logpdf(dw_ref, X_spd) atol = 1e-11
        @test mean(w) ≈ Dists.mean(dw_ref)
        @test var(w) ≈ Dists.var(dw_ref)
        @test logdensityof(w, [1.0 2.0; 2.0 1.0]) == -Inf # not PD
        @test logdensityof(w, [2.0 0.5; 0.1 2.0]) == -Inf # not symmetric
    end

    diw_ref = Dists.InverseWishart(6.5, S2)
    for iw in (InverseWishart(6.5, S2), InverseWishart(6.5, C2), InverseWishart(ν = 6.5, σ = LS2), InverseWishart(df = 6.5, Ψ = S2))
        @test logdensityof(iw, X_spd) ≈ Dists.logpdf(diw_ref, X_spd) atol = 1e-11
        @test mean(iw) ≈ Dists.mean(diw_ref)
        @test var(iw) ≈ Dists.var(diw_ref)
    end

    # Shared _SPDMatricesTag root enables direct Radon-Nikodym logdensity_rel between Wishart and InverseWishart
    w_a = Wishart(5.5, S2)
    iw_a = InverseWishart(6.5, S2)
    @test MeasureBase.logdensity_rel(w_a, iw_a, X_spd) ≈ logdensityof(w_a, X_spd) - logdensityof(iw_a, X_spd)

    # PSDMatrix TransformVariables bijection + logjac matches ForwardDiff Jacobian on vech(X)
    t_psd = as(w_a)
    z_psd = [0.3, -0.4, 0.2]
    X_tr, lj_psd = TV.transform_and_logjac(t_psd, z_psd)
    @test TV.inverse(t_psd, X_tr) ≈ z_psd
    vech2(M) = [M[1, 1], M[2, 1], M[2, 2]]
    J_psd = ForwardDiff.jacobian(z -> vech2(TV.transform(t_psd, z)), z_psd)
    @test first(logabsdet(J_psd)) ≈ lj_psd atol = 1e-8

    # Bartlett StdLogistic transport + vech Jacobian check for BOTH Wishart and InverseWishart
    for mat_d in (w_a, iw_a)
        f_mat = transport_to(mat_d, MeasureBase.StdLogistic()^3)
        f_mat_inv = MeasureBase.InverseFunctions.inverse(f_mat)
        l_mat = [0.25, -0.35, 0.45]
        M_out, ladj_mat = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_mat, l_mat)
        @test f_mat_inv(M_out) ≈ l_mat atol = 1e-8
        J_mat = ForwardDiff.jacobian(l -> vech2(f_mat(l)), l_mat)
        @test first(logabsdet(J_mat)) ≈ ladj_mat atol = 1e-6 rtol = 1e-6
        _, ladj_inv_mat = MeasureBase.ChangesOfVariables.with_logabsdet_jacobian(f_mat_inv, M_out)
        @test ladj_mat ≈ -ladj_inv_mat atol = 1e-6
        # Measure preservation: logdensityof(StdLogistic^3, l) == logdensityof(mat_d, M_out) + ladj_mat
        @test logdensityof(MeasureBase.StdLogistic()^3, l_mat) ≈ logdensityof(mat_d, M_out) + ladj_mat atol = 1e-8
    end

    # ForwardDiff through Wishart & InverseWishart logdensity wrt ν and Cholesky factor σ
    g_w_nu = ForwardDiff.derivative(nu -> logdensityof(Wishart(ν = nu, σ = LS2), X_spd), 5.5)
    g_iw_nu = ForwardDiff.derivative(nu -> logdensityof(InverseWishart(ν = nu, σ = LS2), X_spd), 6.5)
    @test isfinite(g_w_nu) && isfinite(g_iw_nu)

    # 4. Adversarial review regressions across Batch D
    # - PSDMatrix <: TV.VectorTransform, Cholesky inverse, and AdaptRootMeasure pushfwd/pullbck
    @test t_psd isa TV.VectorTransform
    @test TV.inverse(t_psd, C2) ≈ TV.inverse(t_psd, S2)
    pb_w = MeasureBase.pullbck(MeasureTheory.tvtransform(t_psd), w_a)
    @test MeasureBase.rootmeasure(pb_w) == MeasureBase.LebesgueBase()^3
    @test logdensityof(pb_w, z_psd) ≈ logdensityof(w_a, X_tr) + lj_psd
    pf_psd = MeasureBase.pushfwd(MeasureTheory.tvtransform(t_psd), Normal()^3)
    @test isfinite(MeasureBase.logdensity_rel(pf_psd, w_a, X_spd))

    # - Negative-diagonal σ in Wishart Bartlett transport round-trip & uplo == 'L' Cholesky
    LS2_neg = LowerTriangular([-LS2[1, 1] 0.0; -LS2[2, 1] LS2[2, 2]])
    w_negσ = Wishart(ν = 5.5, σ = LS2_neg)
    f_negσ = transport_to(w_negσ, MeasureBase.StdLogistic()^3)
    @test MeasureBase.InverseFunctions.inverse(f_negσ)(f_negσ([0.2, -0.3, 0.4])) ≈ [0.2, -0.3, 0.4] atol = 1e-8
    C2_L = Cholesky(Matrix(LS2), 'L', 0)
    @test logdensityof(Wishart(5.5, C2_L), X_spd) ≈ logdensityof(w_a, X_spd)
    @test logdensityof(InverseWishart(6.5, C2_L), X_spd) ≈ logdensityof(iw_a, X_spd)
    Σ2_L = Cholesky(Matrix(L2), 'L', 0)
    @test logdensityof(MvStudentT(4.5, μ2, Σ2_L), y2) ≈ logdensityof(MvStudentT(4.5, μ2, Σ2_chol), y2)

    # - Isotropic & dense-matrix Σ MvStudentT, batched transports, std(), and constrained ν > p - 1 in asparams
    @test logdensityof(MvStudentT(4.5, μ2, 2.0), y2) ≈ Dists.logpdf(Dists.MvTDist(4.5, μ2, 4.0 * Matrix(1.0I, 2, 2)), y2)
    @test logdensityof(MvStudentT(ν = 4.5, μ = μ2, Σ = Σ2_mat), y2) ≈ Dists.logpdf(d_mvt_ref, y2)
    Z_mvt_b = MeasureBase.batched_transport_to_std(MeasureBase.StdNormal, MvStudentT(4.5, μ2, L2), Y2_batch)
    @test MeasureBase.batched_transport_from_std(MeasureBase.StdNormal, MvStudentT(4.5, μ2, L2), Z_mvt_b) ≈ Y2_batch
    @test std(dm1) ≈ sqrt.(var(dm1))
    @test std(w_a) ≈ sqrt.(var(w_a)) && std(iw_a) ≈ sqrt.(var(iw_a))
    tp_w3 = asparams(Wishart(5.0, Matrix(1.0I, 3, 3)))
    @test TV.transform(tp_w3, fill(-10.0, TV.dimension(tp_w3))).ν > 2.0

    # - Invalid parameter guards, small skew-asymmetric & complex matrix rejection, and 3D flat batch logdensities
    @test !insupportof(w_a, [1e-18 0.5e-18; -0.5e-18 1e-18])
    @test !insupportof(w_a, [1.0 0.5im; -0.5im 1.0])
    @test !insupportof(MvStudentT(-1.5, zeros(2)), zeros(2)) && logdensityof(MvStudentT(-1.5, zeros(2)), zeros(2)) == -Inf
    @test !insupportof(Wishart(ν = 5.0, σ = zeros(2, 2)), X_spd) && logdensityof(Wishart(ν = 5.0, σ = zeros(2, 2)), X_spd) == -Inf
    @test !insupportof(DirichletMultinomial(-2, [1.0, 2.0]), [0, 0]) && logdensityof(DirichletMultinomial(-2, [1.0, 2.0]), [0, 0]) == -Inf
    @test rand(DirichletMultinomial(0, Float64[])) == Int[]
    X3_spd = cat(X_spd, S2; dims = 3)
    @test logdensities(w_a, X3_spd) ≈ [logdensityof(w_a, X_spd), logdensityof(w_a, S2)]
end

include("supposition.jl")
include("nonparametrics.jl")
include("symbolic/ir_tests.jl")
include("symbolic/slices_tests.jl")
include("symbolic/reductions_tests.jl")
include("symbolic/measure_staging_tests.jl")
include("symbolic/staged_runner_tests.jl")
include("regressions.jl")
include("properties.jl")

@testset "v0.20 extension decoupling and review regression suite" begin
    # 1. Standalone subprocess verification: core MeasureTheory loads zero weakdeps
    pkg_root = pkgdir(MeasureTheory)
    bare_script = """
    using MeasureTheory, LinearAlgebra, Random
    loaded = Set(Symbol(k.name) for k in keys(Base.loaded_modules))
    for forbidden in (:Distributions, :TransformVariables, :ForwardDiff, :InfiniteArrays, :MLStyle, :PositiveFactorizations)
        @assert !(forbidden in loaded) "Unexpected loaded package: \$forbidden"
    end
    rng = Xoshiro(123)
    for d in (
        Normal(1.0, 2.0),
        Gamma(2.5, 1.3),
        InverseGamma(3.0, 2.0),
        Beta(2.2, 3.4),
        BetaPrime(2.0, 3.0),
        StudentT(4.0, 1.0, 2.0),
        Dirichlet([1.5, 2.5, 3.0]),
        LKJCholesky(3, 2.0),
        Wishart(5.0, Matrix(1.0I, 2, 2)),
        InverseWishart(5.0, Matrix(1.0I, 2, 2)),
        MvStudentT(4.5, zeros(2)),
        Sorted(Normal(), 4),
        OrderStatistic(Normal(), 5, 2),
        Poisson(4.5),
        Binomial(20, 0.3),
        NegativeBinomial(4.0, 0.35),
        Hypergeometric(8, 12, 7),
    )
        x = rand(rng, d)
        @assert insupportof(d, x)
        @assert isfinite(logdensityof(d, x))
    end
    f_tr = MeasureBase.transport_to(Gamma(2.5, 1.3), Normal())
    @assert isfinite(f_tr(0.4))
    """
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(pkg_root) -e $(bare_script)`
    @test success(cmd)

    # 2. Categorical(p) auto-normalization across scalar, batch, and CategoricalSuffStat
    c_unnorm = Categorical([2.0, 3.0])
    @test logdensityof(c_unnorm, 1) ≈ log(0.4)
    @test logdensityof(c_unnorm, 2) ≈ log(0.6)
    @test logdensities(c_unnorm, [1, 2, 0]) ≈ [log(0.4), log(0.6), -Inf]
    s_unnorm = suffstat(iid(c_unnorm), [1, 2, 2])
    @test logdensityof(iid(c_unnorm), [1, 2, 2]) ≈ log(0.4) + 2 * log(0.6)
    @test logdensityof(iid(c_unnorm), s_unnorm) ≈ log(0.4) + 2 * log(0.6)
    @test !insupportof(Categorical([-1.0, 2.0]), 2)
    @test logdensityof(Categorical([-1.0, 2.0]), 2) == -Inf

    # 3. Pareto & 3-arg Frechet `as` transforms
    for d_tr in (Pareto(2.5, 1.5), Frechet(3.0, -1.2, 0.8))
        tr = as(d_tr)
        y_tr = TV.transform(tr, 0.3)
        @test insupportof(d_tr, y_tr)
        @test TV.inverse(tr, y_tr) ≈ 0.3
    end

    # 4. Joint parameter + variate AD (no nested same-tag Dual NaN or MethodError)
    H_gn = ForwardDiff.hessian(v -> logdensityof(GeneralizedNormal(0.0, 1.0, v[1]), v[2]), [2.0, 0.0])
    @test all(isfinite, H_gn)
    g_smf = ForwardDiff.gradient(v -> smf(Normal(v[1], 1.5), v[2]), [0.5, 1.2])
    @test all(isfinite, g_smf)

    # 5. Zero-partial Dual(0.0, 0.0) in mixture weights & nonneg rate scaling
    d_zi_dual = ForwardDiff.derivative(θ -> logdensityof(zero_inflate(Normal(0.0, 1.0), θ * 0.0), 1.5), 1.0)
    @test iszero(d_zi_dual)
    d_exp_dual = ForwardDiff.derivative(θ -> logdensityof(Exponential(logλ = θ * 0.0), 0.0), 1.0)
    @test iszero(d_exp_dual)

    # 6. Deep-tail censoring preserves finite logcsmf/logsmf without 1 - smf == 0 underflow
    c_deep = censor(Normal(0.0, 1.0), -20.0, 20.0)
    @test isfinite(logdensityof(c_deep, 20.0))
    @test logdensityof(c_deep, 20.0) ≈ MeasureBase.logcsmf(Normal(0.0, 1.0), 20.0)
    @test logdensityof(c_deep, -20.0) ≈ MeasureBase.logsmf(Normal(0.0, 1.0), -20.0)

    # 7. Bernoulli NaN smf/invsmf, non-unit-norm LKJCholesky rejection, discrete Sorted testvalue
    @test isnan(smf(Bernoulli(0.3), NaN))
    @test isnan(invsmf(Bernoulli(0.3), NaN))
    bad_U = Cholesky([1.0 0.5; 0.0 2.0], 'U', 0)
    @test !insupportof(LKJCholesky(2, 1.5), bad_U)
    @test logdensityof(LKJCholesky(2, 1.5), bad_U) == -Inf
    for s_disc in (Sorted(Poisson(3.0), 4), Sorted(Dirac(2.0), 3))
        tv_disc = testvalue(s_disc)
        @test insupportof(s_disc, tv_disc)
        @test isfinite(logdensityof(s_disc, tv_disc))
    end

    # 8. Nonparametrics & SuffStat regressions
    d_dual = ForwardDiff.derivative(t -> insert(NormalSuffStat(), t).x̄, 2.5)
    @test d_dual ≈ 1.0
    s_two = insert(insert(NormalSuffStat(), 1.0), 3.0)
    d_del = ForwardDiff.derivative(t -> delete(insert(s_two, t), 1.0).x̄, 5.0)
    @test d_del ≈ 0.5

    cv_reg = CountVector([2, 0, 3])
    @test cv_reg[[1, 5]] == [2, 0]
    @test isconsistent(cv_reg) && num_nonzeros(cv_reg) == 2
    ensure_samples!(cv_reg, 6)
    @test isconsistent(cv_reg) && num_nonzeros(cv_reg) == 2

    rng32 = Xoshiro(99)
    s_sb32 = rand(rng32, Float32, iid(StickBreaking(1.5)))
    @test s_sb32[2] isa StickSequence{Float32}
    s_dp32 = rand(rng32, Float32, iid(DirichletProcess(1.5, Normal())))
    @test s_dp32[2] isa AtomicMeasure{Float32}

    sb_long = StickBreaking(1.5)
    seq_long = rand(Xoshiro(7), sb_long)
    w55 = seq_long[1:55]
    @test insupportof(sb_long, w55)
    @test isfinite(logdensityof(sb_long, w55))

    pred_big = StickBreaking(1e17) ▷ StickBreakingDiscrete
    @test logdensityof(pred_big, 100_000_002) < logdensityof(pred_big, 2)
    @test isapprox(logdensityof(pred_big, 100_000_002) - logdensityof(pred_big, 2), -1e-9; rtol = 1e-5)
    @test rand(Xoshiro(5), StickBreaking(1e22) ▷ StickBreakingDiscrete) ≥ 1

    sbd_smf = Categorical(rand(Xoshiro(19), StickBreaking(3.0)))
    test_smf(sbd_smf)
    k_top = invsmf(sbd_smf, 1.0)
    _ = smf(sbd_smf, k_top + 50)
    @test invsmf(sbd_smf, 1.0) == k_top

    asgn_b = Assignment(3)
    @test_throws BoundsError asgn_b[0]
    @test_throws BoundsError asgn_b[4]

    # Out-of-support IID safety (no exceptions on logdensityof or unsafe_logdensityof)
    for (m_iid, bad_vec) in (
        (iid(Beta(α = 2.0)), [-0.5, 0.5]),
        (iid(Normal()), [Inf, 1.0]),
        (iid(Categorical([0.3, 0.7])), [0, 1]),
        (iid(sbd_smf), [0, 1]),
        (iid(StickBreaking(2.0) ▷ Categorical), [0, 1]),
    )
        @test !insupportof(m_iid, bad_vec)
        @test logdensityof(m_iid, bad_vec) == -Inf
        @test MeasureBase.unsafe_logdensityof(m_iid, bad_vec) isa Real
    end

    # Widened Dirichlet & BetaPrime conjugate conditioning
    cs_w = suffstat(iid(Categorical(3)), [1, 2, 1])
    @test (Dirichlet(3, 1.0) | cs_w).α == [3.0, 2.0, 1.0]
    ps_w = suffstat(iid(StickBreaking(2.0) ▷ StickBreakingDiscrete), [1, 3])
    @test (BetaPrime(μ = 2.0, ν = 3.0) | ps_w) == BetaPrime(8.0, 6.0)
end
