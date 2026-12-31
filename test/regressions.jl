# Bugs found while reviewing v0.20. Expected values come from other packages, sums or integrals.

import Distributions as Dists
import TransformVariables as TV

midpoint_integral(f, a, b, n) = sum(f, range(a + (b - a) / 2n; step = (b - a) / n, length = n)) * (b - a) / n

@testset "Regressions" begin
    @testset "OrderStatistic of a discrete measure has correct derivatives" begin
        # P(max of n draws is 1) = 1 - (1 - p)^n
        maximum_is_1(p, n) = logdensityof(OrderStatistic(Bernoulli(p), n, n), 1)
        for n in (3, 40, 1000), p in (0.001, 0.01, 0.5)
            q = big(p)
            @test maximum_is_1(p, n) ≈ Float64(log1p(-(1 - q)^n)) rtol = 1e-8 atol = 1e-15
            d = ForwardDiff.Dual(p, 1.0)
            @test ForwardDiff.value(maximum_is_1(d, n)) ≈ maximum_is_1(p, n) rtol = 1e-8 atol = 1e-15
            @test ForwardDiff.derivative(p -> maximum_is_1(p, n), p) ≈
                  Float64(n * (1 - q)^(n - 1) / (1 - (1 - q)^n)) rtol = 1e-7
        end
        @test ForwardDiff.derivative(p -> maximum_is_1(p, 1000), 0.5) ≈ 1000 * exp2(-999)

        # P(X₍ᵣ₎ = k) = P(at least r of n draws are ≤ k) - P(at least r of n draws are < k)
        function exact(λ, n, r, k)
            F(j) = sum(i -> exp(-λ) * λ^i / factorial(big(i)), 0:j; init = zero(λ))
            atleast(F) = sum(i -> binomial(big(n), i) * F^i * (1 - F)^(n - i), r:n)
            log(atleast(F(k)) - atleast(F(k - 1)))
        end
        setprecision(BigFloat, 2048) do
            for (n, r, k) in ((40, 7, 2), (200, 100, 4), (200, 100, 3), (200, 1, 0), (200, 200, 9), (200, 100, 8))
                f(λ) = logdensityof(OrderStatistic(Poisson(λ), n, r), k)
                λ, h = big(3.5), big(1e-30)
                @test f(3.5) ≈ Float64(exact(λ, n, r, k)) rtol = 1e-8
                @test ForwardDiff.value(f(ForwardDiff.Dual(3.5, 1.0))) ≈ f(3.5) rtol = 1e-8
                @test ForwardDiff.derivative(f, 3.5) ≈
                      Float64((exact(λ + h, n, r, k) - exact(λ - h, n, r, k)) / 2h) rtol = 1e-6
                second = (exact(λ + h, n, r, k) - 2exact(λ, n, r, k) + exact(λ - h, n, r, k)) / h^2
                @test ForwardDiff.derivative(λ -> ForwardDiff.derivative(f, λ), 3.5) ≈ Float64(second) rtol = 1e-5
            end
        end
    end

    @testset "pushfwd isn't mbind" begin
        # The image of a prior under a kernel is a measure on measures
        for (k, prior) in (
            (Categorical, Dirichlet([2.0, 1.0])),
            (Normal, NormalInvChiSq(0.0, 1.0, 1.0, 2.0)),
            (Categorical, StickBreaking(2.0)),
            (StickBreakingDiscrete, StickBreaking(2.0)),
        )
            @test pushfwd(k, prior) isa MeasureBase.PushforwardMeasure
        end
        @test rand(Xoshiro(1), pushfwd(Categorical, Dirichlet([2.0, 1.0]))) isa Categorical
        @test rand(Xoshiro(1), pushfwd(Normal, NormalInvChiSq(0.0, 1.0, 1.0, 2.0))) isa Normal
        for k in (StickBreakingDiscrete, Categorical)
            @test rand(Xoshiro(1), pushfwd(k, StickBreaking(2.0))) isa StickBreakingDiscrete
        end
        @test rand(Xoshiro(1), Dirichlet([2.0, 1.0]) ▷ Categorical) isa Integer
    end

    @testset "Lazy Gaussian processes have the distribution of their projections" begin
        for (kern, jitter) in (((x, y) -> 0.0, 1.0), ((x, y) -> exp(-(x - y)^2), 0.5))
            gp = InfiniteGaussianProcess(zero, kern; jitter)
            rng, ts = Xoshiro(1), [0.0, 0.7, 2.0]
            draws = reduce(hcat, [rand(rng, gp)[ts] for _ in 1:20_000])
            Σ = [kern(s, t) + (s == t) * jitter for s in ts, t in ts]
            @test draws * draws' / size(draws, 2) ≈ Σ atol = 0.06
        end
    end

    @testset "State-dependent kernels" begin
        b = Bernoulli(0.5)
        unnormalized(x) = x == 1 ? b : weightedmeasure(log(2.0), b)
        mc = MarkovChain(b, unnormalized, 2)
        @test sum(densityof(mc, [i, j]) for i in 0:1, j in 0:1) ≈ 1.5
        @test massof(mc) isa MeasureBase.AbstractUnknownMass
        ar = Autoregressive(xs -> unnormalized(last(xs)), [1], 2)
        @test massof(ar) isa MeasureBase.AbstractUnknownMass

        # Known if the types show that it's the same for every state
        @test massof(MarkovChain(b, x -> Bernoulli((1 + x) / 3), 4)) == 1
        @test massof(MarkovChain(Normal(), x -> x > 0 ? Normal(x, 1.0) : StudentT(3.0), 4)) == 1
        @test massof(MarkovChain(Lebesgue(), x -> Normal(x, 1.0), 4)) == Inf
        @test rootmeasure(MarkovChain(Normal(), x -> Normal(x, 1.0), 4)) == MeasureBase.LebesgueBase()^4
        @test rootmeasure(MarkovChain(b, x -> Bernoulli((1 + x) / 3), 4)) == MeasureBase.CountingBase()^4
        @test rootmeasure(Autoregressive(xs -> Normal(sum(xs), 1.0), [0.0], 4)) == MeasureBase.LebesgueBase()^4

        # The reference measure changes with the state
        sticky(x) = x ≥ 0 ? Normal() : Dirac(0.0)
        chains = (MarkovChain(Normal(), sticky, 2), Autoregressive(xs -> length(xs) == 1 ? Normal() : sticky(last(xs)), [0.0], 2))
        for mc in chains
            @test rootmeasure(mc) != MeasureBase.LebesgueBase()^2
            @test logdensity_rel(mc, Lebesgue()^2, [-1.0, 0.0]) == Inf
            @test logdensity_rel(mc, Lebesgue()^2, [1.0, 0.5]) ≈ logdensityof(Normal()^2, [1.0, 0.5])
            @test logdensityof(mc, [-1.0, 0.0]) ≈ logdensityof(Normal(), -1.0)
            @test MeasureBase.unsafe_logdensityof(mc, [-1.0, 0.0]) ≈ logdensityof(Normal(), -1.0)
        end
    end

    @testset "Transforms of trajectories follow the support" begin
        shifted(x) = AffinePushfwd((μ = x - 0.5,), Uniform())
        for d in (
            MarkovChain(Uniform(), shifted, 3),
            Autoregressive(xs -> shifted(last(xs)), [0.5], 3),
            MarkovChain(Normal(), x -> truncated(Normal(), x, x + 1), 3),
        )
            t, rng = as(d), Xoshiro(1)
            @test TV.dimension(t) == 3
            for _ in 1:200
                z = randn(rng, 3)
                y, ℓ = TV.transform_and_logjac(t, z)
                @test insupportof(d, y)
                @test y == TV.transform(t, z)
                @test TV.inverse(t, y) ≈ z
                @test ℓ ≈ logabsdet(ForwardDiff.jacobian(z -> TV.transform(t, z), z))[1]
            end
        end
        @test as(MarkovChain(Normal(), x -> Normal(x, 1.0), 3)) == TV.as(Array, TV.asℝ, 3)
        # A fixed start has no parameters
        walk = as(MarkovChain(Dirac(1.0), x -> Normal(x, 1.0), 3))
        @test TV.dimension(walk) == 2
        @test TV.transform(walk, [0.5, -0.5]) == [1.0, 0.5, -0.5]
        @test TV.inverse(walk, [1.0, 0.5, -0.5]) == [0.5, -0.5]
        switching = MarkovChain(Uniform(), x -> x > 0.6 ? Dirac(0.25) : Uniform(), 3)
        @test_throws ArgumentError TV.transform(as(switching), fill(2.0, 3))
    end

    @testset "CDFs of affine measures with atoms" begin
        for σ in (0.7, 0.1, 1 / 3, 3.3, -0.7, -0.1, -1 / 3), μ in (0.0, 0.1, -2.3)
            d, p = AffinePushfwd((μ = μ, σ = σ), Poisson(3.0)), Dists.Poisson(3.0)
            for k in 0:12
                expected = σ > 0 ? Dists.cdf(p, k) : Dists.ccdf(p, k - 1)
                @test smf(d, σ * k + μ) ≈ expected
                @test smf(d, σ * (k + 0.5) + μ) ≈ (σ > 0 ? Dists.cdf(p, k) : Dists.ccdf(p, k))
            end
            for q in 0.01:0.07:0.99
                @test smf(d, invsmf(d, q)) ≥ q - 1e-12
            end
        end
        @test smf(AffinePushfwd((λ = 1 / 0.7,), Poisson(3.0)), 3 / (1 / 0.7)) ≈ Dists.cdf(Dists.Poisson(3.0), 3)

        # P(σX + μ ≤ x) when X has atoms and a density
        n = Dists.Normal()
        for σ in (-1.0, -0.7, 0.7, 2.3), μ in (0.0, 0.1)
            d = AffinePushfwd((μ = μ, σ = σ), censor(Normal(), 0.0, 1.0))
            for z in (-0.5, 0.0, 0.3, 0.8, 1.0, 1.5)
                expected = σ > 0 ? (z < 0 ? 0.0 : z ≥ 1 ? 1.0 : Dists.cdf(n, z)) : (z ≤ 0 ? 1.0 : z > 1 ? 0.0 : Dists.ccdf(n, z))
                @test smf(d, σ * z + μ) ≈ expected atol = 1e-12
            end
        end
    end

    @testset "Affine measures keep the atoms of their parents" begin
        for i in 1:97, σ in (0.7, -0.7), T in (Float64, Float32)
            hi = i / 97
            d = AffinePushfwd((μ = 0.1, σ = σ), censor(Normal(), -Inf, hi))
            x = T(0.1 + σ * T(hi))
            @test logdensityof(d, x) ≈ Dists.logccdf(Dists.Normal(), hi) rtol = 1e-6
            @test logdensities(d, [x, x]) ≈ fill(logdensityof(d, x), 2)
            @test smf(d, x) ≈ (σ > 0 ? 1.0 : Dists.ccdf(Dists.Normal(), hi)) rtol = 1e-6
        end
        d = AffinePushfwd((μ = 0.1, σ = 0.7), censor(Normal(), -1.0, 1 / 3))
        @test all(x -> insupportof(d, x), [rand(Xoshiro(i), d) for i in 1:500])
        @test all(x -> insupportof(d, x), [rand(Xoshiro(i), Float32, d) for i in 1:500])

        # The root measure of a scaled `Poisson` has atoms too
        scaled = AffinePushfwd((σ = 0.5,), Poisson(3.0))
        @test_throws ArgumentError truncated(scaled, 0.4, 1.6)
        twice = AffinePushfwd((σ = 2.0,), scaled)
        @test smf(twice, 3.0) ≈ Dists.cdf(Dists.Poisson(3.0), 3)
        c = MeasureBase.csmf(twice, 3.0)
        @test c isa MeasureBase.NoSMF || c ≈ Dists.ccdf(Dists.Poisson(3.0), 3)
    end

    @testset "Rounded censoring bounds" begin
        for (d, x) in (
            (censor(Normal(), -Inf, 0.1), 0.1f0),
            (censor(Normal(), 0.1, Inf), 0.1f0),
            (censor(Normal(), 0.3, 0.7), 0.7f0),
            (censor(Normal(), 0.0, MathConstants.γ), Float64(MathConstants.γ)),
            (censor(Normal(), -0.2, 0.1), Float16(0.1)),
        )
            T = typeof(x)
            xs = [rand(Xoshiro(i), T, d) for i in 1:200]
            @test eltype(xs) == T && x in xs
            @test all(x -> insupportof(d, x), xs) && all(isfinite, logdensityof.(d, xs))
            mass = d.hi ≈ x ? Dists.ccdf(Dists.Normal(), Float64(d.hi)) : Dists.cdf(Dists.Normal(), 0.1)
            @test densityof(d, x) ≈ mass rtol = 1e-2
            @test logdensities(d, xs) ≈ [logdensityof(d, x) for x in xs]
        end
    end

    @testset "For over a filtered generator" begin
        d = For(j -> Normal(j, 1.0), (i for i in 1:6 if iseven(i)))
        @test logdensityof(d, [2.0, 4.0, 6.0]) ≈ 3logdensityof(Normal(), 0.0)
        for n in (0, 1, 4)
            @test_throws ArgumentError logdensityof(d, zeros(n))
            @test_throws ArgumentError insupportof(d, zeros(n))
        end
    end

    @testset "Infinite sequences with elements of several types" begin
        xs = rand(Xoshiro(1), iid(missing_at_random(Normal(), 0.5)))[1:50]
        @test eltype(xs) == Union{Missing,Float64}
        @test 10 < count(ismissing, xs) < 40
        @test eltype(rand(Xoshiro(1), iid(Normal()))[1:3]) == Float64
        @test eltype(rand(Xoshiro(1), Float32, iid(Normal()))[1:3]) == Float32
        @test isequal(MeasureTheory.InfiniteVector(n -> isodd(n) ? missing : n)[1:3], [missing, 2, missing])
    end

    @testset "iid of Distributions" begin
        d = iid(Dists.Normal())
        @test d isa IID
        @test rand(Xoshiro(1), d)[1:3] isa Vector{Float64}
        @test logdensityof(d, [0.1, 0.2]) ≈ sum(x -> Dists.logpdf(Dists.Normal(), x), [0.1, 0.2])
        @test iid(Dists.Normal(), 3) isa MeasureBase.PowerMeasure
    end

    @testset "Integers stored as floating-point numbers" begin
        for (d, xs) in ((Categorical([0.2, 0.8]), [1.0, 2.0]), (Categorical(logp = log.([0.2, 0.8])), [2.0, 2.0]), (StickBreaking(2.0) ▷ StickBreakingDiscrete, [1.0, 2.0]))
            @test insupportof(iid(d), xs)
            @test logdensityof(iid(d), xs) ≈ logdensityof(iid(d), Int.(xs))
        end
        @test logdensityof(iid(Categorical([0.2, 0.8])), [1.5, 2.0]) == -Inf
    end

    @testset "Powers use the family's own sampler" begin
        # They used to send standard draws through the quantile function, which can be 200 times slower
        for d in (
            Gamma(2.0, 3.0), InverseGamma(2.0), Beta(2.0, 3.0), BetaPrime(2.0, 3.0), StudentT(3.0), ChiSq(3.0), Chi(3.0),
            SkewNormal(2.0), InverseGaussian(1.0, 2.0), Cauchy(1.0, 2.0), Laplace(), Poisson(3.0), Wishart(4.0, [2.0 0.5; 0.5 1.0]),
        )
            rng = Xoshiro(1)
            @test vec(rand(Xoshiro(1), d^(2, 3))) == [rand(rng, d) for _ in 1:6]
        end
    end

    @testset "Unbound type parameters" begin
        @test isempty(Test.detect_unbound_args(MeasureTheory))
    end
end
