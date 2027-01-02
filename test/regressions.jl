# Bugs found while reviewing v0.20. Expected values come from other packages, sums or integrals.

import Distributions as Dists
import TransformVariables as TV

midpoint_integral(f, a, b, n) = sum(f, range(a + (b - a) / 2n; step = (b - a) / n, length = n)) * (b - a) / n

"A vector whose first index is -9. Reading anything outside of it is an error, even with `@inbounds`."
struct Shifted{T} <: AbstractVector{T}
    x::Vector{T}
end
Base.size(s::Shifted) = size(s.x)
Base.axes(s::Shifted) = (Base.IdentityUnitRange((1:length(s.x)) .- 10),)
Base.getindex(s::Shifted, i::Int) = (checkindex(Bool, eachindex(s.x), i + 10) || throw(BoundsError(s, i)); s.x[i + 10])

@testset "Regressions" begin
    @testset "Affine maps preserve the side of a jump" begin
        reflect(d) = affine((σ = -1.0,), d)
        coin = Bernoulli(0.5)
        for (m, x) in ((affine((σ = 0.1,), coin), -0.1), (censor(coin, 0.25, 1.0), -1.0))
            d = reflect(m)
            @test densityof(d, x) ≈ 0.5
            @test smf(d, x) == csmf(d, x) == 0.5
            @test smf(d, -2.0, x) == 0.5
            @test invsmf(d, 0.5) == invcsmf(d, 0.5) == invsmf(d, -2.0, 0.5) == x
            @test invlogsmf(d, log(0.5)) == invlogcsmf(d, log(0.5)) == x
        end
        d = reflect(affine((μ = 1.0, σ = 1.0), Binomial(3, 0.5)))
        @test smf(d, -1.0) == 1
        for s in (1., -1.)
            m = affine((μ = 5., σ = 0.1s), coin)
            d = affine((μ = -5s, σ = s), m)
            x = d.f(m.f(1))
            @test smf(d, x) == smf(d, -1., x) == 1
            @test invsmf(d, 1.) == x
            @test invcsmf(d, 0.) == x
        end
        for a in (1e-200, 1e200)
            d = affine((σ = a,), affine((σ = a,), Normal(0., inv(a))))
            @test smf(d, a) ≈ smf(Normal(), 1.)
            @test invsmf(d, 0.84) ≈ a * invsmf(Normal(), 0.84)
        end
        s = nextfloat(0.)
        d = ScaledInvChiSq(0.3, s)
        @test isfinite(logdensityof(d, s))
        @test rand(Xoshiro(123), d) ≥ 0
    end

    @testset "Nested affine maps preserve atomic masses at their own images" begin
        f = AffineTransform((μ = 0.4308128356933594, σ = -0.20837623346552298))
        g = AffineTransform((μ = 2.613391876220703, σ = -0.05000000000000001))
        h = AffineTransform((μ = f(g(0.0)), σ = f.σ * g.σ))
        for (d, x) in ((contaminate(Poisson(3.), Dirac(0), 0.3), 6),
                       (OrderStatistic(censor(Normal(), -1., 0.5), 3, 1), -1.))
            y, w = f(g(x)), h(x)
            @test y ≈ w
            @test logdensityof(affine(f, affine(g, d)), y) ≈ logdensityof(d, x)
            @test logdensityof(affine(h, d), w) ≈ logdensityof(d, x)
        end
    end

    @testset "A vector can play more than one role" begin
        p = [2.0, 3.0]
        @test densityof(Categorical(Dirichlet(p).α), 1) ≈ 0.4
        @test densityof(Categorical(Categorical(logp = p).logp), 1) ≈ 0.4
        @test densityof(Categorical(logp = Categorical(p).p), 1) ≈ inv(1 + exp(1))
        @test densityof(Dirichlet(Categorical(p).p), [0.4, 0.6]) ≈ densityof(Dirichlet(p), [0.4, 0.6])
        @test all(isnan, MeasureBase.transport_from_std(MeasureBase.StdLogistic, Dirichlet([1., 2., 3.]), [0., NaN]))
    end

    @testset "Categorical tails and draws below the normal range" begin
        @test all(==(2), rand(Xoshiro(42), Categorical([0., 1e-320])^200))
        d = Categorical(logp = [-1000., 0., -1001.])
        @test logsmf(d, 1) == -1000
        @test logcsmf(d, 2) == -1001
        @test invlogsmf(d, -1005.) == 1
        @test invlogcsmf(d, -1005.) == 3
        @test invlogsmf(d, -999.) == invlogcsmf(d, -999.) == 2
        d, r = Categorical([1., 1e-25]), Categorical([1e-25, 1.])
        @test logsmf(d, 1) ≈ -1e-25
        @test logcsmf(r, 1) ≈ -1e-25
        @test invlogsmf(d, -1e-30) == 2
        @test invlogcsmf(r, -1e-30) == 1
        @test invlogsmf(d, logsmf(d, 1)) == invlogcsmf(r, logcsmf(r, 1)) == 1
    end

    @testset "Censoring at an integer includes the atom there" begin
        for d in (Poisson(2.0), Binomial(8, 0.4), DiscreteLaplace(), Categorical([1., 2., 3., 4.]))
            for k in (1, 3, 0x03, Int8(2))
                @test logdensityof(censor(d, -1, k), k) ≈ logcsmf(d, Int(k) - 1)
            end
        end
        for k in (0x00, typemin(Int8))
            d = DiscreteLaplace()
            @test logdensityof(censor(d, -200, k), k) ≈ logcsmf(d, Int(k) - 1)
        end
        censored(t) = logdensityof(censor(Poisson(t), 0, 4), 4)
        @test ForwardDiff.derivative(censored, 2.) ≈ densityof(Poisson(2.), 3) / csmf(Poisson(2.), 3)
    end

    @testset "Derivatives at the ends of the support" begin
        # The endpoint is fixed as the distribution changes.
        for (family, θ, a, b) in (
            (Normal, [0.5, 1.3], -Inf, 1.2),
            (Normal, [0.5, 1.3], 0.0, Inf),
            (Weibull, [1.5, 1.3], 2.0, Inf),
            (InverseGamma, [2.0, 1.3], 2.0, Inf),
            (LogNormal, [0.0, 1.3], 0.0, 5.0),
        )
            lower = isinf(b)
            dist(t) = family === LogNormal ? LogNormal(μ_log = t[1], σ_log = t[2]) : family(t...)
            interval(t) = log(smf(dist(t), a, b))
            tail(t) = lower ? logcsmf(dist(t), a) : logsmf(dist(t), b)
            @test ForwardDiff.gradient(interval, θ) ≈ ForwardDiff.gradient(tail, θ)
        end
        for d in (Gamma(2.0), Beta(2.0, 3.0), ChiSq(4.0), SnedecorF(4.0, 6.0))
            @test ForwardDiff.derivative(x -> smf(d, x), 0.0) == 0
        end
        truncated_logd(t) = logdensityof(truncated(Normal(t...), 0.0, Inf), 1.2)
        analytic(t) = logdensityof(Normal(t...), 1.2) - logcsmf(Normal(t...), 0.0)
        @test ForwardDiff.hessian(truncated_logd, [0.5, 1.3]) ≈ ForwardDiff.hessian(analytic, [0.5, 1.3])

        # A censored observation in the rain-gauge example. Neither component
        # has an atom at the upper bound before censoring.
        gauge(t) = censor(zero_inflate(Gamma(2, t[2]), t[1]), 0, 10)
        overflow(t) = logdensityof(gauge(t), 10.0)
        expected(t) = log1p(-t[1]) + log1p(10 / t[2]) - 10 / t[2]
        θ = [0.5, 2.0]
        @test ForwardDiff.gradient(overflow, θ) ≈ ForwardDiff.gradient(expected, θ)
        @test ForwardDiff.hessian(overflow, θ) ≈ ForwardDiff.hessian(expected, θ)
    end

    @testset "Integer parameters agree with floating point parameters" begin
        for (a, b) in ((Int8(100), Int8(100)), (Int32(2_000_000_000), Int32(2_000_000_000)))
            for make in (Normal, Laplace, (a, b) -> Uniform(-a, b), (a, b) -> Arcsine(-a, b),
                         (a, b) -> TriangularDist(-a, b), Gamma, ScaledInvChiSq,
                         (a, b) -> Gamma(μ = a, ϕ = b), (a, b) -> CompoundNormal(a, a, b, 2))
                d, ref = make(a, b), make(float(a), float(b))
                @test mean(d) ≈ mean(ref)
                @test var(d) ≈ var(ref)
                if d isa Union{Uniform,Arcsine,TriangularDist}
                    @test logdensityof(d, 0) ≈ logdensityof(ref, 0)
                    @test smf(d, 0) ≈ 0.5
                    @test invsmf(d, 0.3) ≈ invsmf(ref, 0.3)
                    @test rand(Xoshiro(42), d) ≈ rand(Xoshiro(42), ref)
                end
            end
        end
        a, b = UInt8(200), UInt8(100)
        @test mean(Skellam(b, a)) == -100
        @test mean(Beta(a, b)) ≈ 2 / 3
        @test mean(BetaBinomial(b, a, b)) ≈ 200 / 3
        @test var(BetaBinomial(b, a, b)) ≈ var(BetaBinomial(100, 200.0, 100.0))
        @test smf(Hypergeometric(Int8(100), Int8(100), Int8(100)), 50) ≈ smf(Hypergeometric(100, 100, 100), 50)
        for n in (typemax(Int), typemax(Int8)), y in (0, n)
            @test logdensityof(Binomial(n, 0.5), y) ≈ -float(n) * log(2)
        end
    end

    @testset "Large scales and small spreads" begin
        @test var(TriangularDist(1e8, 1e8 + 1)) ≈ 1 / 24
        d = TriangularDist(-1e160, 1e160, 0.0)
        @test smf(d, invsmf(d, 0.25)) ≈ 0.25
        u = Uniform(-1e308, 1e308)
        @test logdensityof(u, 0.0) ≈ -log(2) - log(1e308)
        @test smf(u, 0.0) ≈ 0.5
        @test invsmf(u, 0.75) ≈ 5e307
        for d in (Pareto(1.0, 1e-300), Lomax(1.0, 1e-300))
            @test logdensityof(d, 1e10) ≈ log(1e-300) - 2 * log(1e10)
        end
        m = MvStudentT(3.0, zeros(2), I(2))
        z = fill(1e160, 2)
        @test isfinite(logdensityof(m, z))
        @test logdensities(m, [z, -z]) ≈ fill(logdensityof(m, z), 2)
    end

    @testset "Default triangular distribution" begin
        @test as(TriangularDist()) === TV.as𝕀
        @test Dists.pdf(MeasureTheory.distproxy(TriangularDist()), 0.25) ≈ densityof(TriangularDist(), 0.25)
    end

    @testset "Vector location and scatter dimensions" begin
        @test_throws ArgumentError MvNormal(σ = 2.0)
        @test_throws ArgumentError MvStudentT(ν = 3.0, λ = 1.0)
        for M in (MvNormal, (args...; kwargs...) -> MvStudentT(3.0, args...; kwargs...))
            @test_throws DimensionMismatch M([1.0], Matrix(1.0I, 2, 2))
        end
        @test_throws DimensionMismatch MvNormal(μ = [1.0], Σ = 1.0I(2))
        @test_throws DimensionMismatch MvStudentT(ν = 3.0, μ = zeros(3), λ = ones(3, 2))
        @test_throws ArgumentError MvNormal(μ = zeros(2), Σ = 4.0I)
        @test length(rand(MvNormal(zeros(3), ones(3, 1)))) == 3
        for bad in (Inf, NaN)
            @test_throws ArgumentError MvNormal(Σ = [1.0 bad; 0.0 1.0])
        end
    end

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

    @testset "Variates of the wrong shape or type are errors" begin
        chain = markov_chain(Normal(), x -> Normal(x, 1.0), 3)
        varying = markov_chain(Normal(), x -> x > 0 ? Normal(x, 1.0) : Exponential(), 3)
        context = autoregressive(c -> isempty(c) ? Normal() : Exponential(), Float64[], 3)
        for d in (chain, varying, context, Sorted(Normal(), 3)), x in ([1.0, 2.0], ones(4), "abc", 1.0, nothing)
            @test_throws ArgumentError logdensityof(d, x)
            @test !insupportof(d, x)
        end
        vectors = markov_chain(MvNormal((μ = [0.0, 0.0],)), x -> MvNormal((μ = x,)), 3)
        @test isfinite(logdensityof(vectors, fill([1.0, 2.0], 3)))
        @test_throws ArgumentError logdensityof(vectors, fill([1.0, 2.0], 2))

        grid = For(i -> Normal(i, 1.0), (i * j for i in 1:2, j in 1:3))
        x = rand(Xoshiro(1), grid)
        @test size(x) == (2, 3)
        @test logdensityof(grid, x) ≈ sum(logdensityof(Normal(i * j, 1.0), x[i, j]) for i in 1:2, j in 1:3)
        for x in (zeros(3, 2), zeros(6), zeros(2, 3, 1), "abc")
            @test_throws ArgumentError logdensityof(grid, x)
        end
    end

    @testset "rand! checks the size of its destination" begin
        for d in (For(i -> Normal(i, 1.0), 3), For(i -> Normal(i, 1.0), (i for i in 1:3)), AffinePushfwd((μ = zeros(3),), Normal()^3))
            @test rand!(Xoshiro(1), d, zeros(3)) == rand(Xoshiro(1), d)
            @test rand!(Xoshiro(1), d, zeros(Float32, 3)) isa Vector{Float32}
            for n in (0, 2, 5)
                @test_throws DimensionMismatch rand!(Xoshiro(1), d, zeros(n))
            end
        end
        @test_throws DimensionMismatch rand!(Xoshiro(1), For((i, j) -> Normal(i, j), 2, 3), zeros(3, 2))
    end

    @testset "For over several iterators" begin
        a, b = [1.0, 2.0, 3.0], [0.5, 1.0, 1.5]
        reference = For(Normal, a, b)
        x = [0.1, 0.2, 0.3]
        for d in (
            For(Normal, (a[i] for i in 1:3), (b[i] for i in 1:3)),
            For(Normal, a, (b[i] for i in 1:3)),
            For(Normal, (i / 1 for i in 1:3), (big(i) / 2 for i in 1:3)),
            For(((μ, σ),) -> Normal(μ, σ), zip(a, b)),
            For(((i, μ),) -> Normal(μ, b[i]), enumerate(a)),
        )
            @test logdensityof(d, x) ≈ logdensityof(reference, x)
            @test insupportof(d, x)
            @test rand(Xoshiro(1), d) ≈ rand(Xoshiro(1), reference)
            @test massof(d) == 1
            @test testvalue(d) == testvalue(reference)
        end
    end

    @testset "Order statistics are differentiable" begin
        for parent in (Normal(), Normal(1.0, 2.0), Gamma(2.0, 1.5), Uniform()), (n, r) in ((5, 2), (5, 5), (1, 1), (40, 3))
            d = OrderStatistic(parent, n, r)
            for p in (0.01, 0.4, 0.8)
                x = invsmf(d, p)
                f = densityof(d, x)
                D(g) = ForwardDiff.derivative(g, x)
                @test D(x -> smf(d, x)) ≈ f rtol = 1e-6
                @test D(x -> csmf(d, x)) ≈ -f rtol = 1e-6
                @test D(x -> logsmf(d, x)) ≈ f / smf(d, x) rtol = 1e-6
                @test D(x -> logcsmf(d, x)) ≈ -f / csmf(d, x) rtol = 1e-6
                @test ForwardDiff.derivative(p -> invsmf(d, p), p) ≈ 1 / f rtol = 1e-6
                @test ForwardDiff.derivative(q -> invcsmf(d, q), 1 - p) ≈ -1 / f rtol = 1e-6
                @test ForwardDiff.derivative(l -> invlogsmf(d, l), log(p)) ≈ p / f rtol = 1e-6
                @test ForwardDiff.derivative(l -> invlogcsmf(d, l), log1p(-p)) ≈ -(1 - p) / f rtol = 1e-6
            end
        end
        for wrap in (truncated, censor), x in (-1.0, 0.1)
            wrap === truncated && x == -1.0 && continue
            f(m) = logdensityof(wrap(OrderStatistic(Normal(m, 1.0), 5, 2), -1.0, 1.0), x)
            @test ForwardDiff.derivative(f, 0.0) ≈ (f(1e-5) - f(-1e-5)) / 2e-5 rtol = 1e-6
        end
    end

    @testset "Affine measures with one scalar parameter have a transform" begin
        for par in ((σ = 2.0,), (λ = 2.0,), (μ = 1.0,), (μ = 1.0, σ = 2.0), (μ = 1.0, λ = 2.0)),
            parent in (Gamma(2.0), Normal(), Exponential(), StdNormal(), StdUniform(), StdExponential(), StdLogistic())

            d = AffinePushfwd(par, parent)
            @test size(d) == ()
            t = as(d)
            @test insupportof(d, TV.transform(t, 0.3))
            @test TV.inverse(t, TV.transform(t, 0.3)) ≈ 0.3
        end
    end

    @testset "A scalar shift of a power measure" begin
        x = [1.0, 2.0]
        for (par, shifted) in (
            ((μ = 1.0, σ = 2.0), Normal(1.0, 2.0)^2),
            ((μ = 1.0, λ = 2.0), Normal(1.0, 0.5)^2),
            ((μ = 1.0,), Normal(1.0, 1.0)^2),
            ((σ = 2.0,), Normal(0.0, 2.0)^2),
        )
            d = AffinePushfwd(par, StdNormal()^2)
            @test logdensityof(d, x) ≈ logdensityof(shifted, x)
            @test insupportof(d, x)
            @test_throws ArgumentError logdensityof(d, 1.0)
            @test_throws ArgumentError logdensityof(d, ones(3))
            @test rand(Xoshiro(1), d) ≈ rand(Xoshiro(1), shifted)
            @test size(testvalue(d)) == (2,)
            @test mean(d) ≈ mean(shifted)
            @test transport_to(StdNormal()^2, d)(x) ≈ transport_to(StdNormal()^2, shifted)(x)
            @test transport_to(d, StdNormal()^2)(x) ≈ transport_to(shifted, StdNormal()^2)(x)
        end
    end

    @testset "Draws have the requested type" begin
        half(f, x) = x < 0 ? Normal(x, 1.0) : f(x)
        for d in (
            AffinePushfwd((μ = 1.0, σ = 2.0), StdNormal()),
            AffinePushfwd((μ = 1.0, σ = 2.0), Normal()),
            IfElse.ifelse(Bernoulli(0.3), Normal(), Normal(3.0, 2.0)),
            truncated(Normal(1.0, 2.0), 0.0, 1.0),
            censor(Normal(1.0, 2.0), 0.0, 1.0),
            OrderStatistic(Normal(1.0, 2.0), 3, 2),
        )
            @test @inferred(rand(Xoshiro(1), Float32, d)) isa Float32
            @test @inferred(rand(Xoshiro(1), d)) isa Float64
        end
        for d in (
            For(i -> Normal(i, 1.0), 3),
            For(i -> Normal(i, 1.0), (i / 2 for i in 1:3)),
            markov_chain(Normal(), x -> Normal(x, 1.0), 3),
            autoregressive(c -> Normal(isempty(c) ? 0.0 : last(c), 1.0), Float32[], 3),
        )
            @test rand(Xoshiro(1), Float32, d) isa Vector{Float32}
            @test rand(Xoshiro(1), d) isa Vector{Float64}
        end
    end

    @testset "Autoregressive history widens only when necessary" begin
        # Float32 draws fit in the existing Float64 history. Quadrupling
        # the length should give linear allocation growth, even with a prefix.
        function draw_bytes(n)
            d = autoregressive(h -> Normal(0.5 * last(h), 1.0), [0.0], n)
            rng = Xoshiro(284)
            @test rand(rng, Float32, d) isa Vector{Float32}
            return @allocated rand(rng, Float32, d)
        end
        @test draw_bytes(512) ≤ 8 * draw_bytes(128)

        # This history does need to widen after the first integer draw.
        d = autoregressive([2], 3) do h
            length(h) == 1 ? Dirac(1) : Dirac(first(h) + last(h) + 0.25)
        end
        xs = rand(Xoshiro(284), d)
        @test xs isa Vector{Float64}
        @test xs == [1.0, 3.25, 5.5]
    end

    @testset "Autoregressive calls its kernel once per step" begin
        calls = Ref(0)
        kernel(c) = (calls[] += 1; Normal(isempty(c) ? 0.0f0 : last(c), 1.0f0))
        d = autoregressive(kernel, Float32[], 5)
        ℓ = logdensityof(d, ones(Float32, 5))
        @test calls[] == 5
        @test ℓ isa Float32
        @test logdensityof(autoregressive(kernel, Float32[], 0), Float32[]) === 0.0f0
    end

    @testset "A lazy Gaussian process doesn't start over at each point" begin
        calls = Ref(0)
        kernel(x, y) = (calls[] += 1; exp(-abs2(x - y) / 2))
        f = rand(Xoshiro(1), InfiniteGaussianProcess(sin, kernel))
        xs = range(0, 10; length = 60)
        ys = f[xs]
        @test calls[] <= 60 * 61 ÷ 2
        @test f[xs] == ys
        @test calls[] <= 60 * 61 ÷ 2
        single = InfiniteGaussianProcess(x -> zero(x), (x, y) -> exp(-abs2(x - y)))
        @test logdensityof(project_finite(single, Float32[1, 2]).measure, Float32[0, 1]) isa Float32
    end

    @testset "Transforms start in the bulk" begin
        for μ in (Normal(), Normal(3.0, 2.0), Gamma(2.0), Beta(2.0, 3.0), Uniform(-1.0, 1.0))
            d = Sorted(μ, 4)
            x = TV.transform(as(d), zeros(4))
            @test insupportof(d, x)
            @test logdensityof(d, x) > maximum(logdensityof(d, rand(Xoshiro(i), d)) for i in 1:50) - 40
        end
    end

    @testset "Quantile above an atom of a scaled counting measure" begin
        # The preimage of this point is 0.9999999999999953
        μ, σ = -10.0, 0.050000571393850515
        d = AffinePushfwd((; μ, σ), Poisson(3.0))
        @test invsmf(d, σ + μ, 1e-4) ≈ 2σ + μ
        @test invsmf(d, σ + μ, 0.0) ≈ σ + μ
    end

    @testset "Quantiles far in the tails of Beta and StudentT" begin
        for d in (Beta(0.05, 2.0), BetaPrime(0.05, 2.0), StudentT(0.1), StudentT(1.0)), p in (1e-9, 1e-30, 1e-90)
            x = invsmf(d, p)
            # Smaller quantiles underflow, and larger ones overflow
            1e-300 < abs(x) < 1e300 && @test smf(d, x) ≈ p rtol = 1e-9
        end
        @test invsmf(StudentT(1.0), 1e-90) ≈ -1 / (π * 1e-90) rtol = 1e-12
        @test invsmf(Beta(2.0, 3.0), 1e-200) ≈ sqrt(1e-200 / 6) rtol = 1e-12
    end

    @testset "Small and empty combinations" begin
        @test massof(For(i -> Normal(i, 1.0), 0)) == 1
        @test massof(For(i -> Normal(i, 1.0), (i for i in 1:0))) == 1
        @test @inferred(massof(Sorted(Lebesgue(ℝ), 0))) == 1
        @test_throws ArgumentError Sorted(MvNormal((μ = [0.0, 0.0],)), 2)
        @test_throws "density" logdensityof(convolve(Uniform(), Exponential()), 0.5)
        singular = AffinePushfwd((σ = [1.0 1.0; 1.0 1.0],), Normal()^2)
        @test_throws ArgumentError logdensityof(singular, [1.0, 2.0])
        @test_throws LinearAlgebra.SingularException insupportof(singular, [1.0, 2.0])
    end

    @testset "A scale without an inverse gives no density, and no error" begin
        for σ in (0.0, NaN, Inf, -Inf), par in ((σ = σ,), (μ = 0.5, σ = σ), (λ = σ,)), x in (0.0, 0.3)
            for d in (Normal(), Gamma(0.5), StudentT(3.0), zero_inflate(Gamma(2.0), 0.3), Poisson(2.0))
                @test logdensityof(affine(par, d), x) == -Inf
                @test logdensities(affine(par, d), [x, x]) == [-Inf, -Inf]
            end
            for d in (Normal()^2, zero_inflate(Gamma(2.0), 0.3)^2, MvNormal(σ = [2.0 0.3; -0.4 1.5]))
                @test logdensityof(affine(par, d), [x, x]) == -Inf
            end
        end
        for family in (Normal, Laplace, Cauchy, Logistic, Gumbel, (μ, σ) -> StudentT(3.0, μ, σ), (μ, σ) -> SkewNormal(μ, σ, 1.0)), σ in (0.0, NaN, Inf)
            @test logdensityof(family(0.0, σ), 0.3) == -Inf
        end
    end

    @testset "Arrays whose indices don't start at 1" begin
        x = [0.1, 0.2, 0.3]
        for d in (Normal()^3, For(i -> Normal(i, 1.0), 3), markov_chain(Normal(), x -> Normal(x, 1.0), 3), Sorted(Normal(), 3),
                StickBreaking(2.0, 0.1), StickBreaking(2.0) | CountVector([1, 2, 2]), iid(Normal(1.0, 2.0)))
            @test logdensityof(d, Shifted(x)) ≈ logdensityof(d, x)
        end
        for xs in (x, [0.1], Float64[]), d in (Normal(), censor(Normal(), 0., 0.25))
            @test logdensities(d, Shifted(xs)) ≈ logdensities(d, xs)
        end
        @test logdensityof(Sorted(Poisson(2.0), 3), Shifted([1, 1, 2])) ≈ logdensityof(Sorted(Poisson(2.0), 3), [1, 1, 2])
        # Not all measures take them, but then it's an error
        for d in (Dirichlet([1.0, 2.0, 3.0]), MvNormal(μ = x), Multinomial(n = 3, p = [0.2, 0.3, 0.5]), CompoundNormal(1.0, 1.0, 1.0, 3))
            @test_throws Exception logdensityof(d, Shifted(x))
        end
    end

    @testset "Order statistics of discrete measures, far in the tail" begin
        # The parent's probabilities are about 1e-305 here, and their squares underflow
        for (d, ks) in ((Poisson(3.0), 205:216), (DiscreteLaplace(0, 1.0), 690:720), (DiscreteLaplace(0, 1.0), -720:-690)), k in ks
            pmf(j) = exp(big(logdensityof(d, j)))
            above, below = sum(pmf, (k + 1):(k + 500)), sum(pmf, (k - 500):(k - 1))
            tail = min(above, below)
            for n in (2, 5)
                r = above < below ? 1 : n
                # All of them are in the tail that starts at `k`, but not all of them after `k`
                @test logdensityof(OrderStatistic(d, n, r), k) ≈ log((tail + pmf(k))^n - tail^n) rtol = 1e-10
            end
        end
    end

    @testset "A zero tail can have a nonzero derivative" begin
        # Compare both tails to the binomial polynomial at its endpoints.
        for p in (0.0, 1.0), k in 0:4
            lower(t) = sum(j -> binomial(5, j) * t^j * (1 - t)^(5 - j), 0:k)
            D(f) = ForwardDiff.derivative(f, p)
            D2(f) = D(t -> ForwardDiff.derivative(f, t))
            for (op, sign) in ((smf, 1), (csmf, -1))
                tail(t) = op(Binomial(5, t), k)
                @test D(tail) ≈ sign * D(lower)
                @test D2(tail) ≈ sign * D2(lower)
            end
        end
        @test ForwardDiff.derivative(p -> logsmf(Binomial(5, p), 0), 0.0) ≈ -5
        @test ForwardDiff.derivative(p -> logcsmf(Binomial(5, p), 4), 1.0) ≈ 5
        # The probability of zero successes is (1 - p)^r.
        @test ForwardDiff.derivative(r -> csmf(NegativeBinomial(r, 0.0), 0), 2.0) == 0
        @test ForwardDiff.hessian(t -> smf(NegativeBinomial(t[1], t[2]), 0), [0.4, 0.0]) ≈ [0.0 -1.0; -1.0 -0.24]
        # Equal probabilities can still have different derivatives.
        @test ForwardDiff.derivative(p -> mean(convolve(Binomial(3, p), Binomial(2, 0.3))), 0.3) ≈ 3
        @test ForwardDiff.derivative(p -> mean(convolve(Binomial(3, 0.3), Binomial(2, p))), 0.3) ≈ 2
        # The inner derivative at zero vanishes, but its derivative does not.
        for d in (Beta(2, 3), Normal())
            at(t) = smf(d, 0.5 + t^2)
            @test ForwardDiff.derivative(t -> ForwardDiff.derivative(at, t), 0.0) ≈ 2 * densityof(d, 0.5)
        end
    end

    @testset "Order statistics of mixtures" begin
        # The chance of no successes is ((1-p)^5 + (1-p)^3) / 2. It
        # equals one at zero, but its derivative there is -4.
        for build in (identity, collect)
            counts(p) = mixture((0.5, 0.5), build((Binomial(5, p), Binomial(3, p))))
            single(p) = csmf(OrderStatistic(counts(p), 1, 1), 0)
            both(p) = smf(OrderStatistic(counts(p), 2, 2), 0)
            @test ForwardDiff.derivative(single, 0.0) ≈ 4
            @test ForwardDiff.derivative(both, 0.0) ≈ -8
            @test ForwardDiff.derivative(t -> ForwardDiff.derivative(both, t), 0.0) ≈ 58
        end
        # One empty component can also change the derivative of a nonempty tail.
        mixed(p) = mixture((0.5, 0.5), (Binomial(5, p), Binomial(3, 0.5)))
        @test ForwardDiff.derivative(p -> logcsmf(OrderStatistic(mixed(p), 1, 1), 0), 0.0) ≈ 2.5 / (7/16)
        nested(p) = mixture((0.5, 0.5), (OrderStatistic(Binomial(5, p), 2, 2), Binomial(3, p)))
        @test ForwardDiff.derivative(p -> csmf(OrderStatistic(nested(p), 1, 1), 0), 0.0) ≈ (2 * 5 + 3) / 2
        parts = (Dists.Normal(0.0, 1.0), Dists.Normal(1.0, 2.0))
        F(x) = 0.3 * Dists.cdf(parts[1], x) + 0.7 * Dists.cdf(parts[2], x)
        f(x) = 0.3 * Dists.pdf(parts[1], x) + 0.7 * Dists.pdf(parts[2], x)
        for μ in (mixture((0.3, 0.7), (Normal(), Normal(1.0, 2.0))), mixture([0.3, 0.7], [Normal(0.0, 1.0), Normal(1.0, 2.0)])), x in (-3.0, 0.2, 4.0)
            d = OrderStatistic(μ, 4, 2)
            @test densityof(d, x) ≈ 12 * f(x) * F(x) * (1 - F(x))^2
            @test smf(d, x) ≈ Dists.cdf(Dists.Beta(2, 3), F(x))
            @test csmf(d, x) ≈ Dists.ccdf(Dists.Beta(2, 3), F(x))
        end
        # Changing a mixture weight cannot put mass outside the common support.
        for parts in ((Exponential(), Gamma(2.0)), [Gamma(2.0), Gamma(3.0)])
            below(p) = smf(OrderStatistic(mixture((p, 1 - p), parts), 2, 1), -1.0)
            @test ForwardDiff.derivative(below, 0.3) == 0
        end
        for parts in ((Bernoulli(0.25), Bernoulli(0.8)), [Bernoulli(0.25), Bernoulli(0.8)])
            above(p) = csmf(OrderStatistic(mixture((p, 1 - p), parts), 2, 2), 3.0)
            @test ForwardDiff.derivative(above, 0.3) == 0
        end
        # Only the last component contributes to the CDF at zero. The maximum
        # of two draws has CDF p² there.
        function both_zero(p)
            μ = mixture((0.2, 0.8 - p, p), (Exponential(), Gamma(2.0), Dirac(0.0)))
            return smf(OrderStatistic(μ, 2, 2), 0.0)
        end
        @test ForwardDiff.derivative(both_zero, 0.3) ≈ 0.6
        @test ForwardDiff.derivative(p -> ForwardDiff.derivative(both_zero, p), 0.3) ≈ 2
        # A dry day has probability 0.4. The minimum of three days is dry unless all of them are wet.
        rain = zero_inflate(Gamma(2.0), 0.4)
        @test densityof(OrderStatistic(rain, 3, 1), 0.0) ≈ 1 - 0.6^3
        @test densityof(OrderStatistic(rain, 3, 3), 0.0) ≈ 0.4^3
        @test densityof(OrderStatistic(rain, 3, 1), 1.5) ≈ 3 * 0.6 * densityof(Gamma(2.0), 1.5) * (0.6 * csmf(Gamma(2.0), 1.5))^2
        @test densityof(censor(rain, 1.0, 3.0), 1.0) ≈ 0.4 + 0.6 * smf(Gamma(2.0), 1.0)
        @test densityof(censor(rain, 1.0, 3.0), 3.0) ≈ 0.6 * csmf(Gamma(2.0), 3.0)
        @test densityof(censor(rain, -1.0, 0.0), 0.0) ≈ 1
    end

    @testset "Transforms for parameters" begin
        # Measures keep parameters that are integers, types need a value for them
        @test TV.transform(asparams(Binomial(10, 0.4)), [0.0]) == (n = 10, p = 0.5)
        @test TV.transform(asparams(Hypergeometric(5, 6, 4)), Float64[]) == (ns = 5, nf = 6, n = 4)
        @test TV.transform(asparams(LKJCholesky(3, 2.0)), [0.0]) == (k = 3, η = 1.0)
        @test TV.transform(asparams(DiscreteLaplace(-4, 2.0)), [0.0]) == (μ = -4, σ = 1.0)
        @test_throws "a value" asparams(Binomial{(:n, :p)})
        @test_throws "a value" asparams(LKJCholesky{(:k, :η)})
        @test_throws "a value" asparams(Uniform(0.0, 1.0))
        @test TV.transform(asparams(HalfStudentT(3.0, 2.0)), [0.0, 0.0]) == (ν = 1.0, σ = 1.0)
        S = [2.0 0.5; 0.5 1.0]
        t = asparams(MvNormal(μ = [1.0, 2.0], Σ = cholesky(S)))
        @test TV.dimension(t) == 5
        @test TV.transform(t, TV.inverse(t, (μ = [1.0, 2.0], Σ = S))).Σ ≈ S
        @test asparams(Normal{(:μ, :logσ)}, :logσ) == TV.asℝ

        # A matrix keeps its form, so there's one number for each entry that can change
        for (σ, free) in ((LowerTriangular([1.0 0.0; 2.0 3.0]), 3), (UpperTriangular([1.0 2.0; 0.0 3.0]), 3),
                (Diagonal([1.0, 3.0]), 2), (Symmetric([1.0 2.0; 2.0 3.0]), 3), ([1.0 2.0; 4.0 3.0], 4))
            t = asparams(MvNormal(σ = σ))
            @test TV.dimension(t) == free
            θ = TV.transform(t, TV.inverse(t, (σ = σ,)))
            @test θ.σ == σ && typeof(θ.σ) == typeof(σ)
        end
        for d in (Normal(1.0, 2.0), Normal{(:μ, :σ)}, affine((σ = 2.0,), Gamma(3.0)), HalfNormal(2.0))
            @test_throws "sgima" asparams(d, (sgima = 1.0,))
        end
        # The parameters of an affine measure go before those of its parent
        @test paramsof(affine((μ = 1.0, σ = 2.0), Normal(5.0, 3.0))) == (μ = 1.0, σ = 2.0)
    end

    @testset "Transforms onto the values of a measure" begin
        for d in (MvStudentT(ν = 4.0, σ = [2.0 0.3; -0.4 1.5]), MvStudentT(ν = 4.0, Σ = [2.0 0.3; 0.3 1.5]),
                MvNormal(μ = [1.0, 2.0]), MvNormal(λ = [2.0 0.3; -0.4 1.5]), MvNormal(Λ = cholesky([2.0 0.3; 0.3 1.5])))
            @test as(d) == TV.as(Array, TV.asℝ, 2)
        end
        for σ in ([1.0 2.0; 2.0 4.0], reshape([1.0, 2.0], 2, 1))
            @test_throws ArgumentError as(MvNormal(σ = σ))
            @test_throws ArgumentError as(MvStudentT(ν = 4.0, σ = σ))
        end
        # An invertible function maps an interval to an interval
        @test as(pushfwd(exp, Normal())) == TV.asℝ₊
        @test as(pushfwd(exp, Exponential())) == TV.as(Real, 1.0, TV.∞)
        @test as(pushfwd(inv, Pareto(2.0))) == TV.as𝕀
        @test as(pushfwd(-, Exponential())) == TV.as(Real, -TV.∞, 0.0)
        @test as(affine((μ = 1.0, σ = -2.0), Exponential())) == TV.as(Real, -TV.∞, 1.0)
        @test as(affine((σ = 2.0,), Uniform())) == TV.as(Real, 0.0, 2.0)
        @test as(truncated(Normal(), 0.0, Inf)) == TV.asℝ₊
        @test as(truncated(Normal(), -Inf, Inf)) == TV.asℝ
        for d in (pushfwd(abs, Normal()), pushfwd(inv, Normal()), pushfwd(reverse, Normal()^2),
                affine((σ = 0.0,), Normal()), affine((σ = Inf,), Normal()), affine((σ = [1.0 0.0; 1.0 1.0],), Exponential()^2),
                censor(Normal(), 0.0, 1.0), Poisson(2.0), Uniform(1.0, 1.0))
            @test_throws ArgumentError as(d)
        end
    end

    @testset "Affine measures as distributions" begin
        L = [2.0 0.0; 0.6 0.5]
        for (d, x) in (
            (affine((σ = 2.0,), MvNormal(μ = [1.0, 2.0], σ = L)), [0.3, 3.0]),
            (affine((μ = [1.0, 0.5], σ = [1.0 0.3; 0.0 2.0]), MvNormal(σ = L)), [0.3, 3.0]),
            (affine((μ = 1.0, λ = 2.0), Gamma(3.0)), 2.1),
            (affine((μ = 1.0,), Exponential(2.0)), 2.1),
        )
            @test Dists.logpdf(distproxy(d), x) ≈ logdensityof(d, x)
        end
    end

    @testset "Affine measures with missing values" begin
        d = affine((μ = 1.0, σ = 2.0), missing_at_random(Normal(), 0.3))
        @test logdensityof(d, missing) ≈ log(0.3)
        @test logdensityof(d, 1.2) ≈ log(0.7) + logdensityof(Normal(1.0, 2.0), 1.2)
        xs = rand(Xoshiro(1), d^1000)
        @test 250 < count(ismissing, xs) < 350
        @test eltype(xs) == Union{Missing,Float64}
        @test rand(Xoshiro(1), d^3) isa Vector
    end

    @testset "One tuple of inputs for `For`" begin
        d = For(x -> Normal(x, 1.0), (1, 2, 3))
        @test logdensityof(d, [1.5, 2.0, 2.0]) == logdensityof(For(x -> Normal(x, 1.0), 1:3), [1.5, 2.0, 2.0])
        @test size(rand(d)) == (3,)
        @test logdensityof(For(Normal, ()), Float64[]) === 0.0
        @test_throws ArgumentError For(Normal)
    end

    @testset "A chain that starts with a weighted measure" begin
        bump = ∫exp(q -> -q^2, Normal())
        chain = MarkovChain(bump, x -> Normal(x, 1.0), 3)
        x = [0.1, 0.4, -0.2]
        @test logdensityof(chain, x) ≈ logdensityof(bump, 0.1) + logdensityof(Normal(), 0.3) + logdensityof(Normal(), -0.6)
        # Not even the type of the kernel's result is known here
        chain = MarkovChain(bump, x -> x > 0 ? Normal(x, 1.0) : StudentT(3.0), 3)
        @test logdensityof(chain, x) ≈ logdensityof(bump, 0.1) + logdensityof(Normal(), 0.3) + logdensityof(Normal(), -0.6)
        @test MeasureBase.massof(chain) isa MeasureBase.AbstractUnknownMass
    end

    @testset "Priors with a name of their own" begin
        counts = suffstat(iid(Poisson()), [3, 0, 4, 1])
        @test (Exponential(2.0) | counts) == (Gamma(1, 2.0) | counts)
        @test (Exponential(λ = 0.5) | counts) == Gamma(k = 9.0, λ = 4.5)
        @test logdensityof(Exponential(2.0) ▷ Poisson, 3) ≈ logdensityof(Gamma(1.0, 2.0) ▷ Poisson, 3)
        coins = suffstat(iid(Bernoulli()), [true, false, true])
        @test (Uniform() | coins) == Beta(3.0, 2.0)
        @test (Arcsine() | coins) == Beta(2.5, 1.5)
        @test logdensityof(Uniform() ▷ Bernoulli, true) ≈ log(0.5)
        for prior in (Normal(), Uniform(0.0, 3.0), Beta(2.0, 3.0), StudentT(3.0))
            @test_throws "no formula" prior | counts
        end
    end

    @testset "LogitNormal CDFs at signed zero" begin
        for d in (LogitNormal(), LogitNormal(μ_logit = -3.0, σ_logit = 0.1)), T in (Float64, Float32)
            mz, pz, half = -zero(T), zero(T), T(0.5)
            @test smf(d, mz) == zero(T)
            @test csmf(d, mz) == one(T)
            @test logsmf(d, mz) == T(-Inf)
            @test logcsmf(d, mz) == zero(T)
            @test smf(d, mz, pz) == zero(T)
            @test smf(d, pz, mz) == zero(T)
            @test smf(d, mz, half) == smf(d, pz, half)
        end
    end

    @testset "Unbound type parameters" begin
        @test isempty(Test.detect_unbound_args(MeasureTheory))
    end
end
