# Values that are known from a formula or from arithmetic with many digits, at points where rounding is a problem. Most of
# these were wrong before version 0.20.

using MeasureTheory, MeasureBase, Test, Random
import ForwardDiff
using MeasureBase: csmf, logsmf, logcsmf, invcsmf, invlogsmf, invlogcsmf, transport_to, StdNormal
using Random: Xoshiro

@testset "Known values" begin
    @testset "Tails: $f($d, $x)" for (f, d, x, y) in (
        (smf, Cauchy(), -1e17, 3.183098861837907e-18),
        (smf, Cauchy(), -1e10, 3.183098861837907e-11),
        (invsmf, Cauchy(), 1e-20, -3.183098861837907e19),
        (invsmf, HalfCauchy(1.0), 1e-20, 1.5707963267948966e-20),
        (csmf, Poisson(3.0), 2, 1 - 8.5 * exp(-3)),
        (csmf, Uniform(), 0.3, 0.7),
        (logcsmf, Gumbel(), 1.0, log(-expm1(-exp(-1)))),
        (logcsmf, Exponential(), 1000.0, -1000),
        (logcsmf, Laplace(), 1000.0, -1000 - log(2)),
        (logsmf, Laplace(), -1000.0, -1000 - log(2)),
        (logcsmf, Weibull(2.0), 40.0, -1600),
        (logcsmf, Rayleigh(), 60.0, -1800),
        (logsmf, Frechet(2.0), 0.01, -10_000),
        (logcsmf, Pareto(3.0), 1e200, -600 * log(10)),
        (logcsmf, Lomax(3.0), 1e200, -600 * log(10)),
        (logcsmf, LogLogistic(5.0), 1e100, -500 * log(10)),
        (logsmf, Gumbel(), -10.0, -exp(10)),
        (invlogcsmf, Exponential(), -1000.0, 1000),
        (invlogsmf, Logistic(), -800.0, -800),
        # Close to zero, the CDF of `Beta(a, b)` is `x^a / (a B(a, b))`
        (invsmf, Beta(0.01, 0.02), 1e-3, 3.9368066119440163e-283),
        (invsmf, StudentT(1.0), 1e-100, -inv(π * 1e-100)),
        (smf, DiscreteUniform(2^60, 2^60 + 10), 2^60 + 5, 6 / 11),
        (invsmf, DiscreteUniform(typemax(Int) - 10, typemax(Int)), 0.99, typemax(Int)),
        # `|x|` is nearly uniform on `[0, 1]`: the CDF is `(1 + x / Γ(1 + 1 / β)) / 2`
        (smf, GeneralizedNormal(1000.0), 0.4, 0.7001153119489988),
        (invsmf, GeneralizedNormal(1000.0), 0.7001153119489988, 0.4),
    )
        @test f(d, x) ≈ y rtol = 1e-12
    end
    @test transport_to(StdNormal(), StudentT(0.1))(transport_to(StudentT(0.1), StdNormal())(-6.0)) ≈ -6

    @testset "Quantiles for tiny probabilities" begin
        for d in (GeneralizedNormal(1.5), Gamma(1.1), StudentT(1.5), Beta(1.5, 0.7)), l in (-250, -280, -300)
            @test smf(d, invsmf(d, exp10(l))) ≈ exp10(l) rtol = 1e-10
        end
        for d in (GeneralizedNormal(1.5), Gamma(2 / 3), Gamma(0.05))
            @test csmf(d, invcsmf(d, 1e-250)) ≈ 1e-250 rtol = 1e-10
            @test logcsmf(d, invlogcsmf(d, -3000.0)) ≈ -3000 rtol = 1e-10
        end
    end

    @testset "Densities: $d at $x" for (d, x, ℓ) in (
        (iid(Normal(0.0, 1e200)), [1e200], -0.5 - log(2π) / 2 - 200 * log(10)),
        (iid(Normal(0.0, 1e-170)), [1e-170], -0.5 - log(2π) / 2 + 170 * log(10)),
        (iid(Normal(0.0f0, 1.0f20)), [1.0f20], -0.5f0 - log(2.0f0π) / 2 - log(1.0f20)),
        (iid(Beta(β = 1e18)), [1e-18], 18 * log(10) - 1),
        (iid(Beta(β = 1e10)), fill(1e-10, 4), 40 * log(10) + 4 * (1e10 - 1) * log1p(-1e-10)),
        (iid(Beta(α = 1e10)), fill(1 - 2.0^-33, 4), 40 * log(10) + 4 * (1e10 - 1) * log1p(-2.0^-33)),
        (Multinomial(3, [1.0, 1.0, 2.0]), [1, 1, 1], log(6 / 32)),
        (NegativeBinomial(r = 1e15, λ = 1.0), 1, -1.0),
        (BetaBinomial(10, 1e12, 1e12), 5, -1.4020427180905297),
        # `(α + d) (α + 2d) (1 - d) / ((α + 1) (α + 2) (α + 3))`
        (DirichletProcess(1e15), [1, 2, 1, 3], -15 * log(10)),
        (PitmanYorProcess(1e15, 0.5), [1, 2, 1, 3], -15 * log(10) - log(2)),
        (PitmanYorProcess(0.01, 0.9), [1, 2, 1, 3], log(0.91 * 1.81 * 0.1 / (1.01 * 2.01 * 3.01))),
        (StickBreaking(1e14) ▷ (iid ∘ Categorical), [1, 1], log(2) - 28 * log(10)),
        (VonMises(0.0, 1e10), 0.0, log(1e10 / 2π) / 2 - 1 / 8e10),
    )
        @test logdensityof(d, x) ≈ ℓ rtol = max(1e-13, 4eps(typeof(ℓ)))
    end

    @testset "The density of $d falls like x^-$n" for (d, n) in (
        (Cauchy(), 2), (Cauchy(1.0, 2.0), 2), (HalfCauchy(2.0), 2), (StudentT(3.0), 4), (StudentT(3.0, 1.0, 2.0), 4),
        (Pareto(3.0), 4), (Lomax(3.0), 4), (LogLogistic(2.0), 3), (InverseGamma(2.0), 3), (BetaPrime(2.0, 3.0), 4),
    )
        for x in (1e100, 1e153, 1e200)
            @test logdensityof(d, x) - logdensityof(d, 1e100x) ≈ 100 * n * log(10) rtol = 1e-12
            @test ForwardDiff.derivative(t -> logdensityof(d, t), x) * x ≈ -n rtol = 1e-12
        end
    end

    # The tails here are too small for a `Float64`
    @testset "The derivative of $f($d, $x)" for (f, d, x) in (
        (logcsmf, Gamma(2.0), 800.0), (logsmf, Gamma(3.0), 1e-120), (logsmf, Gamma(1e4), 3e3), (logcsmf, Gamma(1e4), 2e4),
        (logcsmf, ChiSq(3.0), 1e5), (logsmf, InverseGamma(2.0, 1.5), 1e-5), (logsmf, Beta(50.0, 2.0), 1e-9),
        (logcsmf, Beta(2.0, 500.0), 0.9), (logcsmf, SnedecorF(4.0, 300.0), 1e6), (logcsmf, StudentT(3.0), 1e120),
        (logcsmf, Normal(), 50.0), (logsmf, SkewNormal(2.0), -30.0), (logcsmf, InverseGaussian(1.0, 2.0), 900.0),
    )
        tail = f(d, x)
        y = ForwardDiff.Dual(x, 1.0)
        @test -Inf < tail < -745
        @test ForwardDiff.value(f(d, y)) == tail
        @test abs(ForwardDiff.partials(f(d, y), 1)) ≈ exp(logdensityof(d, x) - tail) rtol = 1e-9
    end

    @testset "expected_distinct" begin
        @test expected_distinct(PitmanYorProcess(1e10, 0.5), 10) ≈ 10 rtol = 1e-9
        @test expected_distinct(DirichletProcess(1e15), 10) ≈ 10 rtol = 1e-13
        for α in (0.0, 0.3, 50.0, 1e3, 1e12), d in (0.0, 1e-9, 0.5, 0.95), n in (1, 2, 99, 10^4)
            proc = iszero(d) ? DirichletProcess(α) : PitmanYorProcess(α, d)
            clusters = foldl((k, i) -> k + (α + d * k) / (α + i), big.(1:(n - 1)); init = big(1.0))
            @test expected_distinct(proc, n) ≈ Float64(clusters) rtol = 1e-13
        end
    end

    @testset "Moments" begin
        # The variance approaches 1/2 as `1/2 - 1/(8ν)`
        @test var(Chi(9000.0f0)) ≈ 0.5f0 - 1.0f0 / 72000 rtol = 1e-5
        @test var(Chi(1000.0f0)) ≈ 0.499875f0 rtol = 1e-5
        @test var(Weibull(1.0f5)) ≈ π^2 / 6 * 1e-10 rtol = 1e-4
        @test mean(BetaPrime(2.0, 0.5)) == mean(SnedecorF(2.0, 1.5)) == Inf
        for (d, d64) in (
            (Kumaraswamy(1000.0f0, 1000.0f0), Kumaraswamy(1000.0, 1000.0)),
            (LogLogistic(1000.0f0), LogLogistic(1000.0)),
            (Frechet(1000.0f0), Frechet(1000.0)),
            (Frechet(2.0002f0), Frechet(Float64(2.0002f0))),
            (LogLogistic(2.0002f0), LogLogistic(Float64(2.0002f0))),
        )
            @test var(d) isa Float32
            @test var(d) ≈ var(d64) rtol = 1e-4
        end
        @test var(LogLogistic(1000.0)) ≈ π^2 / 3 * 1e-6 rtol = 1e-5
        @test var(Frechet(1e5)) ≈ π^2 / 6 * 1e-10 rtol = 1e-4
    end

    @testset "Draws don't pile up at an end of the support" begin
        draws(d, T = Float64) = (rng = Xoshiro(1); [rand(rng, T, d) for _ in 1:10^4])
        for x in (draws(GeneralizedNormal(1000.0)), rand(Xoshiro(1), GeneralizedNormal(1000.0)^10^4), draws(GeneralizedNormal(50.0f0), Float32))
            @test !any(iszero, x)
            @test count(<(0.5), abs.(x)) ≈ 5000 atol = 300
        end
        for d in (Gamma(0.01), Gamma(0.05f0), Beta(0.01, 0.01), InverseGamma(0.01)), T in (Float32, Float64)
            @test all(x -> insupportof(d, x), draws(d, T))
        end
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

    @testset "Moments of $d" for (d, m, v) in (
        (HalfNormal(2.0), 2 * sqrt(2 / π), 4 * (1 - 2 / π)),
        (HalfLaplace(2.0), 2, 4),
        (HalfLogistic(2.0), 4 * log(2), 4 * (π^2 / 3 - 4 * log(2)^2)),
        (HalfStudentT(3.0, 2.0), 4 * sqrt(3) / π, 4 * (3 - 12 / π^2)),
        (HalfStudentT(1.5, 2.0), 4.088819775464324, Inf),
        (HalfStudentT(1.0, 2.0), Inf, Inf),
        (HalfCauchy(2.0), Inf, Inf),
        (HalfGeneralizedNormal(2.0, 3.0), 3 / sqrt(π), 9 * (1 / 2 - 1 / π)),
        (Cauchy(1.0, 2.0), NaN, NaN),
    )
        @test isequal(mean(d), float(m)) || isapprox(mean(d), m; rtol = 1e-12)
        @test isequal(var(d), float(v)) || isapprox(var(d), v; rtol = 1e-12)
        @test isequal(std(d), sqrt(v)) || isapprox(std(d), sqrt(v); rtol = 1e-12)
    end

    @testset "Moments that aren't known" begin
        for f in (mean, var, std)
            @test_throws "not known analytically" f(LKJCholesky(3, 2.0))
            @test f(HalfNormal(2.0f0)) isa Float32
        end
    end

    # SpecialFunctions' incomplete beta function can be 0 for probabilities below 1e-243, and the inverses of the incomplete
# gamma and beta functions can be far off, throw an error, or take a minute
@testset "Probabilities close to the smallest number" begin
    d = NegativeBinomial(25.7078, 0.21451)
    @test csmf(d, 485) ≈ csmf(d, 486) + densityof(d, 486) rtol = 1e-11
    @test csmf(d, 486) ≈ 5.384694152627486e-287 rtol = 1e-11
    @test csmf(d, 519) ≈ 2.2630257548070414e-308 rtol = 1e-11
    @test invcsmf(d, 2.2648e-308) == 519
    tails = ((smf, invsmf, logsmf, invlogsmf), (csmf, invcsmf, logcsmf, invlogcsmf))
    @testset "$d" for d in (
        Beta(34.0, 660.0), BetaPrime(660.0, 34.0), SnedecorF(30.0, 800.0), StudentT(3.0), StudentT(200.0),
        Gamma(25.0), Gamma(1150.0), InverseGamma(25.0, 2.0), Chi(50.0), GeneralizedNormal(3.0),
        Poisson(700.0), Poisson(3.0), Binomial(2000, 0.3), NegativeBinomial(300.0, 0.6), BetaBinomial(1000, 300.0, 200.0),
    )
        for (F, invF, logF, invlogF) in tails, l in (-708.0, -706.0, -700.0, -660.0, -600.0, -300.0)
            x = invlogF(d, l)
            isfinite(x) && !(0 < abs(x) < 1e-300) || continue
            @test F(d, x) ≈ exp(logF(d, x)) rtol = 1e-9
            if x isa AbstractFloat
                insupportof(d, x) && @test logF(d, x) ≈ l rtol = 1e-9
                @test invF(d, exp(l)) ≈ x rtol = 1e-9
            else
                @test invF(d, F(d, x)) == x
            end
        end
    end
end

@testset "Far tails with huge parameters" begin
    # From continued fractions with 512 bits. `x` has a rounding error, which costs about `atol` here.
    for (k, x, l) in (
        (1e6, 1.037e6, -672.6013652173214), (1e9, 1.0010119288512539e9, -516.0405064942379),
        (1e12, 1.00005e12, -1254.7896960551589), (1e15, 1.0000012649110641e15, -804.6077674689136),
    )
        @test logcsmf(Gamma(k), x) ≈ l atol = 1e-14 * sqrt(k)
        l > -700 && @test csmf(Gamma(k), x) ≈ exp(l) rtol = 1e-12 + 1e-14 * sqrt(k)
    end
    for (k, x, l) in (
        (1e6, 963000.0, -706.3977427221753), (1e9, 9.989880711487461e8, -516.7313150457057),
        (1e12, 9.9995e11, -1254.873029348681), (1e15, 9.999987350889359e14, -804.6091167058049),
    )
        @test logsmf(Gamma(k), x) ≈ l atol = 1e-14 * sqrt(k)
    end
    for (α, β, x, l) in (
        (1e6, 1e6, 0.48868629432944133, -516.5165086280824), (1e9, 3e9, 0.24976037138112145, -617.236248530125),
        (1e12, 2e12, 0.3333224467122543, -804.6171516191843),
    )
        @test logsmf(Beta(α, β), x) ≈ l atol = 1e-13 * sqrt(α)
        @test logcsmf(Beta(β, α), 1 - x) ≈ l atol = 1e-13 * sqrt(α)
    end
    # The t distribution with many degrees of freedom is close to a normal one
    for ν in (1e12, 6.740756647674904e15, 1e18), x in (20.0, 30.228538513183594, 37.0, 100.0)
        @test logcsmf(StudentT(ν), x) ≈ logcsmf(Normal(), x) atol = 1e-9 + x^4 / ν
    end
    @test csmf(StudentT(6.740756647674904e15), 30.228538513183594) ≈ 4.995397454164784e-201 rtol = 1e-9
end

@testset "Derivatives and numbers of Float32 far out" begin
    # The probability here is a normal number, but its derivative would underflow
    for d in (StudentT(2.03), StudentT(2.03, -10.0, 0.05)), l in (-500.0, -600.0, -700.0, -709.09)
        x = invlogsmf(d, l)
        @test ForwardDiff.derivative(x -> logsmf(d, x), x) ≈ exp(logdensityof(d, x) - logsmf(d, x)) rtol = 1e-9
    end
    # The derivative of a quantile at the median, where the probability of being closer to zero is 0
    @test ForwardDiff.derivative(z -> invsmf(GeneralizedNormal(2.0), z), 0.5) ≈ sqrt(π) rtol = 1e-9
    for d in (NegativeBinomial(1.0, 0.01), NegativeBinomial(2.5, 0.01), Poisson(3.0), Geometric(0.3)), k in (1e300, floatmax())
        @test (smf(d, k), csmf(d, k)) == (1, 0)
        @test logcsmf(d, k) < -1e297
    end
    # A level that's smaller than `floatmin(Float32)`
    @test invsmf(Gamma(2.0f0), 1.0f-40) ≈ 1.4142098f-20
    @test invcsmf(Gamma(2.0f0), 1.0f-40) ≈ 96.68516f0
    @test invcsmf(Gamma(0.5f0), 1.0f-40) ≈ 89.27963f0
end

@testset "Derivatives at a median of ±0.0: $d" for d in
                                                  (Laplace(), Cauchy(), StudentT(3.0), GeneralizedNormal(1.5), Logistic(), Normal())
    D = ForwardDiff.derivative
    f = densityof(d, 0.0)
    for x in (0.0, -0.0)
        @test D(x -> smf(d, x), x) ≈ f
        @test D(x -> csmf(d, x), x) ≈ -f
        @test D(x -> logsmf(d, x), x) ≈ 2 * f
        for a in (-1.0, 1.0)
            @test D(x -> smf(d, a, x), x) ≈ f
            @test D(x -> smf(d, x, a), x) ≈ -f
        end
    end
    @test D(p -> invsmf(d, p), 0.5) ≈ inv(f)
    @test D(p -> smf(d, invsmf(d, p)), 0.5) ≈ 1
end

@testset "Quantiles of intervals reach the mass of the interval" begin
    # Rounding can make the two tails at a point add up to slightly more or less than one
    d = Categorical(logp = [-306.908, -306.908])
    @test smf(d, 1) == csmf(d, 1) == 0.5
    for w in ([0.3, 0.4, 0.3], [0.1, 0.2, 0.3], [0.7, 0.1, 0.1], fill(0.1, 3)), c in (0.0, -306.908, 1e3), d in (Categorical(w), Categorical(logp = log.(w) .+ c))
        for a in 0:3
            for b in 1:3
                # At level 0, the quantile is `a` itself
                iszero(a) || @test smf(d, a, invsmf(d, a, smf(d, a, b))) == smf(d, a, b)
            end
            @test invsmf(d, a, csmf(d, a)) == 3
            @test isnan(invsmf(d, a, csmf(d, a) + 1e-6))
            @test isnan(invsmf(d, a, -smf(d, a) - 1e-6))
        end
    end
end

@testset "Printing" begin
        sb = StickBreaking(2.0)
        atoms = rand(Xoshiro(1), DirichletProcess(2.0, Normal()))
        for (d, str) in (
            (sb ▷ StickBreakingDiscrete, "StickBreakingPredictive(sb = StickBreaking(2.0),)"),
            (sb ▷ (iid ∘ StickBreakingDiscrete), "StickBreakingIIDPredictive(StickBreaking(2.0))"),
            (MixtureProcess(Exponential, Normal(), DirichletProcess(1.0)),
                "MixtureProcess(Exponential, Normal(), DirichletProcess(α = 1.0,))"),
            (atoms, "AtomicMeasure($(atoms.sticks), $(atoms.atoms))"),
            (For(Poisson, 3), "For(Poisson, 3)"),
            (For(Normal, [0.5, 1.5], 1:2), "For(Normal, [0.5, 1.5], 1:2)"),
        )
            @test sprint(show, d; context = :displaysize => (24, 200)) == str
        end
    end

    @testset "A stick sequence is redrawn in place" begin
        seq = rand(Xoshiro(1), StickBreaking(2.0))
        for sb in (StickBreaking(50.0), StickBreaking(2.0, 0.3), StickBreaking(3.0) | getcounts([1, 3, 1]))
            @test Random.rand!(Xoshiro(2), seq, sb) === seq
            @test seq[1:100] == rand(Xoshiro(2), sb)[1:100]
        end
    end

    @testset "Equal measures and statistics have equal hashes" begin
        cv, longer = CountVector([1, 0, 2]), CountVector([1, 0, 2, 0])
        for (a, b) in (
            (StickBreaking(1.0), StickBreaking(1)), (StickBreaking(1.0) | cv, StickBreaking(1.0) | CountVector([1, 0, 2])),
            (DirichletProcess(1), DirichletProcess(1.0)), (DirichletProcess(1.0, Normal()), DirichletProcess(1.0, Normal())),
            (PitmanYorProcess(1.0, 0.5), PitmanYorProcess(1.0f0, 0.5f0)), (cv, longer),
            (Assignment([1, 2, 1]), Assignment([1, 2, 1])),
            (iid(Categorical([0.5, 0.5])), iid(Categorical([0.5, 0.5]))),
            (StickBreaking(1.0) ▷ Categorical, StickBreaking(1.0) ▷ Categorical),
            (StickBreaking(1.0) ▷ (iid ∘ Categorical), StickBreaking(1.0) ▷ (iid ∘ Categorical)),
            (MixtureProcess(Normal, Normal(), DirichletProcess(1.0)), MixtureProcess(Normal, Normal(), DirichletProcess(1.0))),
            (suffstat(iid(Categorical(3)), [1, 2]), suffstat(iid(Categorical(3)), [2, 1])),
            (suffstat(iid(Normal()), [1.0]), suffstat(iid(Normal()), [1.0f0])),
            (suffstat(iid(Beta(α = 1.0)), [1.0]), suffstat(iid(Beta(α = 1.0)), [1.0f0])),
            (Categorical([0.5, 0.5]), Categorical([0.5, 0.5])), (Normal(0, 1), Normal(0.0, 1.0)),
        )
            @test a == b && isequal(a, b) && hash(a) == hash(b) && length(Set([a, b])) == 1
        end
        @test suffstat(iid(Beta(α = 1.0)), [0.5]) != suffstat(iid(Beta(β = 1.0)), [0.5])
        @test DirichletProcess(1.0) != DirichletProcess(2.0) && Normal(0.0, 1.0) != Normal(μ = 0.0, λ = 1.0)
    end
end
