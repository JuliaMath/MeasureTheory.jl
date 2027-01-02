# Independent reference values for tails that lose precision in a subtraction.
module NumericTails

using Test
using Random: Xoshiro
using MeasureTheory
using MeasureBase: smf, csmf, logsmf, logcsmf, invsmf, invcsmf, invlogcsmf
using MeasureBase: logdensityof, densityof, insupportof, logdensities, logdensity_rel
using ForwardDiff
using MeasureTheory.SpecialFunctions: erfc, loggamma

@testset "Numerical tails" begin
    @testset "Pareto quantiles near the lower endpoint and beyond exp's range" begin
        # exp(-l/k) rounds to one. The correctly rounded quantile is one
        # representable number above the lower endpoint in both cases.
        for (k, a, l) in ((9016.019142720255, nextfloat(0.05), -1.000000000000001e-12),
                         (1f4, nextfloat(0.05f0), -5f-4))
            d = Pareto(k, a)
            x = invlogcsmf(d, l)
            ref = typeof(a)(BigFloat(a) * exp(-BigFloat(l) / BigFloat(k)))
            @test x === ref === nextfloat(a)
            @test -ForwardDiff.derivative(y -> logcsmf(d, y), x) ≈ k / x
            @test -ForwardDiff.derivative(q -> invlogcsmf(d, q), l) ≈ x / k
            @test invlogcsmf(d, zero(l)) === a
        end
        # With a small enough scale the final product still fits.
        for (a, l) in ((1e-300, -720.), (nextfloat(0.), -1440.), (1f-30, -95f0))
            d = Pareto(one(a), a)
            x = invlogcsmf(d, l)
            ref = typeof(a)(BigFloat(a) * exp(-BigFloat(l)))
            @test x isa typeof(a)
            @test x ≈ ref rtol = 8eps(typeof(a))
            @test logcsmf(d, x) ≈ l
        end
    end

    @testset "Integer locations and observations" begin
        # All of these have the same standard coordinates, including the
        # variance and precision forms that don't go through an affine map.
        for μ in (0x02, typemax(Int))
            xs = [μ - typeof(μ)(2), μ - one(μ), μ]
            for d in (Normal(μ, 1.0), Normal(; μ), Normal(; μ, λ = 1), Normal(; μ, τ = 1),
                      Normal(; μ, σ² = 1), Normal(; μ, logσ = 0), affine((; μ), Normal()))
                for f in (logdensityof, smf, csmf, logsmf, logcsmf)
                    @test f(d, first(xs)) ≈ f(Normal(), -2.0)
                end
                @test logdensities(d, xs) ≈ logdensities(Normal(), [-2.0, -1.0, 0.0])
            end
        end
        a, b = typemin(Int), typemax(Int)
        @test logdensity_rel(Normal(b, 1), Normal(b - 1, 1), b) ≈ 0.5
        @test logdensityof(Normal(a, 1), b) ≈ logdensityof(Normal(), float(b) - float(a))
        @test logdensityof(Normal(), b) ≈ logdensityof(Normal(), float(b))
        @test logdensityof(Normal(λ = 0x02), 0xff) ≈ logdensityof(Normal(λ = 2.0), 255.0)
        @test logdensityof(Laplace(), 0xff) ≈ logdensityof(Laplace(), 255.0)
        @test logdensityof(VonMises(0x02, UInt(2)), 0x00) ≈ logdensityof(VonMises(2.0), -2.0)
        @test logdensityof(VonMises(b, 0x14), b - 1) ≈ logdensityof(VonMises(20.0), -1.0)
        @test inverse(AffineTransform((μ = 0x02,)))(0x00) == -2
        for f in (logdensityof, smf, csmf)
            @test f(StudentT(3, 0x02, 1), 0x00) ≈ f(StudentT(3), -2.0)
            @test f(Frechet(2, b - 2, 1), b - 1) ≈ f(Frechet(2), 1.0)
            d = DiscreteLaplace(μ = 2, σ = 1.0)
            @test f(d, UInt(0)) ≈ f(d, 0)
        end
        d = MvNormal(μ = UInt8[2, 3])
        @test logdensityof(d, UInt8[0, 2]) ≈ logdensityof(Normal()^2, [-2.0, -1.0])
        @test logdensities(d, UInt8[0 2; 2 3]) ≈ logdensities(Normal()^2, [-2.0 0.0; -1.0 0.0])
    end

    @testset "Nonfinite shapes" begin
        for d in (StudentT(Inf), Beta(Inf, 1.0), Beta(1.0, Inf), SnedecorF(2.0, Inf),
                  Gamma(Inf), SkewNormal(NaN), SkewNormal(Inf), SkewNormal(-Inf))
            @test isnan(invsmf(d, 0.3))
            @test isnan(invcsmf(d, 0.3))
        end
    end

    @testset "Inverse Gaussian upper tail around the mean" begin
        # Evaluate the difference of the two normal tails in high precision.
        # Even for x ≤ μ = 1, their difference can be much smaller than eps().
        for λ in (1e-34, 1e-14, 0.5, 1.0), x in (0.5, 1.0, 2.0)
            d = InverseGaussian(1.0, λ)
            s = sqrt(BigFloat(λ) / (2x))
            correction = exp(2 * BigFloat(λ)) * erfc(s * (x + 1)) / 2
            q = erfc(s * (x - 1)) / 2 - correction
            @test csmf(d, x) ≈ q rtol = 2e-13
            @test logcsmf(d, x) ≈ log(q) rtol = 2e-13
            @test logsmf(d, x) ≈ log1p(-q) rtol = 2e-13
            @test invcsmf(d, Float64(q)) ≈ x rtol = 2e-12
            @test ForwardDiff.derivative(z -> csmf(d, z), x) ≈ -densityof(d, x) rtol = 2e-12
            dμ = ForwardDiff.derivative(μ -> csmf(InverseGaussian(μ, λ), x), 1.0)
            @test dμ ≈ 2λ * correction rtol = 2e-12
        end
        # λ / μ underflows, but the leading term √(2λ / πμ) is representable.
        d = InverseGaussian(1e100, 1e-240)
        q = sqrt(2 / π) * 1e-170
        @test csmf(d, 1e100) ≈ q rtol = 2e-13
        @test invcsmf(d, q) ≈ 1e100 rtol = 2e-12
        λmin = nextfloat(0.0)
        dλ = ForwardDiff.derivative(λ -> csmf(InverseGaussian(1.0, λ), 1.0), λmin)
        @test dλ ≈ inv(sqrt(2π) * sqrt(λmin)) rtol = 2e-13
        d32 = InverseGaussian(1f0, 5f-7)
        @test csmf(d32, 0.5f0) ≈ csmf(InverseGaussian(1.0, 5e-7), 0.5) rtol = eps(Float32)
    end

    @testset "Inverse Gaussian far beyond the mean" begin
        # x / μ overflows, and subtracting the normal tails loses over 1000 bits.
        setprecision(BigFloat, 1536) do
            for (μ, x) in ((1e-10, 1e299), (1e-10, 1e300), (1e-20, 1e289), (1e-20, 1e290))
                λ = 1e-320
                d = InverseGaussian(μ, λ)
                m, l, t = BigFloat.((μ, λ, x))
                s = sqrt(l / (2t))
                a, b = s * (t / m - 1), s * (t / m + 1)
                # The last probability has binary exponent -7213395945, outside
                # MPFR's range on Windows. Its log was computed with the same
                # 1536-bit erfc formula on Linux, from the exact Float64 inputs.
                logq = if x == 1e290
                    BigFloat("-4999945061.453505963793265078981166567500907631")
                else
                    log((erfc(a) - exp(2l / m) * erfc(b)) / 2)
                end
                @test csmf(d, x) ≈ Float64(exp(logq)) atol = 2nextfloat(0.0)
                @test logcsmf(d, x) ≈ logq rtol = 2e-14
                @test invlogcsmf(d, Float64(logq)) ≈ x rtol = 2e-12
                logpdf = log(s / (sqrt(big(π)) * t)) - a^2
                @test logdensityof(d, x) ≈ logpdf rtol = 2e-14
                dx = ForwardDiff.derivative(z -> logcsmf(d, z), x)
                @test dx ≈ -exp(logpdf - logq) rtol = 2e-11
            end
        end
        # Subtracting the log density and log tail can lose the Newton slope.
        for (μ, λ, x) in ((1e-20, 1e-320, 1e297), (1e-10, 1e-304, 1e299), (1.0, 1.0, 1e17))
            d = InverseGaussian(μ, λ)
            lq = logcsmf(d, x)
            @test invlogcsmf(d, lq) ≈ x rtol = 2e-12
            slope = ForwardDiff.derivative(t -> logcsmf(d, t), x)
            @test slope * ForwardDiff.derivative(l -> invlogcsmf(d, l), lq) ≈ 1 rtol = 2e-12
        end
        # Even if x / μ fits, the scaled tail difference can underflow.
        @test logcsmf(InverseGaussian(1e-10, 1e-240), 1e297) ≈ -5e76 rtol = 2e-14
    end

    @testset "BetaPrime variance near the boundary" begin
        for T in (Float32, Float64)
            # The first case came from the Float32 property test. In the
            # second, ν + 1 rounds to 2 even though the variance is finite.
            for ν in (T(1.0000041651983247), nextfloat(one(T)))
                μ = T(0.3) / ν
                d = BetaPrime(; μ, ν)
                α, β = BigFloat(μ) * BigFloat(ν), BigFloat(ν) + 1
                v = α * (α + β - 1) / ((β - 2) * (β - 1)^2)
                @test var(d) isa T
                @test std(d) isa T
                @test var(d) ≈ T(v) rtol = 4eps(T)
                @test std(d) ≈ T(sqrt(v)) rtol = 4eps(T)
                ∂μ = ForwardDiff.derivative(t -> var(BetaPrime(μ = t, ν = ν)), μ)
                ∂ν = ForwardDiff.derivative(t -> var(BetaPrime(μ = μ, ν = t)), ν)
                @test ∂μ ≈ (1 + 2μ) / (ν - 1) rtol = 4eps(T)
                @test ∂ν ≈ -T(v) / (ν - 1) rtol = 4eps(T)
            end
            for ν in (prevfloat(one(T)), one(T))
                d = BetaPrime(μ = T(0.3), ν = ν)
                @test var(d) === T(Inf)
                @test std(d) === T(Inf)
            end
        end
        # Here d(var)/dν overflows, while d(std)/dν is finite.
        for T in (Float16, Float32, Float64)
            μ, ν = sqrt(floatmax(T) * eps(T)) / 4, nextfloat(one(T))
            σ = std(BetaPrime(; μ, ν))
            ∂ν = ForwardDiff.derivative(t -> std(BetaPrime(μ = μ, ν = t)), ν)
            @test isfinite(σ)
            @test ∂ν ≈ -σ / (2 * (ν - 1)) rtol = 8eps(T)
            ∂μ = ForwardDiff.derivative(t -> var(BetaPrime(μ = t, ν = ν)), μ)
            @test ∂μ ≈ (1 + 2μ) / (ν - 1) rtol = 8eps(T)

            # Dividing a subnormal α by β - 1 first loses precision in μ.
            α = floatmin(T) * sqrt(eps(T))
            β = T(2) + sqrt(eps(T)) / 2
            a, b = BigFloat(α), BigFloat(β)
            v = a * (a + b - 1) / ((b - 2) * (b - 1)^2)
            @test var(BetaPrime(α, β)) ≈ T(v) rtol = 4eps(T)
            @test std(BetaPrime(α, β)) ≈ T(sqrt(v)) rtol = 4eps(T)
        end
        # Squaring a large denominator used to lose the derivative in ForwardDiff 0.10.
        @test ForwardDiff.derivative(t -> var(BetaPrime(μ = 1e75, ν = t)), 1e200) ≈ -1e-250
        ∂β = ForwardDiff.derivative(t -> std(BetaPrime(1e200, t)), 1e200)
        @test ∂β ≈ -1.25 * sqrt(2.0) * 1e-300
        μ, ν = nextfloat(0.0), 1 + 35eps()
        ∂ν = ForwardDiff.derivative(t -> var(BetaPrime(μ = μ, ν = t)), ν)
        @test ∂ν ≈ -μ / (ν - 1)^2 rtol = 4eps()
        @test var(BetaPrime(3, 4)) === 1.0
        @test ForwardDiff.gradient(p -> var(BetaPrime(p...)), [3.0, 4.0]) ≈ [0.5, -1.0]
        @test ForwardDiff.gradient(p -> std(BetaPrime(p...)), [3.0, 4.0]) ≈ [0.25, -0.5]
        @test var(BetaPrime(1e200, 1e200)) ≈ 2e-200
        @test var(BetaPrime(μ = 1e200, ν = 1e100)) ≈ 1e300
        # A standard deviation can be representable even if its square is not.
        @test std(BetaPrime(1e-300, 1e100)) ≈ 1e-250
        @test std(BetaPrime(μ = 1e200, ν = 2.0)) ≈ 1e200
    end

    @testset "Imbalanced beta shapes" begin
        # The minimum of n uniforms has the Beta(1, n) distribution.
        for n in (10_000, 10^12)
            d = OrderStatistic(Uniform(0f0, 1f0), n, 1)
            x = @inferred invsmf(d, 0.7f0)
            @test x isa Float32
            @test x ≈ -expm1(log1p(-0.7) / n)
        end
        for d in (StudentT(1e10), StudentT(1e18), Beta(0.1, 1e10), Beta(0.1, 1e18),
                  SnedecorF(1.0, 1e18), SnedecorF(1e18, 1.0))
            for p in (1e-10, 0.1, 0.5)
                @test smf(d, invsmf(d, p)) ≈ p rtol = 1e-11
                @test csmf(d, invcsmf(d, p)) ≈ p rtol = 1e-11
            end
            for p in (0.1, 0.9)
                slope = ForwardDiff.derivative(q -> invsmf(d, q), p)
                @test slope * densityof(d, invsmf(d, p)) ≈ 1 rtol = 1e-10
            end
        end
        # With first shape 1, the upper tail is (1-x)^b. In particular the
        # shape derivative must survive even if 1-x rounds to 1.
        for p in (0.1, 0.5, 0.9, 1 - 1e-10)
            b = 1e18
            q(t) = invsmf(Beta(1.0, t), p)
            @test q(b) ≈ -expm1(log1p(-p) / b) rtol = 1e-12
            @test ForwardDiff.derivative(q, b) ≈ exp(log1p(-p) / b) * log1p(-p) / b^2 rtol = 1e-11
        end
        @test logdensityof(StudentT(typemax(Int)), 2.0) ≈ logdensityof(Normal(), 2.0)
        for p in (1e-80, 0.1, 0.4)
            @test invsmf(StudentT(1e18), p) ≈ invsmf(Normal(), p) rtol = 1e-12
        end
        for x in (0.1, 1.0, 10.0)
            @test logdensityof(SnedecorF(1e18, 1.0), x) ≈
                  logdensityof(SnedecorF(1.0, 1e18), inv(x)) - 2log(x) atol = 1e-12
        end
    end

    @testset "F densities near one" begin
        for (a, b) in ((1e10, 1e10), (1e12, 1e12), (1e10, 1e12)), x in (1.0, 1 + 0.3 / sqrt(a), 0.1, 10.0)
            α, β = big(a) / 2, big(b) / 2
            r = x * α / β
            ℓ = α * log(r) - (α + β) * log1p(r) - log(big(x)) + loggamma(α + β) - loggamma(α) - loggamma(β)
            @test logdensityof(SnedecorF(a, b), x) ≈ ℓ rtol = 1e-12 atol = 1e-12
        end
    end

    @testset "Scaled inverse chi-squared" begin
        small = ScaledInvChiSq(0.3, 0.05000000000000001)
        x = floatmax(Float64)
        @test insupportof(small, x)
        @test isfinite(logdensityof(small, x))
        @test only(logdensities(small, [x])) ≈ logdensityof(small, x)
        d, s = ScaledInvChiSq(10.0, 1e308), InverseGamma(5.0, 5.0)
        @test logdensityof(d, 1e308) ≈ logdensityof(s, 1.0) - log(1e308)
        @test smf(d, 1e308) ≈ smf(s, 1.0)
        @test invsmf(d, 0.5) / 1e308 ≈ invsmf(s, 0.5)
    end

    @testset "Draws at the machine integer limit" begin
        n = typemax(Int)
        xs = rand(Xoshiro(42), Binomial(n, 0.5)^20)
        @test all(x -> abs(x - n / 2) < 10sqrt(n), xs)
        @test !allequal(xs)
        for d in (Hypergeometric(n, 1, 2), Hypergeometric(1, n, 2), Hypergeometric(n, 1, n))
            @test all(x -> insupportof(d, x), rand(Xoshiro(42), d^20))
        end
    end

    @testset "Probabilities with large counts" begin
        # Direct factorials in log space with enough precision to absorb cancellation.
        lg(x) = loggamma(BigFloat(x))
        choose(n, k) = lg(n + 1) - lg(k + 1) - lg(n - k + 1)
        for (s, f, n, k) in ((10, 10^9, 10^8, 1), (10, 10^12, 10^11, 0),
                             (10^6, 10^12, 10^9, 1000), (100, 10^7, 10^6, 10))
            d = Hypergeometric(s, f, n)
            ℓ = choose(s, k) + choose(f, n - k) - choose(s + f, n)
            @test logdensityof(d, k) ≈ ℓ atol = 2e-12
            @test smf(d, k) - smf(d, k - 1) ≈ exp(ℓ) rtol = 5e-11
        end
        for (n, a, b, k) in ((10^6, 0.1, 1e4, 1), (10^7, 10.0, 20.0, 3333333), (10^6, 1e4, 0.1, 10^6))
            α, β = BigFloat(a), BigFloat(b)
            ℓ = choose(n, k) + lg(α + k) + lg(β + n - k) - lg(α + β + n) - lg(α) - lg(β) + lg(α + β)
            @test logdensityof(BetaBinomial(n, a, b), k) ≈ ℓ atol = 2e-12
        end
    end
end

end # module
