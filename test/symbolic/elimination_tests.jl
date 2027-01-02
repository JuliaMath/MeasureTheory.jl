module EliminationTests

using Test
using MeasureTheory, MeasureTheory.Symbolic
using MeasureTheory: BetaBinomial
using ForwardDiff

posterior(prior, likelihood, y) = simplify(normalize_measure(condition_measure(Joint(prior, likelihood), 2, y)))

function score(model; optimize = true)
    point = variable(:point)
    plan = compile_measure_logdensity(model, point; optimize)
    bound = bind_stages!(StagedRunner(plan))
    return x -> bound(; point = x)
end

@testset "A finite posterior mean survives extreme scale ratios" begin
    av, sv, tv, yv = variable.((:a, :s, :t, :y))
    template = posterior(Normal(0., sv), @λ(x -> Normal(av*x, tv)), yv)
    for (a, s, t, y) in (
        (1e-320, 1e200, 1e-200, 0.), (1e-320, 1e200, 1e-200, 1e-200),
        (1e300, 1e-160, 1e170, 1e300), (1e-200, 1e-200, 1e-300, 1e-300),
        (-1e-200, 1e-200, 1e-300, 1e-300),
    )
        gain(n) = big(a) * s * s / ((big(a)*s)^2 + big(t)^2 / n)
        expected = Float64(gain(1) * y)
        @test materialize(posterior(Normal(0., s), @λ(x -> Normal(a*x, t)), y)).μ ≈ expected
        @test materialize(template; a, s, t, y).μ ≈ expected
        batch = posterior(Normal(0., s), @λ(x -> Normal(a*x, t)^2), [y, y])
        @test materialize(batch).μ ≈ Float64(gain(2) * y)
        at_observation = z -> materialize(template; a, s, t, y = z*y).μ
        @test ForwardDiff.derivative(at_observation, 1.) ≈ expected
    end
    at_slope(z) = materialize(template; a = z, s = 2., t = 1., y = 3.).μ
    @test ForwardDiff.derivative(at_slope, 0.) ≈ 12
end

@testset "Inverting a Gaussian chain agrees with composing its inverses" begin
    y, z = variable.((:y, :z))
    prior = Normal(0.5, 1.2)
    k = @λ(x -> Normal(x, 0.35))
    l = @λ(x -> Normal(x, 0.65))
    inverse = posterior(prior, k, y)
    pushed = simplify(SymBind(prior, k))
    for obs in (1.8, z)
        mid = posterior(pushed, l, obs)
        composed = simplify(SymBind(mid, Lambda(y, inverse)))
        direct = posterior(prior, @λ(x -> Normal(x, hypot(0.35, 0.65))), obs)
        @test composed isa Dist
        if composed isa Dist
            env = Dict(z => 1.8)
            actual = materialize(composed, env)
            expected = materialize(direct, env)
            @test actual.μ ≈ expected.μ
            @test actual.σ ≈ expected.σ
            @test logdensityof(actual, 0.2) ≈ logdensityof(expected, 0.2)
        end
    end
    # The gain must be independent of the variable being integrated out.
    for nonlinear in (posterior(prior, k, y^2), posterior(prior, @λ(x -> Normal(y*x, 1.)), y))
        @test simplify(SymBind(Normal(), Lambda(y, nonlinear))) isa SymBind
    end
    # A conditional mean can depend on the outer variable through all three
    # locations. The linear map to the prior mean here is itself a marginal.
    m = simplify(SymBind(Normal(y, 2.), @λ(x -> Normal(2x + 1, 3.))))
    nested = posterior(m, @λ(x -> Normal(x + 3y, 5.)), 5y + 2)
    law = simplify(SymBind(prior, Lambda(y, nested)))
    @test law isa Dist
    if law isa Dist
        actual = materialize(law)
        # m = 2y + 1, the effective observation is 2y + 2, and the gain is 1/2.
        @test actual.μ ≈ 2*0.5 + 1.5
        @test actual.σ ≈ hypot(2*1.2, 5/sqrt(2))
    end
end

@testset "Gaussian translation cannot wrap an integer location" begin
    m = variable(:m)
    # A zero location exposes the shift itself, including its literal type.
    shifted = SymBind(Normal(0, 2), @λ(x -> Normal(x + 3, 1)))
    @test simplify(shifted) == tosym(Normal(3, sqrt(5.)))
    for (μ, shift) in ((typemax(Int), 1), (typemin(Int), -1), (UInt8(255), 1))
        expected = float(μ) + shift
        for value in (μ, m)
            prior = Normal(value, 1.)
            law = simplify(SymBind(prior, @λ(x -> Normal(x + shift, 1.))))
            env = Dict(m => μ)
            @test materialize(law, env).μ == expected
            @test materialize(Integral(@λ(x -> x + shift), prior), env) == expected
            @test materialize(Integral(abs2, prior), env) ≈ abs2(float(μ)) + 1.
        end
    end
end

@testset "Conditioning preserves representable scales and shapes" begin
    s = variable(:s)
    symbolic = posterior(Normal(0.0, s), @λ(x -> Normal(x, s)), 0.0)
    @testset "Gaussian scale $σ" for σ in (1.0, 1e-100, 1e100, 1e-200, 1e200)
        direct = posterior(Normal(0.0, σ), @λ(x -> Normal(x, σ)), 0.0)
        expected = Normal(0.0, σ / sqrt(2.0))
        for post in (materialize(direct), materialize(symbolic; s = σ))
            @test logdensityof(post, 0.0) ≈ logdensityof(expected, 0.0)
        end
        value(t) = logdensityof(materialize(symbolic; s = t), 0.0)
        @test ForwardDiff.derivative(value, σ) ≈ -1 / σ
        observed = simplify(marginal(Joint(Normal(0.0, σ), @λ(x -> Normal(x, σ))), 2))
        @test logdensityof(materialize(observed), σ) ≈ logdensityof(Normal(0.0, hypot(σ, σ)), σ)
    end
    # With zero slope the posterior is the prior even when s / t overflows.
    prior = Normal(2.0, 1e300)
    unchanged = posterior(prior, @λ(x -> Normal(0.0 * x, 1e-300)), 0.0)
    @test logdensityof(materialize(unchanged), 1.0) ≈ logdensityof(prior, 1.0)
    b = variable(:b)
    symbolic = posterior(Beta(2.0, b), @λ(p -> Binomial(5, p)), 5)
    @testset "Beta shape $β" for β in (3.0, 1e-20)
        direct = posterior(Beta(2.0, β), @λ(p -> Binomial(5, p)), 5)
        for post in (materialize(direct), materialize(symbolic; b = β))
            @test logdensityof(post, 0.5) ≈ logdensityof(Beta(7.0, β), 0.5)
        end
    end
    for (a, n, k) in ((0xff, 0x02, 0x01), (typemax(Int), 5, 1))
        observed = posterior(Beta(a, a), @λ(p -> Binomial(n, p)), k)
        post = materialize(observed)
        @test post.α == float(a) + k
        @test post.β == float(a) + (n - k)
    end
    # Tilde's one-success property case. Even an ordinary shape changes
    # by several ulps if the count of failures is computed left to right.
    shape = nextfloat(0.1)
    for kernel in (@λ(p -> Binomial(1, p)), @λ(p -> Bernoulli(p)))
        post = materialize(posterior(Beta(shape, shape), kernel, 1))
        @test post.β === shape
    end
end

@testset "Known safe counts preserve integer posterior parameters" begin
    # Tilde's posterior and predictive examples retain the integer family.
    prior = Beta(2, 2)
    k = variable(:k)
    for (kernel, count, expected) in (
        (@λ(p -> Binomial(10, p)), 7, (9, 5)), (@λ(p -> Bernoulli(p)), 1, (3, 2)),
    )
        for obs in (count, k)
            q = posterior(prior, kernel, obs)
            d = materialize(q, Dict(k => count))
            @test (d.α, d.β) === expected
            predicted = materialize(simplify(SymBind(q, @λ(p -> Binomial(5, p)))), Dict(k => count))
            @test (predicted.α, predicted.β) === expected
        end
    end
end

@testset "Affine elimination with a variable slope" begin
    a = variable(:a)
    model = SymBind(Normal(1.0, 2.0), @λ z -> Normal(a * z - 3, 1.0))
    reduced = simplify(model)
    @test reduced isa Dist
    for k in (-2.0, 0.0, 3.0)
        @test logdensityof(materialize(reduced; a = k), 0.2) ≈ logdensityof(Normal(k - 3, hypot(2k, 1)), 0.2)
    end
    @test simplify(SymBind(Normal(), @λ z -> Normal(-z, 1))) == tosym(Normal(0.0, sqrt(2.0)))
end

@testset "A compiled marginal uses its closed form even on the fallback path" begin
    gaussian = SymBind(Normal(), @λ z -> Normal(2z + 3, 1.0))
    counts = SymBind(Beta(2.0, 3.0), @λ p -> Binomial(10, p))
    for optimize in (true, false)
        for m in (densityplan(gaussian), gaussian)
            f = score(m; optimize)
            @test f(1.7) ≈ logdensityof(Normal(3.0, sqrt(5.0)), 1.7)
            @test ForwardDiff.derivative(f, 1.7) ≈ 0.26
            @test f(Inf) == -Inf
        end
        for m in (densityplan(counts), counts)
            f = score(m; optimize)
            @test f(4) ≈ logdensityof(BetaBinomial(10, 2.0, 3.0), 4)
            @test f(-1) == f(11) == -Inf
        end
    end
    # The automatic pass must not silently reparametrize an ordinary density
    # at a rounding-sensitive endpoint.
    η = variable(:η)
    p = compile_measure_logdensity(Bernoulli(1 / (1 + exp(-η))), 0)
    @test StagedRunner(p)(; η = 40.0) == -Inf
end

end # module
