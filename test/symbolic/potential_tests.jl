module PotentialTests

using Test, ForwardDiff
using MeasureTheory, MeasureTheory.Symbolic
using MeasureTheory: BetaBinomial, NegativeBinomial, Dirichlet, Multinomial, DirichletMultinomial
using MeasureTheory.SpecialFunctions: digamma, logbeta, loggamma
using MeasureTheory.SymbolicCodegen.Metatheory: SaturationParams, saturate!, addexpr!, in_same_class
import MeasureTheory.Symbolic as S
import MeasureTheory.SymbolicCodegen as SC

function equivalent(t, expected)
    g = SC.term_graph(t)
    report = saturate!(g, S.assemble_egraph_theory(), SaturationParams(timeout = 16, timer = false))
    @test report.reason === :saturated
    return in_same_class(g, g.root, addexpr!(g, alphacanonicalize(tosym(expected))))
end

@testset "Functional weights fuse without capture" begin
    x, y = variable.((:x, :y))
    m = LogWeight(Lambda(x, sin(x)), LogWeight(Lambda(y, y * x), Cauchy()))
    expected = LogWeight(@λ(t -> sin(t) + t * x), Cauchy())
    @test equivalent(m, expected)
    @test alphaequiv(simplify(m), expected)
    @test freevars(simplify(m)) == Set([x])
    @test logdensityof(materialize(simplify(m); x = 3.0), 0.2) ≈ logdensityof(materialize(m; x = 3.0), 0.2)
    @test materialize(simplify(normalize_measure(LogWeight(@λ(p -> log(p) + log1p(-p)), Beta(2., 3.))))) ==
        Beta(3., 4.)
    @test simplify(LogMass(LogWeight(@λ(p -> log(p)), Beta(2., 3.)))) ≈ log(2 / 5)
end

@testset "Projecting out a dependent factor keeps a usable density" begin
    prior = Cauchy()
    j = Joint(NamedProduct((θ = prior,)),
              @λ(r -> NamedProduct((y = LogWeight(sin(symfield(r, :θ)), Normal()),))), :merge)
    weighted = simplify(SymPushforward(@λ(r -> symfield(r, :θ)), j))
    @test weighted isa LogWeight
    @test logdensityof(materialize(weighted), 0.35) ≈ logdensityof(prior, 0.35) + sin(0.35)
end

@testset "A raw normalization can use the analytically known log mass" begin
    prior = Normal(-2., 0.3)
    raw = LogWeight(@λ(x -> -0.3*x^2), prior)
    posterior = Normalize(raw)
    precision = 1 / 0.3^2 + 0.6
    expected = Normal(-2. / (0.3^2 * precision), inv(sqrt(precision)))
    for p in (posterior, Normalize(Scale(0.5, raw)), simplify(posterior))
        @test logdensityof(materialize(p), -2.) ≈ logdensityof(expected, -2.)
    end
    joint = NamedProduct((a = posterior, b = prior))
    @test logdensityof(materialize(joint), (a = 0., b = 1.)) ≈ logdensityof(expected, 0.) + logdensityof(prior, 1.)
    @test_throws ArgumentError logdensityof(materialize(Normalize(LogWeight(@λ(x -> sin(x)), prior))), 0.)
end

@testset "Structured potentials keep their constants" begin
    a, b = LogMonomialPotential(3, 2, log(10.0)), LogMonomialPotential(1, 4, log(5.0))
    tilted = LogWeight(a, LogWeight(b, Beta(2., 3.)))
    @test equivalent(tilted, LogWeight(LogMonomialPotential(4., 6., log(10.) + log(5.)), Beta(2., 3.)))
    @test materialize(simplify(normalize_measure(tilted))) == Beta(6., 9.)
    for (base, f, x) in ((Beta(2., 3.), a, 0.4), (Gamma(k = 3., λ = 0.7), LogLinearPotential(4, 1, -2.0), 1.1),
                         (Normal(1.0, 2.0), QuadraticPotential(3., -0.5, 0.8), -1.2))
        m = LogWeight(f, base)
        @test materialize(f)(x) ≈ materialize(f(x))
        @test logdensityof(materialize(m), x) ≈ logdensityof(base, x) + materialize(f)(x)
        @test logdensityof(materialize(simplify(normalize_measure(m))), x) +
              materialize(simplify(LogMass(m))) ≈ logdensityof(materialize(m), x)
    end
    @test materialize(LogMonomialPotential(0, 0))(0.0) == 0
    @test materialize(LogMonomialPotential(0, 0))(1.0) == 0
    @test simplify(normalize_measure(LogWeight(LogMonomialPotential(-2., 1.), Beta(2., 3.)))) isa Normalize
end

@testset "Finite evidence and derivatives at the limits of the parameterizations" begin
    for n in (4, UInt(4)), k in (0x02, UInt(2))
        @test logdensityof(BetaBinomial(n, 1e308, 1e308), k) ≈ log(6/16)
        m = LogWeight(LogMonomialPotential(k, n - k), Beta(1e308, 1e308))
        @test materialize(simplify(LogMass(m))) ≈ -4log(2.)
    end
    for a in (Float16(40000), 1e308)
        d = Beta(a, a)
        @test MeasureTheory.mean(d) == materialize(Integral(identity, d)) == 0.5
        variance = 0.25 / (2big(a) + 1)
        @test MeasureTheory.var(d) ≈ typeof(a)(variance)
        for n in (4000, 20000)
            k = n ÷ 2
            counts = BetaBinomial(n, a, a)
            @test MeasureTheory.mean(counts) == k
            @test MeasureTheory.var(counts) ≈ typeof(a)(n * (0.25 + (n-1) * variance))
            # Enough bits to resolve an increment of one at the larger concentration.
            reference = setprecision(BigFloat, 1300) do
                s = big(a)
                logbeta(s + k, s + n - k) - logbeta(s, s)
            end
            logchoose = -log1p(big(n)) - logbeta(big(n - k + 1), big(k + 1))
            @test logdensityof(counts, k) ≈ typeof(a)(reference + logchoose)
            m = LogWeight(LogMonomialPotential(k, n - k), d)
            @test materialize(simplify(LogMass(m))) ≈ Float64(reference)
        end
    end
    for (n, y) in ((1, 0), (4, 2), (5000, 2500))
        @test logdensityof(BetaBinomial(n, 1e308, 1e308), y) ≈ logdensityof(Binomial(n, 0.5), y)
        m = LogWeight(LogMonomialPotential(y, n - y), Beta(1e308, 1e308))
        @test materialize(simplify(LogMass(m))) ≈ -n * log(2.)
    end
    m = LogWeight(QuadraticPotential(1e100, 1.), Normal(0., 1e300))
    post = materialize(simplify(normalize_measure(m)))
    @test post.σ ≈ 1e-50
    @test post.μ ≈ 1e-100
    @test materialize(simplify(LogMass(m))) ≈ -350log(10.)
    b = variable(:b)
    normal = simplify(LogMass(LogWeight(QuadraticPotential(b, 0.), Normal())))
    gamma = simplify(LogMass(LogWeight(LogLinearPotential(0., b), Gamma(k = 2., logλ = 1.))))
    @test ForwardDiff.derivative(x -> materialize(normal; b = x), 0.) ≈ -0.5
    @test ForwardDiff.derivative(x -> materialize(gamma; b = x), 0.) ≈ -2exp(-1.)
    gamma_post = simplify(normalize_measure(LogWeight(LogLinearPotential(0., b), Gamma(k = 2., logλ = 1.))))
    @test ForwardDiff.derivative(x -> materialize(gamma_post; b = x).logλ, 0.) ≈ exp(-1.)
end

@testset "Large counts retain the central log probability" begin
    y, p, n = variable.((:y, :p, :n))
    for trials in (10^15, typemax(Int))
        k = trials ÷ 2
        reference = Float64(-log1p(big(trials)) - logbeta(big(trials - k + 1), big(k + 1)) - trials * log(big(2)))
        @test logdensityof(BetaBinomial(trials, 1e308, 1e308), k) ≈ reference
        for (d, parameter) in ((Binomial(n, p), 0.5), (Binomial(n = n, logitp = p), 0.))
            @test logdensityof(materialize(d; n = trials, p = parameter), k) ≈ reference
            for optimize in (true, false)
                score = bind_stages!(StagedRunner(compile_measure_logdensity(d, y; optimize)))
                @test score(; n = trials, p = parameter, y = k) ≈ reference
            end
        end
    end
end

@testset "Rare failures and large batches retain their probability" begin
    y, b = variable.((:y, :b))
    for n in (10^15, typemax(Int))
        # Complementary events must agree even when float(n) == float(n - 2).
        rare = Binomial(n = n, logitp = -log(n))
        common = Binomial(n = n, logitp = log(n))
        @test logdensityof(common, n - 2) ≈ logdensityof(rare, 2)
        for r in (1, 2)
            kernel = @λ(p -> Binomial(n, p)^r)
            raw = Joint(Beta(2., 3.), kernel)
            marginal = SymBind(Beta(2., b), kernel)
            f = bind_stages!(StagedRunner(compile_measure_logdensity(marginal, y)))
            for k in (n ÷ 2, n - 2)
                obs = fill(k, r)
                a, d = r*big(k), r*big(n - k)
                coeff = -log1p(big(n)) - logbeta(big(n - k) + 1, big(k) + 1)
                ref = Float64(r*coeff + logbeta(2 + a, 3 + d) - logbeta(big(2), big(3)))
                if r == 1
                    @test logdensityof(BetaBinomial(n, 2., 3.), k) ≈ ref
                end
                q = condition_measure(raw, 2, obs)
                @test materialize(simplify(LogMass(q))) ≈ ref
                @test materialize(simplify(normalize_measure(q))).β ≈ Float64(3 + d)
                value(t) = f(; y = obs, b = t)
                @test value(3.) ≈ ref
                gradient = digamma(Float64(3 + d)) - digamma(Float64(5 + a + d)) + digamma(5.) - digamma(3.)
                @test ForwardDiff.derivative(value, 3.) ≈ gradient
            end
        end
    end
end

@testset "Counts with the same posterior can have different evidence" begin
    prior = Beta(2.0, 3.0)
    joint = Joint(prior, @λ p -> Binomial(5, p)^2)
    m = SymBind(prior, joint.kernel)
    y = variable(:y)
    run = bind_stages!(StagedRunner(compile_measure_logdensity(m, y)))
    for obs in ([3, 1], [2, 2])
        raw = condition_measure(joint, 2, obs)
        expected = logdensityof(BetaBinomial(10, 2.0, 3.0), 4) +
                   log(prod(k -> binomial(5, k), obs) / binomial(10, 4))
        @test materialize(simplify(LogMass(raw))) ≈ expected
        @test materialize(simplify(Mass(raw))) ≈ exp(expected)
        @test materialize(simplify(normalize_measure(raw))) == Beta(6.0, 9.0)
        @test run(; y = obs) ≈ expected
        for p in (0.1, 0.55, 0.8)
            @test logdensityof(materialize(simplify(raw)), p) ≈
                logdensityof(prior, p) + sum(k -> logdensityof(Binomial(5, p), k), obs)
        end
    end
    @test run(; y = [6, 1]) == -Inf
    @test_throws DimensionMismatch run(; y = [1])
    impossible = condition_measure(joint, 2, [6, 1])
    @test materialize(simplify(LogMass(impossible))) == -Inf
    @test simplify(normalize_measure(impossible)) isa Normalize
    @test materialize(simplify(normalize_measure(condition_measure(
        Joint(prior, @λ p -> Bernoulli(p)^4), 2, [true, true, true, false],
    )))) == Beta(5.0, 4.0)
end

@testset "Conjugacy for rates and category probabilities" begin
    prior = Gamma(k = 2.0, λ = 3.0)
    kernel = @λ x -> Poisson(x)
    j = Joint(prior, kernel)
    @test simplify(SymBind(prior, kernel)) isa Dist
    @test materialize(simplify(normalize_measure(condition_measure(j, 2, 4)))) == Gamma(k = 6.0, λ = 4.0)
    @test materialize(simplify(LogMass(condition_measure(j, 2, 4)))) ≈ logdensityof(NegativeBinomial(2.0, 0.25), 4)
    @test simplify(normalize_measure(condition_measure(j, 2, -1))) isa Normalize
    js = Joint(prior, @λ x -> Poisson(x)^3)
    obs = [3, 1, 2]
    raw = condition_measure(js, 2, obs)
    post = Gamma(k = 8.0, λ = 6.0)
    @test materialize(simplify(normalize_measure(raw))) == post
    for x in (0.1, 1.0, 2.0)
        @test materialize(simplify(LogMass(raw))) + logdensityof(post, x) ≈
            logdensityof(prior, x) + logdensityof(Poisson(x)^3, obs)
    end

    α, obs = [2., 3., 4.], [2, 1, 3]
    prior = Dirichlet(α)
    j = Joint(prior, @λ p -> Multinomial(6, p))
    raw = condition_measure(j, 2, obs)
    @test logdensityof(materialize(simplify(normalize_measure(raw))), [0.2, 0.3, 0.5]) ≈
        logdensityof(Dirichlet(α + obs), [0.2, 0.3, 0.5])
    @test materialize(simplify(LogMass(raw))) ≈ logdensityof(DirichletMultinomial(6, α), obs)
    a = variable(:α)
    j = Joint(Dirichlet(a), @λ p -> Multinomial(6, p))
    for counts in ([1, 2, 1], [-1, 2, 5], [0.5, 1., 4.5], [typemax(Int), typemax(Int), 8])
        @test simplify(normalize_measure(condition_measure(j, 2, counts))) isa Normalize
    end
    @test !insupportof(DirichletMultinomial(6, α), [typemax(Int), typemax(Int), 8])
    @test is_probability(tosym(DirichletMultinomial(6, Float64[]))) !== true
    @test is_probability(tosym(DirichletMultinomial(0, Float64[]))) === true
end

@testset "Large Poisson counts retain their score and marginal evidence" begin
    y, rate = variable.((:y, :rate))
    for count in (10^15, typemax(Int))
        n = big(count)
        expected = Float64(n * log(n) - n - loggamma(n + 1))
        for (law, parameter) in ((Poisson(rate), float(count)), (Poisson(logλ = rate), log(count)))
            @test logdensityof(materialize(law; rate = parameter), count) ≈ expected
            for optimize in (true, false)
                run = bind_stages!(StagedRunner(compile_measure_logdensity(law, y; optimize)))
                @test run(; rate = parameter, y = count) ≈ expected
            end
        end
        λ = 1. / count
        for r in (1, 2)
            obs = fill(count, r)
            prior = Gamma(k = 2., λ = λ)
            kernel = @λ(x -> Poisson(x)^r)
            raw = condition_measure(Joint(prior, kernel), 2, obs)
            e = Float64(loggamma(2 + r*n) - r*loggamma(n + 1) +
                        2log(big(λ)) - (2 + r*n)*log(big(λ) + r))
            @test materialize(simplify(LogMass(raw))) ≈ e
            if r == 1
                @test logdensityof(materialize(simplify(SymBind(prior, @λ(x -> Poisson(x))))), count) ≈ e
            end
            m = SymBind(Gamma(k = 2., λ = rate), kernel)
            run = bind_stages!(StagedRunner(compile_measure_logdensity(m, y)))
            score(t) = run(; y = obs, rate = t)
            @test score(λ) ≈ e
            gradient = 2 / big(λ) - (2 + r*n) / (big(λ) + r)
            @test ForwardDiff.derivative(score, λ) ≈ Float64(gradient)
        end
    end
end

@testset "Gamma rates stay in log space" begin
    for r in (-1000., 1000.)
        for prior in (Gamma(k = 2., logλ = r), Gamma(k = 2., logσ = -r))
            m = SymBind(prior, @λ(z -> Poisson(z)))
            pred = simplify(m)
            @test pred isa Dist
            pred isa Dist && @test S.parameters(pred).logitp == -r
            y = [0, 1, 2]
            raw = condition_measure(Joint(prior, @λ(z -> Poisson(z)^3)), 2, y)
            # Γ(2+3)/Γ(2) / (0!1!2!) == 12
            lograte = r > 0 ? r : log(3.)
            @test materialize(simplify(LogMass(raw))) ≈ log(12.) + 2r - 5lograte
            post = simplify(normalize_measure(raw))
            @test post isa Dist
            post isa Dist && @test materialize(S.parameters(post).logλ) ≈ lograte
        end
    end
    l, y = variable.((:l, :y))
    prior = Gamma(k = 2., logλ = l)
    plan = compile_measure_logdensity(SymBind(prior, @λ(z -> Poisson(z)^3)), y)
    runner = bind_stages!(StagedRunner(plan))
    f(r) = runner(; l = r, y = [0, 1, 2])
    @test ForwardDiff.derivative(f, 1000.) ≈ -3.
    @test ForwardDiff.derivative(f, -1000.) ≈ 2.
end

struct ReadCounter{T} <: AbstractVector{T}
    values::Vector{T}
    reads::Base.RefValue{Int}
end
ReadCounter(data) = ReadCounter(data, Ref(0))
Base.size(v::ReadCounter) = size(v.values)
Base.getindex(v::ReadCounter, i::Int) = (v.reads[] += 1; v.values[i])

@testset "One summary per batch and no data reads after binding" begin
    n, a, b, y = variable.((:n, :a, :b, :y))
    env = StageEnv(conditioned = [n, y], eval_vars = [a, b])
    for (prior, kernel) in ((Beta(a, b), @λ(p -> Binomial(5, p)^n)), (Gamma(k = a, λ = b), @λ(z -> Poisson(z)^n)))
        plan = compile_measure_logdensity(SymBind(prior, kernel), y, env)
        runner = StagedRunner(plan)
        data = ReadCounter([3, 1, 2, 2, 1, 0])
        bound = bind_stages!(runner; n = length(data), y = data)
        @test data.reads[] <= 2length(data) # fingerprint plus the statistic
        data.reads[] = 0
        f(t) = bound(; a = t, b = 3.0)
        old = f(2.)
        @test isfinite(old)
        @test ForwardDiff.derivative(f, 2.) ≈ (f(2.00001) - f(1.99999)) / 0.00002 rtol = 1e-6
        @test data.reads[] == 0
        data.values[1] = 1
        rebound = bind_stages!(runner; n = length(data), y = data)
        @test rebound(; a = 2., b = 3.) != old
        # Even unknown prior parameters cannot make a negative count possible.
        m = Joint(prior, substitute(kernel, n => 2))
        @test simplify(normalize_measure(condition_measure(m, 2, [1, -1]))) isa Normalize
    end
end

@testset "Recognize sums of log-potentials in the graph" begin
    for (prior, likelihood, structured) in (
        (Beta(2., 3.), @λ(p -> 3log(p) + 2log1p(-p) + log(10.)), LogMonomialPotential(3, 2, log(10.))),
        (Gamma(k = 2., λ = 0.8), @λ(x -> 2log(x) - 3x + 0.6), LogLinearPotential(2, 3, 0.6)),
        (Normal(0.2, 0.6), @λ(x -> -1.5 * abs2(x) + 2x - 3.), QuadraticPotential(3., 2., -3.)),
    )
        weight = LogWeight(likelihood, prior)
        @test simplify(normalize_measure(weight)) isa Dist
        @test materialize(simplify(LogMass(weight))) ≈ materialize(simplify(LogMass(LogWeight(structured, prior))))
    end
    @test simplify(normalize_measure(LogWeight(@λ(x -> x^2), Normal()))) isa Normalize
    @test simplify(normalize_measure(LogWeight(@λ(x -> sin(x)), Normal()))) isa Normalize
end

@testset "Finite Gaussian updates with an unrepresentable intermediate" begin
    # Work in units of the common scale. Neither the residual nor a*s
    # has to be representable for the log evidence and posterior to be.
    s = 1e308
    for (m, a, b, y) in ((0., 1., -1., 1.), (1., 1., 0., -1.), (0., 2., 0., 1.))
        joint = Joint(Normal(m*s, s), @λ x -> Normal(a*x + b*s, s)^2)
        raw = condition_measure(joint, 2, fill(y*s, 2))
        v = 1 + 2a^2
        evidence = -log(2π) - 2log(s) - log(v)/2 - (y - a*m - b)^2/v
        @test materialize(simplify(LogMass(raw))) ≈ evidence
        posterior = materialize(simplify(normalize_measure(raw)))
        @test posterior.μ / s ≈ (m + 2a*(y - b)) / v
        @test posterior.σ / s ≈ 1 / sqrt(v)
    end
    shift = variable(:shift)
    joint = Joint(Normal(0., s), @λ x -> Normal(x + shift*s, s)^2)
    ℓ = simplify(LogMass(condition_measure(joint, 2, [s, s])))
    @test ForwardDiff.derivative(z -> materialize(ℓ; shift = z), -1.) ≈ 4/3
end

@testset "Gaussian replicates share a single latent value" begin
    n, y, b = variable.((:n, :y, :b))
    env = StageEnv(conditioned = [n, y], eval_vars = [b])
    μ, σ, t, a = 0.4, 1.3, 0.6, -1.7
    prior = Normal(μ, σ)
    kernel = @λ x -> Normal(a * x + b, t)^n
    m = SymBind(prior, kernel)
    runner = StagedRunner(compile_measure_logdensity(m, y, env))
    for values in (Float64[], [2.0], [0.5, 2.0, -0.7, 1.3])
        data = ReadCounter(values)
        obs = length(values)
        bound = bind_stages!(runner; n = obs, y = data)
        @test data.reads[] <= 2obs
        data.reads[] = 0
        f(q) = bound(; b = q)
        shift = 0.3
        raw = condition_measure(Joint(prior, substitute(kernel, n => obs)), 2, values)
        post = materialize(simplify(normalize_measure(raw)); b = shift)
        @test post isa Normal
        @test materialize(simplify(LogMass(raw)); b = shift) ≈ f(shift)
        for x in (-0.5, 0.4, 2.)
            ref = logdensityof(prior, x) + sum(v -> logdensityof(Normal(a*x + shift, t), v), values; init = 0.)
            @test f(shift) + logdensityof(post, x) ≈ ref
        end
        @test ForwardDiff.derivative(f, shift) ≈ (sum(values) - obs * (a*μ + shift)) /
            (t^2 + obs * (a*σ)^2) atol = 1e-10
        @test data.reads[] == 0
    end
    for s in (1e-200, 1e200, 1e308)
        j = Joint(Normal(0., s), @λ x -> Normal(x, s)^2)
        raw = condition_measure(j, 2, [-s, s])
        @test materialize(simplify(LogMass(raw))) ≈ -log(2π) - 2log(s) - 0.5log(3.) - 1
        @test materialize(simplify(normalize_measure(raw))).σ ≈ s / sqrt(3.)
    end
    j = Joint(prior, @λ(x -> Normal(x, t)^2))
    raw = condition_measure(j, 2, [Inf, 1.])
    @test materialize(simplify(LogMass(raw))) == -Inf
    @test simplify(normalize_measure(raw)) isa Normalize
    for value in (NaN, Inf)
        joint = Joint(Normal(b, 1.), @λ(x -> Normal(x, t)^2))
        @test simplify(normalize_measure(condition_measure(joint, 2, [value, 1.]))) isa Normalize
    end
    @test simplify(normalize_measure(condition_measure(Joint(prior, @λ(x -> Normal(x, exp(x))^2)), 2, [1., 2.]))) isa Normalize
end

end # module
