module FiniteMixtureTests

using Test, ForwardDiff
using MeasureTheory, MeasureTheory.Symbolic, MeasureBase
using MeasureTheory.LogExpFunctions: logaddexp
using MeasureTheory.SymbolicCodegen.Metatheory: SaturationParams, saturate!, addexpr!, in_same_class
import MeasureTheory.Symbolic as S
import MeasureTheory.SymbolicCodegen as SC

struct CountedWeights <: AbstractVector{Float64}
    data::Vector{Float64}
    reads::Base.RefValue{Int}
end
CountedWeights(v) = CountedWeights(v, Ref(0))
Base.size(w::CountedWeights) = size(w.data)
Base.getindex(w::CountedWeights, i::Int) = (w.reads[] += 1; w.data[i])

@testset "Superposition adds mass in either representation" begin
    t = Superpose(Scale(0.75, Normal()), Scale(0.25, Cauchy()))
    @test is_probability(t) === true
    @test simplify(Mass(t)) == 1
    @test simplify(LogMass(t)) ≈ 0 atol = 1e-15
    @test simplify(Mass(Superpose())) == 0
    @test simplify(LogMass(Superpose())) == -Inf
    @test massof(materialize(Superpose())) == 0
    @test logdensityof(materialize(Superpose()), 1.0) == -Inf
    @test simplify(Superpose(Normal())) == tosym(Normal())
    @test simplify(Mass(Superpose(Scale(2, DiracTerm(1)), Scale(1, DiracTerm(2))))) == 3
    @test simplify(LogMass(Superpose(LogWeight(1000., Normal()), LogWeight(999., Cauchy())))) ≈ logaddexp(1000., 999.)
    @test simplify(LogMass(Superpose(LogWeight(-1000., Normal()), LogWeight(-1001., Cauchy())))) ≈ logaddexp(-1000., -1001.)
    @test simplify(Mass(Superpose(ZeroMeasure(), LebesgueTerm()))) == Inf
    a = variable(:a)
    mass = simplify(LogMass(Superpose(LogWeight(a, Normal()), LogWeight(-a, Cauchy()))))
    @test materialize(mass; a = 1000.) == 1000.
    @test ForwardDiff.derivative(x -> materialize(mass; a = x), 0.3) ≈ tanh(0.3)
    @test is_probability(Superpose(Weight(@λ(x -> exp(-x^2)), Normal()), Cauchy())) === nothing
end

@testset "Mixture densities need a common reference" begin
    y = variable(:y)
    for m in (Superpose(Normal(), Exponential(1.)), Superpose(Scale(0.1, Normal()), Scale(0.9, Cauchy())),
              Superpose(Scale(0.7, Bernoulli(0.3)), Scale(0.3, Bernoulli(0.8))))
        q = densityplan(LogDensity(m, y))
        @test q isa SymCall && q.op === logaddexp
        run = bind_stages!(StagedRunner(compile_measure_logdensity(m, y)))
        for v in (-0.3, 0., 1., 2.)
            @test materialize(q; y = v) ≈ logdensityof(materialize(m), v)
            @test run(; y = v) ≈ logdensityof(materialize(m), v)
        end
    end
    mixed = Superpose(DiracTerm(0.), Normal())
    @test S.root_measure(mixed) === nothing
    @test densityplan(LogDensity(mixed, y)) isa LogDensity
    run = bind_stages!(StagedRunner(compile_measure_logdensity(mixed, y)))
    @test run(; y = 0.) == 0.
    @test run(; y = 0.1) ≈ logdensityof(Normal(), 0.1)
end

@testset "Mixtures compose in the e-graph" begin
    m = Superpose(Scale(0.3, DiracTerm(-1.)), Scale(0.7, DiracTerm(2.)))
    kernel = @λ(x -> Normal(x, 0.5))
    bind = SymBind(m, kernel)
    @test samplingplan(bind; collapse = false) isa SymBind
    mixture = simplify(bind)
    @test mixture isa Superpose
    @test materialize(simplify(Mass(bind))) ≈ 1.
    @test logdensityof(materialize(mixture), 1.5) ≈
        logaddexp(log(0.3) + logdensityof(Normal(-1., 0.5), 1.5), log(0.7) + logdensityof(Normal(2., 0.5), 1.5))
    f = @λ(x -> 2x)
    pushed = SymPushforward(f, m)
    g = SC.term_graph(pushed)
    report = saturate!(g, S.assemble_egraph_theory(), SaturationParams(timeout = 16, timer = false))
    @test report.reason === :saturated
    alt = Superpose([SymPushforward(f, c) for c in m.components])
    @test in_same_class(g, g.root, addexpr!(g, alphacanonicalize(alt)))
    weighted = SymBind(LogWeight(0.7, DiracTerm(1.)), kernel)
    @test logdensityof(materialize(simplify(weighted)), 0.5) ≈ 0.7 + logdensityof(Normal(1., 0.5), 0.5)
end

@testset "Conditioning cannot compare densities on a moving reference" begin
    prior = Binomial(4, 0.5)
    likelihood(k) = Superpose(Scale(0.5, Normal(2, 1)), Scale(0.5, DiracTerm(k)))
    kernel = @λ k -> likelihood(k)
    joint = Joint(prior, kernel)
    named = Joint(NamedProduct((k = prior,)), @λ(t -> NamedProduct((x = likelihood(symfield(t, :k)),))), :merge)
    @test S.root_measure(SymBind(prior, kernel)) === nothing
    @test S._finite_score(tosym(prior), kernel, 2) === nothing
    for (m, target, point) in ((joint, 2, 2), (named, :x, 2), (named, (:x,), (x = 2,)))
        q = condition_measure(m, target, point)
        @test simplify(q) isa Conditioned
        @test simplify(Disintegrate(m, target)) isa Disintegrate
        @test_throws ArgumentError materialize(simplify(normalize_measure(q)))
    end

    # With a common reference, the continuous part contributes zero at
    # an integer. The atom can only have come from the state k = 2.
    reference = Superpose(LebesgueTerm(), CountingTerm())
    raw = condition_measure(joint, 2, 2, reference)
    @test materialize(simplify(Mass(raw))) ≈ 0.5 * 6 / 16
    posterior = materialize(simplify(normalize_measure(raw)))
    @test [exp(logdensityof(posterior, k)) for k in 0:4] ≈ [0., 0., 1., 0., 0.]
    # At a noninteger observation the same Gaussian component applies to every state.
    diffuse = condition_measure(joint, 2, 2.5, reference)
    post = materialize(simplify(normalize_measure(diffuse)))
    @test [logdensityof(post, k) for k in 0:4] ≈ [logdensityof(prior, k) for k in 0:4]

    varying = Joint(Bernoulli(0.5), @λ k -> IfTerm(k, Normal(), Poisson(2.)))
    @test simplify(condition_measure(varying, 2, 0)) isa Conditioned
    sized = Joint(prior, @λ k -> Normal()^k)
    @test simplify(condition_measure(sized, 2, zeros(2))) isa Conditioned
    fixed = Joint(prior, @λ k -> Superpose(Scale(0.5, Normal(k, 1)), Scale(0.5, DiracTerm(2))))
    @test simplify(condition_measure(fixed, 2, 2)) isa LogWeight
end

@testset "A supplied reference is outside the kernel's scope" begin
    x = variable(:x)
    m = Joint(Normal(), Lambda(x, Normal(x^2, 1.)))
    q = condition_measure(m, 2, 2., Normal(x, 1.))
    r = simplify(q)
    @test freevars(r) == freevars(q) == Set([x])
    observed = materialize(r, Dict(x => -1.))
    @test logdensityof(observed, 0.5) ≈
          logdensityof(Normal(), 0.5) + logdensityof(Normal(0.25, 1.), 2.) - logdensityof(Normal(-1., 1.), 2.)
end

@testset "A finite marginal and an atom use their respective references" begin
    y, p = variable.((:y, :p))
    m = SymBind(Bernoulli(p), @λ(i -> Normal(IfTerm(i, 1., -1.), 1.)))
    lp(x) = logaddexp(log(0.3) + logdensityof(Normal(1., 1.), x), log(0.7) + logdensityof(Normal(-1., 1.), x))
    joint = Superpose(Scale(0.2, DiracTerm(0.)), Scale(0.8, m))
    @test alphaequiv(samplingplan(joint; collapse = false), joint)
    @test simplify(Superpose(ZeroMeasure(), Normal())) == tosym(Normal())
    @test simplify(Superpose(ZeroMeasure(), ZeroMeasure())) == ZeroMeasure()
    for optimize in (true, false)
        run = bind_stages!(StagedRunner(compile_measure_logdensity(joint, y; optimize)))
        @test run(; y = 0., p = 0.3) ≈ log(0.2)
        @test run(; y = 0.2, p = 0.3) ≈ log(0.8) + lp(0.2)
        zero = Superpose(ZeroMeasure(), m)
        run = bind_stages!(StagedRunner(compile_measure_logdensity(zero, y; optimize)))
        @test run(; y = 0., p = 0.3) ≈ lp(0.)
    end
end

@testset "Finite support survives a preceding elimination and nested loops" begin
    p, y = variable.((:p, :y))
    for (prior, d, domain) in (
        (Binomial(), Binomial(1, 0.5), 0:1),
        (SymBind(Beta(2., 3.), @λ(t -> Binomial(3, t))), MeasureTheory.BetaBinomial(3, 2., 3.), 0:3),
    )
        marginal = SymBind(prior, @λ(i -> Normal(i, 1.)))
        expected = foldl(logaddexp, (logdensityof(d, i) + logdensityof(Normal(i, 1.), 0.3) for i in domain))
        @test bind_stages!(StagedRunner(compile_measure_logdensity(marginal, y)))(; y = 0.3) ≈ expected
    end
    chain = SymBind(Bernoulli(p), @λ(i -> SymBind(Bernoulli(IfTerm(i, 0.75, 0.25)),
                                                   @λ(j -> Normal(IfTerm(j, 1., -1.), 1.)))))
    plan = compile_measure_logdensity(chain, y)
    @test last(explain(plan).stages).loops == [:logsumexp, :logsumexp]
    expected = logaddexp(log(0.4) + logdensityof(Normal(1., 1.), 0.2), log(0.6) + logdensityof(Normal(-1., 1.), 0.2))
    @test bind_stages!(StagedRunner(plan))(; y = 0.2, p = 0.3) ≈ expected
end

@testset "A density query reaches a finite marginal inside a larger model" begin
    y, p = variable.((:y, :p))
    k = @λ(t -> Normal(IfTerm(t, 1., -1.), 1.))
    m = SymBind(Bernoulli(p), k)
    lp(t) = logaddexp(log(0.3) + logdensityof(Normal(1., 1.), t), log(0.7) + logdensityof(Normal(-1., 1.), t))
    other = logdensityof(Normal(), 1.)
    for (model, point, expected) in (
        (SymBind(Scale(3., Bernoulli(p)), k), 0.3, log(3.) + lp(0.3)),
        (Scale(3., m), 0.3, log(3.) + lp(0.3)),
        (Product(m, Normal()), (0.3, 1.), lp(0.3) + other),
        (NamedProduct((a = m, b = Normal())), (a = 0.3, b = 1.), lp(0.3) + other),
        (Power(m, 2), [0.3, 1.], lp(0.3) + lp(1.)),
        (Superpose(m, Normal()), 1., logaddexp(lp(1.), other)),
        (Joint(m, @λ(t -> Normal(t, 1.))), (0.3, 1.), lp(0.3) + logdensityof(Normal(0.3, 1.), 1.)),
        (Joint(NamedProduct((a = m,)), @λ(t -> NamedProduct((b = Normal(symfield(t, :a), 1.),))), :merge),
            (a = 0.3, b = 1.), lp(0.3) + logdensityof(Normal(0.3, 1.), 1.)),
        (IndexedProduct([1., 3.], @λ(i -> SymBind(Bernoulli(p), @λ(t -> Normal(IfTerm(t, i, -i), 1.))))),
            [0.3, 3.], lp(0.3) + logaddexp(log(0.3) + logdensityof(Normal(), 0.), log(0.7) + logdensityof(Normal(), 6.))),
        (Scan(m, @λ(t -> Normal(t, 1.)), 1:1), [0.3, 1.], lp(0.3) + logdensityof(Normal(0.3, 1.), 1.)),
        (RestrictTerm(@λ(t -> symgt(t, 0.)), m), 0.3, lp(0.3)),
        (RestrictTerm(@λ(t -> symgt(t, 0.)), m), -0.3, -Inf),
        (IfTerm(symgt(p, 0.2), m, Normal()), 0.3, lp(0.3)),
    )
        for optimize in (true, false)
            run = bind_stages!(StagedRunner(compile_measure_logdensity(model, y; optimize)))
            @test run(; y = point, p = 0.3) ≈ expected
        end
    end
    for (model, bad) in (
        (Power(m, 2), [0.1]), (Product(m, Normal()), (0.1,)), (NamedProduct((a = m,)), (b = 0.3,)),
        (Joint(m, @λ(t -> Normal(t, 1.))), (0.3, 1., 1.)),
        (IndexedProduct([1., 3.], @λ(i -> SymBind(Bernoulli(p), @λ(t -> Normal(IfTerm(t, i, -i), 1.))))), [0.5]),
        (Scan(m, @λ(t -> Normal(t, 1.)), 1:1), [0.3, 1., 1.]),
    )
        run = bind_stages!(StagedRunner(compile_measure_logdensity(model, y)))
        @test_throws DimensionMismatch run(; y = bad, p = 0.3)
    end
end

@testset "A finite likelihood can be normalized without a posterior family" begin
    y = variable(:y)
    prior = Binomial(5, 0.4)
    raw = condition_measure(Joint(prior, @λ(i -> Normal(i, 1.))), 2, y)
    f(i, v) = logdensityof(prior, i) + logdensityof(Normal(i, 1.), v)
    evidence(v) = foldl(logaddexp, (f(i, v) for i in 0:5))
    z = simplify(LogMass(raw))
    @test z isa Reduction
    @test materialize(z; y = 1e3) ≈ evidence(1e3)
    @test materialize(simplify(Mass(raw)); y = 0.2) ≈ exp(evidence(0.2))
    @test ForwardDiff.derivative(v -> materialize(z; y = v), 1.) ≈ ForwardDiff.derivative(evidence, 1.)
    post = simplify(normalize_measure(raw))
    for v in (1., 1e3)
        p = materialize(post; y = v)
        @test massof(p) == 1
        @test logdensityof(p, 2) ≈ f(2, v) - evidence(v)
    end
end

@testset "Finite-state posterior probabilities and evidence" begin
    for (prior, k, domain) in (
        (Bernoulli(0.3), @λ(i -> Normal(IfTerm(i, 1., -1.), 1.)), (false, true)),
        (Bernoulli(0.), @λ(i -> Normal(IfTerm(i, 1., -1.), 1.)), (false, true)),
        (Bernoulli(1.), @λ(i -> Normal(IfTerm(i, 1., -1.), 1.)), (false, true)),
        (Categorical([1., 3., 4.]), @λ(i -> Normal(i, 1.)), 1:3),
        (Categorical(logp = [-Inf, -1000., 0.]), @λ(i -> Normal(i, 1.)), 1:3),
    )
        raw = condition_measure(Joint(prior, k), 2, 0.3)
        expected(i) = logdensityof(prior, i) + logdensityof(materialize(k)(i), 0.3)
        evidence = foldl(logaddexp, map(expected, domain))
        @test materialize(simplify(LogMass(raw))) ≈ evidence
        post = simplify(normalize_measure(raw))
        @test post isa Dist
        for i in domain
            @test logdensityof(materialize(post), i) + evidence ≈ expected(i)
        end
    end
    impossible = condition_measure(Joint(Bernoulli(0.3), @λ(i -> Bernoulli(IfTerm(i, 0.4, 0.5)))), 2, 3)
    @test materialize(simplify(LogMass(impossible))) == -Inf
    @test simplify(normalize_measure(impossible)) isa Normalize
end

@testset "Normalize the categorical weights once per loop" begin
    p, y = variable.((:p, :y))
    m = SymBind(Categorical(p), @λ(i -> Normal(i, 1.)))
    raw = condition_measure(Joint(m.base, m.kernel), 2, y)
    z, posterior = simplify(LogMass(raw)), simplify(normalize_measure(raw))
    w = CountedWeights(ones(100))
    expected = log(sum(i -> exp(logdensityof(Normal(i, 1.), 0.)), eachindex(w)) / length(w))
    for optimize in (true, false)
        run = bind_stages!(StagedRunner(compile_measure_logdensity(m, y; optimize)))
        w.reads[] = 0
        @test run(; p = w, y = 0.) ≈ expected
        @test w.reads[] <= 5length(w)
    end
    w.reads[] = 0
    @test materialize(z; p = w, y = 0.) ≈ expected
    @test w.reads[] <= 5length(w)
    w.reads[] = 0
    @test logdensityof(materialize(posterior; p = w, y = 0.), 1) ≈ logdensityof(Normal(1., 1.), 0.) - log(length(w)) - expected
    @test w.reads[] <= 5length(w)
end

@testset "Eliminate a finite latent state with a log-sum-exp" begin
    y, p, v, n, z = variable.((:y, :p, :v, :n, :z))
    m = SymBind(Bernoulli(p), @λ(k -> Normal(IfTerm(k, 2., -1.), 0.3)))
    @test alphaequiv(samplingplan(m; collapse = false), m)
    score = densityplan(LogDensity(m, y))
    @test score isa Reduction && score.monoid isa SC.LogSumExpMonoid
    @test freevars(score) == Set([y, p])
    shared = SymBind(Bernoulli(p), @λ(b -> Power(Normal(IfTerm(b, 1., -1.), 1.), 2)))
    separate = Power(SymBind(Bernoulli(p), @λ(b -> Normal(IfTerm(b, 1., -1.), 1.))), 2)
    for optimize in (true, false)
        pair(d) = bind_stages!(StagedRunner(compile_measure_logdensity(d, y; optimize)))(; y = [-1., 1.], p = 0.3)
        @test pair(shared) ≈ 2logdensityof(Normal(), 0.) - 2
        @test pair(separate) ≈ 2logdensityof(Normal(), 0.) + log(0.3 + 0.7exp(-2)) + log(0.7 + 0.3exp(-2))
    end
    for optimize in (true, false)
        run = bind_stages!(StagedRunner(compile_measure_logdensity(m, y; optimize)))
        for r in (0., 0.2, 0.7, 1.), x in (0.1, 1.7, 1e3)
            expected = logaddexp(log(r) + logdensityof(Normal(2., 0.3), x),
                                 log1p(-r) + logdensityof(Normal(-1., 0.3), x))
            @test run(; y = x, p = r) ≈ expected
        end
        f(t) = run(; y = 1.5, p = t)
        @test ForwardDiff.derivative(f, 0.25) ≈ (f(0.25001) - f(0.24999)) / 0.00002 rtol = 1e-7
    end
    # The data vector in the kernel is shared, while the index is bound locally.
    mixture = SymBind(Categorical(p), @λ(k -> Normal(v[k], 1.)))
    plan = compile_measure_logdensity(mixture, y, StageEnv(conditioned = [v, y], eval_vars = [p]))
    locations = [2., -0.5, 1., 0.3]
    run = bind_stages!(StagedRunner(plan); y = 0.7, v = locations)
    weights = [1., 3., 0., 2.]
    ref(w) = log(sum(w .* exp.(logdensityof.(Normal.(locations, 1.), 0.7))) / sum(w))
    @test run(; p = weights) ≈ ref(weights)
    positive = weights .+ 0.1
    @test ForwardDiff.gradient(w -> run(; p = w), positive) ≈ ForwardDiff.gradient(ref, positive)

    # Changing n changes the reduction domain without rebuilding the plan.
    b = SymBind(Binomial(n, p), @λ(k -> Normal(k, 0.5)))
    run = bind_stages!(StagedRunner(compile_measure_logdensity(b, y)))
    for size in (0, 4, 20)
        @test run(; n = size, y = 0.2, p = 0.3) ≈
            log(sum(k -> exp(logdensityof(Binomial(size, 0.3), k) + logdensityof(Normal(k, 0.5), 0.2)), 0:size))
    end
    impossible = SymBind(Bernoulli(0.), @λ(k -> Normal(IfTerm(k, log(z), 0.), 1.)))
    @test bind_stages!(StagedRunner(compile_measure_logdensity(impossible, y)))(; y = 0., z = -1.) ≈
        logdensityof(Normal(), 0.)
end

end # module
