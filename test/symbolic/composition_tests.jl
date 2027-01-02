module SymbolicCompositionTests

using Test
using ForwardDiff
using Random: Xoshiro
using MeasureTheory, MeasureTheory.Symbolic
using MeasureTheory.SymbolicCodegen.Metatheory: SaturationParams, addexpr!, in_same_class, saturate!
import MeasureTheory.Symbolic as S
import MeasureTheory.SymbolicCodegen as SC

# Check equality in the graph before any extraction or tree simplification. Add the
# expected expression only after saturation so it can't trigger any rules itself.
function graph(t, rules = S.assemble_egraph_theory())
    g = SC.term_graph(t)
    report = saturate!(g, rules, SaturationParams(timeout = 16, timer = false))
    @test report.reason === :saturated
    return g
end
equivalent(g, expected) = in_same_class(g, g.root, addexpr!(g, alphacanonicalize(tosym(expected))))

function occurrences(t, T)
    kids = SC.TI.isexpr(t) ? SC.TI.arguments(t) : ()
    return (t isa T) + sum(a -> occurrences(a, T), kids; init = 0)
end

allocated(run, x) = @allocated run(; x)
allocated(run, u, v) = @allocated run(; u, v)

@testset "A shared observation keeps its scope in a posterior or evidence query" begin
    y, z = variable.((:y, :z))
    t = LetTerm([y => 2z + 1], LogWeight(-y^2, Normal(y, 1.)))
    @test equivalent(graph(Normalize(t)), Normal(2z + 1, 1.))
    @test simplify(Normalize(t)) == tosym(Normal(2z + 1, 1.))
    logevidence = SymCall(float, (-(2z + 1)^2,))
    @test equivalent(graph(LogMass(t)), logevidence)
    @test equivalent(graph(Mass(t)), exp(logevidence))
    for (Q, expected) in ((Mass, exp(-9.)), (LogMass, -9.))
        score = simplify(Q(t))
        @test occurrences(score, Q) == 0
        @test materialize(score; z = 1.) ≈ expected
    end
    invalid = LetTerm([y => SymCall(identity, (4,))], LogWeight(LogDensity(Binomial(3, z), y), Normal(y, 1.)))
    @test occurrences(simplify(Normalize(invalid)), Normalize) == 1
    @test !equivalent(graph(Normalize(invalid)), Normal(SymCall(identity, (4,)), 1.))
end

@testset "Capture-free composition of maps" begin
    x, y = variable.((:x, :y))
    # x is free in the second map, even when the first map happens to bind it.
    model(b) = SymPushforward(Lambda(y, y + x), SymPushforward(Lambda(b, b + 1), Normal()))
    t, renamed = model(x), model(variable(:x))
    wanted = SymPushforward(@λ(u -> u + 1 + x), Normal())
    @test alphaequiv(t, renamed)
    @test equivalent(graph(t), wanted)
    simple = simplify(t)
    @test alphaequiv(simple, wanted)
    @test alphaequiv(simple, simplify(renamed))
    @test freevars(simple) == Set([x])
    for (seed, value) in enumerate((-2.0, 0.0, 1.0, 10.0))
        draw(d) = rand(Xoshiro(seed), materialize(d, Dict(x => value)))
        @test draw(t) == draw(renamed) == draw(simple)
    end

    pack = @λ z -> (x = z + 1, y = 2z)
    select = @λ r -> symfield(r, :x)
    projected = SymPushforward(select, SymPushforward(pack, Normal()))
    shifted = SymPushforward(@λ(z -> z + 1), Normal())
    @test equivalent(graph(projected), shifted)
    @test alphaequiv(simplify(projected), shifted)
    @test simplify(SymPushforward(select, SymPushforward(pack, DiracTerm(x)))) == DiracTerm(x + 1)
end

@testset "Eliminating deterministic transitions" begin
    x = variable(:x)
    k = @λ y -> Normal(y, 1)
    m = tosym(Normal(0, 1))
    left = SymBind(DiracTerm(x), k)
    right = SymBind(m, @λ z -> DiracTerm(z))
    @test equivalent(graph(left), Normal(x, 1))
    @test equivalent(graph(right), m)
    @test simplify(left) == tosym(Normal(x, 1))
    @test simplify(left; theories = (:bind,)) == tosym(Normal(x, 1))
    @test simplify(right) == m
    @test alphaequiv(samplingplan(right; collapse = false), right)

    step = SymBind(m, @λ z -> DiracTerm(z + 1))
    mapped = SymPushforward(@λ(z -> z + 1), m)
    @test equivalent(graph(step), mapped)
    @test alphaequiv(simplify(step), mapped)
    for chain in (SymBind(step, k), SymBind(mapped, k))
        g = graph(chain)
        @test equivalent(g, SymBind(m, @λ z -> Normal(z + 1, 1)))
        @test equivalent(g, Normal(1, sqrt(2)))
        @test simplify(chain) == tosym(Normal(1, sqrt(2)))
        @test samplingplan(chain) == tosym(Normal(1, sqrt(2)))
        @test alphaequiv(samplingplan(chain; collapse = false), chain)
        @test alphaequiv(simplify(chain; theories = (:statistical,)), chain)
    end
end

@testset "Constant kernels keep the mass of the omitted draw" begin
    m, n = tosym(Normal()), tosym(Cauchy())
    k = @λ x -> n
    unknown = LogWeight(@λ(x -> -abs(x)), m)
    for (base, expected) in (
        m => n,
        Scale(3.0, m) => Scale(3.0, n),
        ZeroMeasure() => ZeroMeasure(),
        LebesgueTerm() => Scale(Inf, n),
        unknown => Scale(Mass(unknown), n),
    )
        t = SymBind(base, k)
        @test equivalent(graph(t), expected)
        @test alphaequiv(simplify(t), expected)
        @test alphaequiv(samplingplan(t; collapse = false), t)
    end
    @test simplify(Mass(SymBind(Scale(3, m), k))) == 3.0
    @test simplify(Mass(simplify(SymBind(Scale(3, m), k)))) == 3.0
    likelihood = @λ x -> Normal(x, 1)
    # The root becomes equal to the original base. Reassociation must stop.
    @test equivalent(graph(SymBind(SymBind(m, likelihood), @λ y -> m)), m)
    weighted = SymBind(Scale(3.0, m), likelihood)
    @test equivalent(graph(weighted), Scale(3.0, Normal(0.0, sqrt(2))))
    @test simplify(weighted) == Scale(3.0, Normal(0.0, sqrt(2)))
    for ℓ in (-1000.0, 1000.0)
        t = SymBind(LogWeight(ℓ, m), k)
        @test equivalent(graph(t), LogWeight(ℓ, n))
        @test simplify(LogMass(simplify(t))) == ℓ

        # Forming 0 * Inf in linear space would lose this unit-mass pair.
        weighted = LogWeight(ℓ, m)
        opposing = LogWeight(-ℓ, m)
        cancelling = SymBind(Product(weighted, opposing), k)
        @test equivalent(graph(cancelling), n)
        @test simplify(cancelling) == n
        @test simplify(Mass(cancelling)) == simplify(Mass(simplify(cancelling))) == 1
        @test is_probability(cancelling) === true
        @test is_probability(weighted) === false
        @test is_probability(Normalize(weighted)) === true
        @test is_mutually_singular(weighted, m) === false
        @test simplify(SymPushforward(@λ(p -> p[3]), Product(weighted, opposing, n))) == n
        @test simplify(marginal(NamedProduct((a = weighted, b = opposing, c = n)), :c)) == n
        for base in (Scale(2.0, weighted), Power(weighted, 2), SymBind(weighted, likelihood))
            @test simplify(LogMass(simplify(SymBind(base, k)))) == simplify(LogMass(base))
        end
        indexed = IndexedProduct(1:3, @λ i -> LogWeight(ℓ, Normal(i, 1.0)))
        @test simplify(LogMass(simplify(marginal(indexed, 2)))) == 3ℓ
    end
    @test simplify(Mass(Product(ZeroMeasure(), LebesgueTerm()))) == 0
    @test is_probability(Product(Scale(0.1, m), Scale(10.0, n))) === true
    @test simplify(Mass(Product(Scale(3.0, m), Scale(10.0, n)))) == 30.0
    @test simplify(SymBind(Power(Scale(2.0, m), 3), k)) == Scale(8.0, n)
    @test is_probability(Product(LogWeight(4.0, m), LogWeight(-4.0, n))) === true
    @test simplify(Mass(Product(LogWeight(-744.0, m), LogWeight(700.0, n)))) ≈ exp(-44.0)
    a = variable(:a)
    balanced = Product(LogWeight(a, m), LogWeight(-a, n))
    @test eval_scalar(simplify(Mass(balanced)); a = 1000.0) == 1
    scaled(x) = Product(Scale(x, m), Scale(x, m), Scale(1e250, n))
    @test eval_scalar(simplify(Mass(scaled(a))); a = 1e-250) ≈ 1e-250
    tiny = ForwardDiff.Dual(1e-250, 1.0)
    for t in (scaled(tiny), simplify(SymBind(scaled(tiny), k)))
        mass = simplify(Mass(t))
        @test ForwardDiff.value(mass) ≈ 1e-250
        @test only(ForwardDiff.partials(mass)) ≈ 2.0
    end
    repeated = SymBind(Scale(a, m), @λ x -> Scale(a, n))
    logmass = simplify(LogMass(simplify(repeated)))
    value(c) = eval_scalar(logmass; a = c)
    # Differentiate both before and after constructing the symbolic model.
    explicit(c) = simplify(LogMass(simplify(SymBind(Scale(c, m), @λ x -> Scale(c, n)))))
    for c in (1e-250, 1e-160, 1e250)
        @test explicit(c) == value(c) == 2log(c)
        @test ForwardDiff.derivative(explicit, c) ≈ 2 / c
        @test ForwardDiff.derivative(value, c) ≈ 2 / c
    end

    pair = Joint(Scale(3, m), k)
    @test equivalent(graph(pair), Product(Scale(3, m), n))
    @test simplify(pair) == Product(Scale(3, m), n)
    @test alphaequiv(samplingplan(pair; collapse = false), pair)
    projected = SymPushforward(@λ(p -> p[2]), Product(m, n))
    @test equivalent(graph(projected), n)
    @test alphaequiv(samplingplan(projected; collapse = false), projected)
    @test simplify(projected) == n
    named = Joint(NamedProduct((x = m,)), @λ(r -> NamedProduct((y = n,))), :merge)
    @test alphaequiv(simplify(named), named)
    atom = variable(:atom)
    point = Joint(DiracTerm(atom), @λ x -> Normal(x, 1))
    expected = SymPushforward(@λ(y -> (atom, y)), Normal(atom, 1))
    @test equivalent(graph(point), expected)
    @test alphaequiv(simplify(point), expected)
end

@testset "Sharing a parameter record still exposes the likelihood" begin
    a, b, n, data = variable.((:a, :b, :n, :data))
    prior = NamedProduct((a = Exponential(1.0), b = Exponential(1.0)))
    kernel = @λ r -> NamedProduct((data = Gamma(k = symfield(r, :a), λ = symfield(r, :b))^n,))
    t = Joint(prior, kernel, :merge)
    params = (a = a, b = b)
    point = (; params..., data)
    @test equivalent(graph(kernel(params)), NamedProduct((data = Gamma(k = a, λ = b)^n,)))
    env = StageEnv(model_args = [n], conditioned = [data], eval_vars = [a, b])
    plan = compile_measure_logdensity(t, point, env)
    @test only(plan.schedules).stage == STAGE_CONDITION
    obs = [1.0, 2.0, 3.0]
    run = bind_stages!(StagedRunner(plan); n = 3, data = obs)
    @test @inferred(run(; a = 2.0, b = 1.0)) ≈ eval_scalar(plan.definition; a = 2.0, b = 1.0, n = 3, data = obs)
    @test_throws ArgumentError bind_stages!(StagedRunner(plan); n = 4, data = obs)

    # The point is outside the scope of the let's binder, even if it has the same name.
    m = LetTerm([a => sin(b)], Normal(a, 1))
    density = expand_logdensity(m, a)
    @test density isa LetTerm
    @test freevars(density) == Set([a, b])
    @test eval_scalar(density; a = 3.0, b = 1.0) ≈ logdensityof(Normal(sin(1.0), 1), 3.0)

    # A homogeneous Markov chain needs only the number of transitions. Reading
    # the unused time would keep an otherwise separable sum in the inner loop.
    step = @λ (time, previous) -> Normal(a * previous, 1.0)
    chain = Scan(Normal(), step, 2:n)
    p = compile_measure_logdensity(chain, data, env)
    @test all(s -> s.stage != STAGE_EVAL, p.schedules)
    evaluate = bind_stages!(StagedRunner(p); n = 3, data = obs)
    @test evaluate(; a = 0.5) ≈ eval_scalar(p.definition; n = 3, data = obs, a = 0.5)
end

@testset "Composition, reassociation and trace order" begin
    m = tosym(Normal(0, 1))
    k = @λ x -> Normal(x, 1)
    h = @λ x -> Cauchy(x, 1)
    left = SymBind(SymBind(m, k), h)
    right = SymBind(m, @λ x -> SymBind(Normal(x, 1), h))
    @test equivalent(graph(left), right)
    @test equivalent(graph(right), left)
    @test alphaequiv(simplify(left), simplify(right))
    @test alphaequiv(simplify(right), SymBind(Normal(0, sqrt(2)), h))
    @test alphaequiv(samplingplan(left; collapse = false), left)
    @test alphaequiv(samplingplan(right; collapse = false), right)

    # A map after a bind can move into the continuation. Both sides have
    # the same law, even if neither is cheaper than the other.
    x = variable(:x)
    f = @λ y -> y + x
    t = SymPushforward(f, SymBind(m, Lambda(x, Cauchy(x, 1))))
    inside = SymBind(m, @λ u -> SymPushforward(f, Cauchy(u, 1)))
    @test equivalent(graph(t), inside)
    @test freevars(simplify(t)) == Set([x])
    # A duplicated coordinate is still one draw.
    duplicated = SymBind(m, @λ z -> DiracTerm((z, z)))
    joint = simplify(duplicated)
    @test !equivalent(graph(duplicated), Product(m, m))
    a, b = rand(Xoshiro(42), materialize(joint))
    @test a == b
end

@testset "A generative plan consumes exactly the original draws" begin
    prior = Normal()
    shared = SymPushforward(@λ(x -> (x, x)), prior)
    separate = Product(prior, prior)
    chain = SymBind(prior, @λ x -> Normal(2x, 0.5))
    for seed in (1, 42, 730)
        for (model, draw) in (
            (shared, rng -> (x = rand(rng, prior); (x, x))),
            (separate, rng -> (rand(rng, prior), rand(rng, prior))),
            (chain, rng -> rand(rng, Normal(2rand(rng, prior), 0.5))),
        )
            planned = materialize(samplingplan(model; collapse = false))
            actual, expected = Xoshiro(seed), Xoshiro(seed)
            @test rand(actual, planned) == draw(expected)
            @test rand(actual, UInt64) == rand(expected, UInt64)
        end
    end
    # An array sampler may draw in batches. Even if all distributions are
    # identical, drawing one value per index can consume a different stream.
    for d in (Normal(), Exponential())
        model = IndexedProduct(1:32, @λ i -> d)
        trace = samplingplan(model; collapse = false)
        @test trace isa IndexedProduct
        @test samplingplan(model) isa Power
        actual, expected = Xoshiro(42), Xoshiro(42)
        @test rand(actual, materialize(trace)) == [rand(expected, d) for _ in 1:32]
        @test rand(actual, UInt64) == rand(expected, UInt64)
    end
    # A sampler can round differently after a change of parameters. The
    # next step may use that last bit to choose a branch.
    s = variable(:s)
    for d in (Normal(0., inv(sqrt(s))), Exponential(λ = exp(s)), Normal(1 / (1 + exp(-s)), 1.))
        model = tosym(d)
        trace = samplingplan(model; collapse = false)
        @test alphaequiv(trace, model)
        @test !alphaequiv(densityplan(model), model)
        for x in (0.11, 0.5, 3.4, 8.5)
            draw(t, seed) = rand(Xoshiro(seed), materialize(t, Dict(s => x)))
            @test all(seed -> draw(trace, seed) == draw(model, seed), 1:20)
        end
    end
end

@testset "Gaussian marginalization through deterministic intermediates" begin
    k = @λ y -> Normal(y, 1)
    fields = @λ x -> (a = x + 1, b = 1)
    read = @λ r -> Normal(symfield(r, :a), symfield(r, :b))
    t = SymBind(SymPushforward(fields, Normal()), read)
    @test equivalent(graph(t), Normal(1.0, sqrt(2)))
    @test simplify(t) == tosym(Normal(1.0, sqrt(2)))

    for slope in (-2.0, 0.5, 2.0)
        prior = Normal(1.0, 2.0)
        f = @λ x -> slope * x + 3.0
        model = SymBind(SymPushforward(f, prior), k)
        direct = @λ x -> Normal(slope * x + 3.0, 1)
        expected = Normal(slope + 3.0, sqrt(4slope^2 + 1))
        @test equivalent(graph(model), expected)
        @test simplify(model) == simplify(SymBind(prior, direct)) == tosym(expected)
        @test alphaequiv(samplingplan(model; collapse = false), model)
        # Check the posterior as well as the marginal against the joint density.
        x, y = 0.7, 2.2
        posterior = materialize(simplify(condition_measure(Joint(prior, direct), 2, y)))
        @test logdensityof(posterior, x) ≈ logdensityof(prior, x) + logdensityof(Normal(slope * x + 3, 1), y)
    end
    for kernel in ((@λ x -> Normal(x^2 + 1, 1)), (@λ x -> Normal(2x + 1, exp(x))))
        @test simplify(SymBind(Normal(), kernel)) isa SymBind
    end

    # The exchange, map composition and conjugate collapse all happen in one graph.
    shifted = SymBind(Normal(), @λ z -> DiracTerm(z + 1))
    indirect = SymBind(shifted, @λ z -> SymBind(Cauchy(), @λ x -> Normal(x + z, 1)))
    expected = SymBind(Cauchy(), @λ x -> Normal(1.0 + x, sqrt(2)))
    @test equivalent(graph(indirect), expected)
    @test alphaequiv(simplify(indirect), expected)
end

@testset "Independent bind exchange exposes a Gaussian marginal" begin
    x, y = variable.((:x, :y))
    model(m, n) = SymBind(m, Lambda(x, SymBind(n, Lambda(y, Normal(x + y, 1)))))
    swapped(m, n) = SymBind(n, Lambda(y, SymBind(m, Lambda(x, Normal(x + y, 1)))))
    t = model(Normal(), Cauchy())
    expected = SymBind(Cauchy(), @λ y -> Normal(y, sqrt(2)))
    g = graph(t)
    @test equivalent(g, swapped(Normal(), Cauchy()))
    @test equivalent(g, expected)
    @test alphaequiv(simplify(t), expected)
    @test alphaequiv(simplify(swapped(Normal(), Cauchy())), expected)
    trace = samplingplan(t; collapse = false)
    @test alphaequiv(trace, t)
    @test rand(Xoshiro(73), materialize(t)) == rand(Xoshiro(73), materialize(trace))
    @test equivalent(graph(model(LebesgueTerm(), CountingTerm())), swapped(LebesgueTerm(), CountingTerm()))
    for n in (Cauchy(x, 1), Scale(Inf, Cauchy()), LogWeight(@λ(v -> abs(v)), Cauchy()))
        @test !equivalent(graph(model(Normal(), n)), swapped(Normal(), n))
    end
    # The continuation still refers to the outer draw, so it can't be lifted out.
    dependent = model(Normal(), Cauchy(x, 1))
    @test isempty(freevars(simplify(dependent)))
    @test alphaequiv(simplify(dependent), dependent)
end

@testset "The shared binder theory preserves call-by-value sharing" begin
    x, u, v = variable.((:x, :u, :v))
    twice = @λ t -> t + t
    shared = LetTerm([u => sin(x)], u + u)
    # Simultaneous arguments, even when a free variable of the second argument
    # happens to be the first variable bound by the function.
    both = Lambda((x, u), (x + x) + u)(sin(v), x)
    wanted = LetTerm([u => sin(v)], (u + u) + x)
    inner = LetTerm([v => sin(x)], v + v)
    nested = LetTerm([u => inner], (u + u) + v)
    flat = LetTerm([x => sin(x), u => x + x], (u + u) + v)
    for rules in (S.assemble_egraph_theory(), SC.assemble_codegen_theory(StageEnv()))
        @test equivalent(graph(twice(sin(x)), rules), shared)
        @test equivalent(graph(both, rules), wanted)
        @test equivalent(graph(nested, rules), flat)
        @test equivalent(graph(LetTerm([u => 2x], x), rules), x)
        @test equivalent(graph(LetTerm([u => x + 1, v => u], v * 2), rules), (x + 1) * 2)
    end
    @test freevars(beta_reduce(both)) == Set([x, v])
    @test alphaequiv(simplify(nested), flat)
    @test eval_scalar(scoped_cse_and_licm(nested); x = 0.5, v = 1.0) == 4sin(0.5) + 1
    subtract = @λ (a, b) -> a - b
    @test beta_reduce(subtract(u, v)) == u - v
    @test eval_scalar(beta_reduce(subtract(1, 2))) == -1
    @test_throws ArgumentError beta_reduce(twice(1, 2))
    for optimize in (true, false)
        # The definition is also the fallback for nonfinite results. Both
        # paths need to infer the return type for the public call to infer it.
        difference = bind_stages!(StagedRunner(compile_staged(subtract(u, v); optimize)))
        for (a, b) in ((1, 2), (1.0, 2.0), (ForwardDiff.Dual(1.0, 1.0), 2.0))
            @test @inferred(difference(; u = a, v = b)) === a - b
            allocated(difference, a, b)
            @test allocated(difference, a, b) == 0
        end
        simultaneous = bind_stages!(StagedRunner(compile_staged(both; optimize)))
        @test simultaneous(; x = 3.0, v = 0.5) == 2sin(0.5) + 3.0
        strict = bind_stages!(StagedRunner(compile_staged((@λ a -> 1)(log(x)); optimize)))
        @test_throws DomainError strict(; x = -1.5)
    end

    # Expanding even one intermediate value at every step costs 2^depth.
    depth = 16
    chain = foldl((t, _) -> twice(t), 1:depth; init = sin(x))
    plan = compile_staged(chain)
    for reduced in (beta_reduce(chain), simplify(chain), SC.optimize_scalar(chain, StageEnv()), plan.eval_expr)
        @test occurrences(reduced, Apply) == 0
        @test occurrences(reduced, SymCall) == depth + 1
        @test eval_scalar(reduced; x = 0.5) == 2^depth * sin(0.5)
    end
    run = bind_stages!(StagedRunner(plan))
    for point in (0.5, ForwardDiff.Dual(0.5, 1.0))
        @test @inferred(run(; x = point)) == 2^depth * sin(point)
        allocated(run, point)
        @test allocated(run, point) == 0
    end
    @test ForwardDiff.derivative(t -> run(; x = t), 0.5) == 2^depth * cos(0.5)

    # An alias for a tuple of variables isn't necessarily a record to unpack.
    names = [variable(:pair) for _ in 1:depth]
    pairs = [v => TupleTerm([p, p]) for (v, p) in zip(names, [x; names[1:end-1]])]
    packed = LetTerm(pairs, last(names))
    @test occurrences(simplify(packed), TupleTerm) == depth
end

@testset "A closure captures a value before a later binding shadows it" begin
    x, u, f, z = variable.((:x, :u, :f, :z))
    for later in (u, variable(:u))
        term = LetTerm([u => x + 1, f => Lambda(z, u * z), later => u + 2], Apply(f, later))
        for t in (term, beta_reduce(term), scoped_cse_and_licm(term), simplify(term))
            @test freevars(t) == Set([x])
            @test eval_scalar(t; x = 2) == 15
        end
        for optimize in (true, false)
            run = bind_stages!(StagedRunner(compile_staged(term; optimize)))
            @test run(; x = 2) == 15
            @test ForwardDiff.derivative(a -> run(; x = a), 2.0) == 8
        end
    end
end

@testset "Shared data and coefficients inside sums" begin
    x, θ, i, u = variable.((:x, :θ, :i, :u))
    env = StageEnv(conditioned = [x], eval_vars = [θ])
    rows = eachindex(x)
    expr = Sum(i, rows, (@λ v -> θ * (v + v))(x[i]))
    narrowed = Sum(i, rows, θ * LetTerm([u => x[i]], u + u))
    g = graph(expr, SC.assemble_codegen_theory(env))
    @test equivalent(g, narrowed)
    @test equivalent(g, SC.optimize_scalar(expr, env))
    for t in (expr, Sum(i, rows, LetTerm([u => sin(θ)], (u + u) * x[i])),
              LetTerm([u => sin(θ)], Sum(i, rows, u * x[i]) + u))
        plan = compile_staged(t, env)
        @test only(plan.schedules).stage == STAGE_CONDITION
        data = [1.0, 2.0, 3.0]
        run = bind_stages!(StagedRunner(plan); x = data)
        direct(a) = eval_scalar(t; x = data, θ = a)
        @test run(; θ = 0.25) ≈ direct(0.25)
        @test ForwardDiff.derivative(a -> run(; θ = a), 0.25) ≈ ForwardDiff.derivative(direct, 0.25)
    end

    # A shared summary can feed another loop. Only independent summaries
    # can use the same pass, even when both have the same domain.
    v = variable(:v)
    total = Sum(i, rows, x[i])
    squares = Sum(i, rows, x[i]^2)
    shifted = Sum(i, rows, x[i] - u)
    together = LetTerm([u => total, v => squares], u + v + u * v)
    dependent = LetTerm([u => total, v => shifted], (u + v) * θ + u)
    for (t, kinds) in ((together * θ, [:fused]), (sin(together) * θ, [:fused]),
                       (dependent, [:loop, :loop]))
        plan = compile_staged(t, env)
        @test [s.kind for s in plan.schedules] == kinds
        @test all(s -> s.stage == STAGE_CONDITION, plan.schedules)
        data = [1.0, 3.0, -2.0]
        run = bind_stages!(StagedRunner(plan); x = data)
        @test run(; θ = 2.0) == eval_scalar(t; x = data, θ = 2.0)
    end
end

@testset "Strict projections and let bindings" begin
    x, u, v = variable.((:x, :u, :v))
    pair = TupleTerm([x + 1, 2x])
    table = Tabulate(3:7, @λ i -> x + i)
    read = Tabulate(3:7, @λ i -> v[i])[2]
    projected = SC.optimize_scalar(read, StageEnv())
    @test projected isa SymCall && projected.op === SC._table_element
    for rules in (S.assemble_egraph_theory(), SC.assemble_codegen_theory(StageEnv()))
        @test equivalent(graph(pair[1], rules), x + 1)
        @test equivalent(graph(table[2], rules), x + 4)
        @test equivalent(graph(read, rules), projected)
    end
    @test simplify(pair[1]) == x + 1
    @test SC.optimize_scalar(pair[1], StageEnv()) == x + 1
    @test simplify(pair[3]) == pair[3]
    @test alphaequiv(simplify(table[0]), table[0])
    @test alphaequiv(simplify(table[6]), table[6])
    plan = compile_staged(read)
    @test isempty(plan.schedules)
    run = bind_stages!(StagedRunner(plan))
    @test run(; v = collect(11.0:20.0)) == 14.0
    @test run(; v = 11:20) == 14
    @test_throws BoundsError run(; v = ones(4))
    summary = Tabulate(1:3, @λ j -> Sum(1:5, @λ i -> v[i, j]))[2]
    @test occurrences(SC.optimize_scalar(summary, StageEnv()), Tabulate) == 1

    # Shape constraints belong to the definition even when the arithmetic
    # result is discarded. The same variables can be scalars or arrays.
    X, β = variable.((:X, :β))
    for t in (TupleTerm([x, X * β])[1], symfield((a = x, b = X * β), :a),
              LetTerm([u => X * β], x), (@λ u -> x)(X * β))
        run = bind_stages!(StagedRunner(compile_staged(t)))
        @test run(; x = 2.0, X = ones(2, 3), β = ones(3)) == 2.0
        @test_throws DimensionMismatch run(; x = 2.0, X = ones(2, 3), β = ones(2))
    end
    add = bind_stages!(StagedRunner(compile_staged(LetTerm([u => v + 1], x))))
    @test_throws MethodError add(; x = 2.0, v = ones(2))

    # Reading only a single field or taking just one branch must not erase an error.
    for t in (
        TupleTerm([x, log(x)])[1],
        symfield((a = x, b = log(x)), :a),
        LetTerm([u => log(x)], x),
        LetTerm([u => log(x)], IfTerm(symgt(x, 0), u, x)),
        (@λ a -> 1)(log(x)),
        Tabulate(1:2, @λ i -> log(x + i))[2],
    )
        @test_throws DomainError eval_scalar(t; x = -1.5)
        @test_throws DomainError eval_scalar(simplify(t); x = -1.5)
        run = bind_stages!(StagedRunner(compile_staged(t)))
        @test_throws DomainError run(; x = -1.5)
        @test run(; x = 2.0) == eval_scalar(t; x = 2.0)
    end
end

end # module
