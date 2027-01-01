module ExplainTests

using Test, ForwardDiff
using MeasureTheory, MeasureTheory.Symbolic
import MeasureTheory.SymbolicCodegen as SC

@testset "Saturation proposals and the chosen extraction are distinct" begin
    a, b, g, z, n, y = variable.((:a, :b, :g, :z, :n, :y))
    m = IndexedProduct(1:n, @λ i -> Normal(a[g[i]] + b * z[i], 1.))
    env = StageEnv(model_args = [g, z, n], conditioned = [y], eval_vars = [a, b], dims = Dict(a => 4))
    for budget in (0, 1 << 26)
        workload = Workload(memory_budget = budget)
        p = compile_measure_logdensity(m, y, env; workload)
        r = explain(p)
        @test r.optimized
        @test r.binding === :unbound
        @test r.workload === workload
        @test [s.stage for s in r.stages] == [STAGE_MODEL_ARGS, STAGE_CONDITION, STAGE_EVAL]
        @test Set(r.stages[1].inputs) == Set([:g, :z, :n])
        @test r.stages[2].inputs == [:y]
        @test Set(r.stages[3].inputs) == Set([:a, :b])
        @test (:grouped_qr in r.stages[2].loops) == (budget > 0)
        @test (:grouped_unique in r.stages[3].loops) == (budget > 0)
        s = only(r.saturation)
        @test s.phase === :scalar
        @test s.iterations > 0 && s.nodes >= s.classes > 0
        @test s.reason === :saturated
        @test Dict(s.alternatives)[:grouped] > 0
        best = only(filter(c -> c.selected, r.candidates))
        @test best.score == best.preparation + best.evaluation * workload.expected_evaluations
        @test best.bytes <= workload.memory_budget
        @test all(c -> c.bytes > budget || best.score <= c.score, r.candidates)
        @test occursin("chosen", repr(r))
        empty!(s.alternatives)
        @test !isempty(only(explain(p).saturation).alternatives)
    end
    d = SC.PlanDiagnostics(Workload())
    SC.optimize_scalar(Sum(1:n, @λ(i -> a * z[i])), env;
        diagnostics = d, budget = SC.SaturationParams(timeout = 1, timer = false))
    @test only(d.saturation).reason === :timeout
end

@testset "Analytic definitions survive disabled scalar optimization" begin
    p, y = variable.((:p, :y))
    for (model, rule) in (
        (SymBind(Bernoulli(p), @λ(x -> Normal(IfTerm(x, 1., -1.), 1.))), :finite_sum),
        (SymBind(Normal(), @λ(x -> Normal(2x + p, 1.))), :conjugacy),
        (Superpose(Scale(0.4, Normal(p, 1.)), Scale(0.6, Normal())), :superpose),
    )
        for optimize in (true, false)
            plan = compile_measure_logdensity(model, y; optimize)
            r = explain(plan)
            @test r.optimized === optimize
            @test [s.phase for s in r.saturation] == (optimize ? [:measure, :scalar] : [:measure])
            @test Dict(first(r.saturation).alternatives)[rule] > 0
            b = bind_stages!(StagedRunner(plan))
            args = (p = 0.2, y = 1.)
            call = explain(b, args)
            @test call.value == b(; args...)
            @test call.path === (optimize ? :optimized : :definition)
            @test call.reason === (optimize ? :optimized : :disabled)
        end
    end
    @test isempty(explain(compile_staged(3.)).saturation)
end

@testset "An inner loop is not a second pass over the observations" begin
    x = variable(:x)
    nested = Sum(1:4, @λ i -> Sum(1:3, @λ j -> x[i, j]))
    plan = compile_staged(nested; optimize = false)
    @test length(plan.schedules) == 1
    outer = first(plan.schedules)
    @test outer.domain == 1:4
    @test only(outer.nested).domain == 1:3
    @test last(explain(plan).stages).loops == [:loop, :loop]
    @test isempty(compile_staged(@λ(i -> Sum(1:3, @λ(j -> x[i, j]))); optimize = false).schedules)
end

@testset "Binding records survive reuse and changes in data" begin
    n, y, a = variable.((:n, :y, :a))
    env = StageEnv(model_args = [n], conditioned = [y], eval_vars = [a])
    runner = StagedRunner(compile_measure_logdensity(Power(Normal(a, 1.), n), y, env))
    data = [1., 2.]
    bind(x) = bind_stages!(runner; n = length(x), y = x)
    firstcall = bind(data)
    second = bind(data)
    @test explain(firstcall).binding === :ready
    @test all(s -> s.status === :computed, explain(firstcall).stages[1:2])
    @test all(s -> s.status === :reused, explain(second).stages[1:2])
    @test preparation_counts(runner) == [1, 1]
    data[1] = 0.
    changed = bind(data)
    @test [s.status for s in explain(changed).stages[1:2]] == [:reused, :computed]
    @test all(s -> s.status === :reused, explain(second).stages[1:2])
    @test explain(changed, (a = 1.,)) == (value = changed(; a = 1.), path = :optimized, reason = :optimized)
    @test explain(changed, (a = big"1.0",)).reason === :precision
    @test explain(changed, (a = Inf,)).reason === :unusable_result
    @test_throws ArgumentError explain(changed, (z = 1.,))
    @test ForwardDiff.derivative(t -> explain(changed, (a = t,)).value, 0.5) ≈ 1
    @test preparation_counts(runner) == [1, 2]
    empty = bind(Float64[])
    @test explain(empty).binding === :empty_domain
    @test explain(empty, (a = 1.,)).path === :definition
    @test explain(empty, (a = 1.,)).value == empty(; a = 1.) == 0
    @test explain(bind(Float64[])).binding === :empty_domain
    @test explain(bind([Inf, 1.])).binding === :summary_rejected
    @test explain(bind(data)).binding === :ready
end

end # module
