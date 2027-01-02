module ReductionStagingTests

using Test
using ForwardDiff
using LinearAlgebra: dot
using MeasureTheory: SymbolicCodegen as SC
using MeasureTheory.SymbolicCodegen
using MeasureTheory.SymbolicCodegen.Metatheory: addexpr!, union!, rebuild!

@testset "Numeric reductions and staged evaluation" begin
    @testset "A product of reductions keeps duplicates and independent identities" begin
        m = SC.ProductMonoid([
            SC.SumMonoid(), SC.ProdMonoid(), SC.AllTrueMonoid(), SC.SumLogMonoid(), SC.WelfordMonoid(),
        ])
        rows = SC.NonEmpty([2, 4, 2, 4])
        row(i) = (i, i, i < 4, i, i)
        total, product, ok, logs, moments = SC.reduce_over(m, rows, row)
        @test (total, product, ok) == (12, 64, false)
        @test logs ≈ sum(log, rows)
        @test moments == SC.Moments(length(rows), 2, 1f0, 4.0)
        @test SC.sumsq_about(moments, 2.5, 0.5) ≈ sum(i -> ((i - 2.5) / 0.5)^2, rows)
        identities = SC.reduce_over(m, Int[], row)
        @test identities == (0.0, 1.0, true, 0.0, SC.Moments(0, 0.0, 0.0, 0.0))
        @test_throws ArgumentError SC.reduce_over(m, SC.NonEmpty(Int[]), row)

        # A guard failure discards partial results and stops before the invalid row.
        visited = Int[]
        function guarded(i)
            push!(visited, i)
            return row(i)
        end
        @test SC.reduce_guarded(m.monoids, [2, 4, -1, 3], >(0), guarded) == (false, identities...)
        @test visited == [2, 4]
    end

    @testset "Sequential let bindings share one data pass" begin
        x, u, v, θ = variable.((:x, :u, :v, :θ))
        expr = LetTerm([u => Sum(eachindex(x), @λ i -> x[i]), v => 2u], (u + v) * θ)
        data = [1.0, 3.0, -2.0]
        @test eval_scalar(scoped_cse_and_licm(expr); x = data, θ = 2.0) == 6 * sum(data)
        plan = compile_staged(expr, StageEnv(conditioned = [x], eval_vars = [θ]))
        @test only(plan.schedules).stage == STAGE_CONDITION
        @test count(b -> last(b) isa Reduction, SC.prepared_bindings(plan)) == 1
        bound = bind_stages!(StagedRunner(plan); x = data)
        @test bound(; θ = -1.0) == -3 * sum(data)
        @test ForwardDiff.derivative(t -> bound(; θ = t), 2.0) == 3 * sum(data)
    end

    @testset "Data guards fuse with summaries and parameter guards stay live" begin
        n, x, mask, θ = variable.((:n, :x, :mask, :θ))
        env = StageEnv(model_args = [n], conditioned = [x, mask], eval_vars = [θ])
        expr = Sum(1:n, @λ i -> IfTerm(symand(symeq(mask[i], true), symgt(θ, 0)), θ * log(x[i]), -Inf))
        plan = compile_staged(expr, env)
        pass = only(plan.schedules)
        @test (pass.stage, pass.kind) == (STAGE_CONDITION, :guarded_fused)
        runner = StagedRunner(plan)
        bind(xs) = bind_stages!(runner; n = length(xs), x = xs, mask = xs .> 0)
        valid = bind([2.0, 3.0])
        @test valid(; θ = 2.0) ≈ 2 * log(6)
        @test valid(; θ = -2.0) == -Inf
        @test bind([-1.0, 3.0])(; θ = 2.0) == -Inf
        @test bind(Float64[])(; θ = -2.0) == 0.0
        @test bind([2.0, 5.0])(; θ = 1.0) ≈ log(10)
    end

    @testset "A nonfinite rewrite retries the original arithmetic" begin
        x, a, b = variable.((:x, :a, :b))
        expr = Sum(eachindex(x), @λ i -> (x[i] * a) * b)
        env = StageEnv(conditioned = [x], eval_vars = [a, b])
        plan = compile_staged(expr, env)
        @test all(s -> s.stage != STAGE_EVAL, plan.schedules)
        # a * b underflows, but each original summand is representable.
        bound = bind_stages!(StagedRunner(plan); x = [1e200, 2e200])
        @test bound(; a = 1e-200, b = 1e-200) ≈ 3e-200

        power = a^b
        safe = SC.totalize(power)
        @test eval_scalar(safe; a = -2.0, b = 3.0) == -8
        @test isnan(eval_scalar(safe; a = -2.0, b = 0.5))
        @test isnan(eval_scalar(safe; a = NaN, b = 0.0))
        A = [1 2; 3 4]
        @test eval_scalar(safe; a = A, b = 2) == A * A
        run = StagedRunner(compile_staged(power))
        @test_throws DomainError run(; a = -2.0, b = 0.5)
        @test run(; a = NaN, b = 0.0) == 1
    end

    @testset "The dot product rewrite preserves dimensions and integer arithmetic" begin
        x, y = variable.((:x, :y))
        original = dot(x, y)
        expr = SC.desugar(original)
        env = StageEnv(conditioned = [x], eval_vars = [y])
        run = StagedRunner(compile_staged(expr, env; definition = original))
        @test run(; x = [2.0, -1.0], y = [3.0, 4.0]) == 2
        @test_throws DimensionMismatch run(; x = [1.0], y = [2.0, 3.0])
        @test_throws DimensionMismatch run(; x = Float64[], y = [2.0])
        xs, ys = Int8[127, 127], Int8[2, 2]
        @test isnan(eval_scalar(expr; x = xs, y = ys))
        @test run(; x = xs, y = ys) == dot(xs, ys)
    end

    @testset "Domain sizes count actual elements" begin
        n, x = variable.((:n, :x))
        for stop in (-2, 0, 2.5, 4)
            @test eval_scalar(domain_length_expr(1:n); n = stop) == length(1:stop)
        end
        data = [1 2 3; 4 5 6]
        for domain in ((2, 1, 2), eachindex(x), axes(x, 2))
            @test is_finite_domain(domain)
            @test eval_scalar(domain_length_expr(domain); x = data) == length(eval_scalar(domain; x = data))
        end
    end

    @testset "Tabulation pays off only with space and reuse" begin
        x, θ = variable.((:x, :θ))
        env = StageEnv(conditioned = [x], eval_vars = [θ], dims = Dict(x => (4,)))
        rows = 1:length(x)
        direct = Sum(rows, @λ i -> θ[i] * log(x[i]))
        table = Tabulate(rows, @λ j -> log(x[j]))
        cached = Sum(rows, @λ i -> θ[i] * table[i])
        graph = SC.term_graph(direct)
        union!(graph, graph.root, addexpr!(graph, alphacanonicalize(cached)))
        rebuild!(graph)
        function choose(bytes, calls)
            wl = Workload(memory_budget = bytes, expected_evaluations = calls, default_loop_trip = 1)
            return extract_workload_optimal(analyze_egraph_stages(graph, env, wl))
        end
        bytes = 4 * sizeof(Float64)
        @test alphaequiv(choose(bytes, 100), cached)
        @test alphaequiv(choose(bytes - 1, 100), direct)
        @test alphaequiv(choose(bytes, 1), direct)

        plan = compile_staged(cached, env)
        @test any(s -> s.stage == STAGE_CONDITION && s.kind == :tabulate, plan.schedules)
        runner = StagedRunner(plan)
        # The size hint affects the choice, never the bound data's shape.
        for xs in ([1.0, 2.0, 4.0], [5.0, 3.0])
            weights = collect(eachindex(xs))
            @test runner(; x = xs, θ = weights) ≈ dot(weights, log.(xs))
        end
    end
end

end # module
