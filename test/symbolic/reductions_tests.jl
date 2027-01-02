# Tests of `MeasureTheory.SymbolicCodegen` on expressions of numbers and arrays, without measures.

using Test
using MeasureTheory: SymbolicCodegen as SC
using MeasureTheory.SymbolicCodegen:
    SymTerm, Variable, variable, var_id, var_name,
    Lambda, @λ, Apply, LetTerm, SymCall, GetIndex, TupleTerm, IfTerm,
    symeq, symgt, symge, symle, freevars, substitute, beta_reduce, alphacanonicalize, alphaequiv,
    Sum, Prod, Maximum, Minimum, LogSumExp, AllTrue, SumLog, WelfordSummary,
    Reduction, GuardedReduction, Tabulate,
    Stage, STAGE_COMPILE, STAGE_MODEL_ARGS, STAGE_CONDITION, STAGE_EVAL,
    StageEnv, stageof, Workload,
    analyze_egraph_stages,
    scoped_cse_and_licm, compile_staged, StagedRunner, bind_stages!,
    eval_scalar, emit_julia_expr
using ForwardDiff
using LinearAlgebra: dot
using LogExpFunctions: logsumexp, log1pexp
using MeasureTheory.SymbolicCodegen.Metatheory: EGraph, addexpr!, union!, rebuild!
using Random

@testset "SymbolicCodegen standalone scalar & reduction algebra" begin
    @testset "Binder hygiene: nested binders, idempotence, subterm non-capture, and LetTerm" begin
        n, m = variable(:n), variable(:m)
        A = variable(:A)

        # Nested sums with exchanged indices are not alpha-equivalent
        s_ij = Sum(1:n, @λ i -> Sum(1:m, @λ j -> A[i, j]))
        s_ji = Sum(1:n, @λ i -> Sum(1:m, @λ j -> A[j, i]))
        s_ab = Sum(1:n, @λ a -> Sum(1:m, @λ b -> A[a, b]))

        @test !alphaequiv(s_ij, s_ji)
        @test alphaequiv(s_ij, s_ab)
        @test freevars(s_ij) == Set([n, m, A])

        # Idempotence of `alphacanonicalize`
        c1 = alphacanonicalize(s_ij)
        c2 = alphacanonicalize(c1)
        @test c1 == c2

        # Canonicalizing a subterm of a canonical term doesn't capture the outer variable
        inner_canon_subterm = (c1.map::Lambda).body # `Sum(1:m, @λ _b1 -> A[_b2, _b1])`, where `_b2` is free
        re_canon_inner = alphacanonicalize(inner_canon_subterm)
        inner_lam = (re_canon_inner::Reduction).map::Lambda
        @test length(freevars(re_canon_inner)) == 3 # `m`, `A` and `_b2`
        @test !(inner_lam.vars[1] in freevars(re_canon_inner))

        # Sequential `LetTerm` scoping & capture-avoiding substitution
        x = variable(:x)
        u = variable(:u)
        v = variable(:v)
        lt = LetTerm([u => x + 1, v => 2 * u], u + v)
        @test freevars(lt) == Set([x])
        @test eval_scalar(lt, Dict(x => 4)) == 5 + 10

        # Substituting `x => u + 10` (containing free `u`!) must freshen bound `u` without capture
        u_free = u
        lt_sub = substitute(lt, x => (u_free + 10))
        @test eval_scalar(lt_sub, Dict(u_free => 3)) == (3 + 10 + 1) + 2 * (3 + 10 + 1)

        # Multi-set / gather duplicate semantics: `Sum([1, 1, 2], f) == 2*f(1) + f(2)`
        vec_v = [10.0, 20.0, 30.0]
        dup_sum = Sum([1, 1, 2], @λ i -> vec_v[i])
        @test eval_scalar(dup_sum) == 2 * 10.0 + 20.0
    end

    @testset "The stage at which an e-class can be computed" begin
        x_ev = variable(:x_ev)
        y_ev = variable(:y_ev)
        d_cond = variable(:d_cond)
        senv = StageEnv(d_cond => STAGE_CONDITION, x_ev => STAGE_EVAL, y_ev => STAGE_EVAL)
        first_stage(ana, id) = minimum(c -> c.stage, SC.candidates(ana, id))

        # `exp(x_ev)` and `log(y_ev)` are equal. No variable is in both, but each needs one that is known last.
        g1 = EGraph{SymTerm}(exp(x_ev))
        id1 = g1.root
        id2 = addexpr!(g1, log(y_ev))
        union!(g1, id1, id2)
        rebuild!(g1)
        ana1 = analyze_egraph_stages(g1, senv)
        @test first_stage(ana1, id1) == STAGE_EVAL

        # `x_ev - x_ev` is equal to a literal, which needs nothing
        g2 = EGraph{SymTerm}(x_ev - x_ev)
        r2 = g2.root
        union!(g2, r2, addexpr!(g2, 0))
        rebuild!(g2)
        ana2 = analyze_egraph_stages(g2, senv)
        @test first_stage(ana2, r2) == STAGE_COMPILE
        @test SC.extract_workload_optimal(ana2) == 0

        # The body of a sum has a free loop variable, the sum itself doesn't
        s_term = Sum(1:10, @λ i -> d_cond[i]^2)
        g3 = EGraph{SymTerm}(s_term)
        ana3 = analyze_egraph_stages(g3, senv)
        @test first_stage(ana3, g3.root) == STAGE_CONDITION

        # Earlier definitions can use a surrounding loop variable even if
        # a later definition shadows it. Its work still runs inside the loop.
        i, u = variable(:i), variable(:u)
        body = LetTerm([u => sin(i), i => 1], u)
        g4 = EGraph{SymTerm}(Sum(i, 1:10, body))
        id4 = addexpr!(g4, body)
        ana4 = analyze_egraph_stages(g4, senv)
        local_value = only(SC.candidates(ana4, id4))
        @test local_value.open == [i]
        @test local_value.preparation == 0
        @test only(local_value.costs).first == [i]
    end

    @testset "Every rule respects the input names of its graph" begin
        i = variable(:i)
        x = only(alphacanonicalize(Lambda(i, i)).vars)
        env = StageEnv(eval_vars = [x])
        rules = SC.assemble_codegen_theory(env)
        budget = SC.SaturationParams(timeout = 12, timer = false)
        # Renaming this lambda in isolation would reuse the name of x.
        for diagnostics in (nothing, SC.PlanDiagnostics(Workload()))
            g = SC.term_graph(sin(x) + Sum(i, 1:5, sin(i)))
            SC._saturate!(diagnostics, :scalar, g, rules, budget)
            ana = analyze_egraph_stages(g, env)
            @test x ∉ ana.binders
            @test all(c -> isempty(c.open) && c.stage == STAGE_EVAL, SC.candidates(ana, g.root))
        end
        # A different graph is free to use that binder again.
        @test SC._canonical(Lambda(i, i)) == Lambda(x, x)
    end

    @testset "Extracting a nested let cannot introduce an input" begin
        a, b, c, d, w = variable.((:a, :b, :c, :d, :w))
        # The input came from opening another canonicalized term.
        x = only(alphacanonicalize(Lambda(a, a)).vars)
        branch = LetTerm([b => x - a, w => c], IfTerm(symgt(d, 0), d, b))
        condition = LetTerm([a => LetTerm([d => c], w)], symgt(w, 0))
        t = LetTerm([c => a - a, w => (@λ z -> a + a)(branch)], (@λ z -> a)(condition))
        env = Dict(a => 1, x => -4, d => 1)
        optimized = SC.optimize_scalar(t, StageEnv())
        @test freevars(optimized) ⊆ freevars(t)
        @test eval_scalar(optimized, env) == eval_scalar(t, env) == 1
        @test StagedRunner(compile_staged(t))(env) == 1
    end

    @testset "512-chunk `SumLogMonoid` (> 1024 elements, extreme exponents, and ForwardDiff.Dual)" begin
        rng = Random.Xoshiro(123)
        # 2500 elements (> 2^1024 if un-renormalized!) with wide scale variation `2^-40 .. 2^40`
        xs = exp2.(80.0 .* (rand(rng, 2500) .- 0.5))
        v_x = variable(:xs)
        sl = SumLog(1:2500, @λ i -> v_x[i])
        val_fast = eval_scalar(sl, Dict(v_x => xs))
        val_ref = sum(log, xs)
        @test isapprox(val_fast, val_ref; rtol = 1e-13)

        # `ForwardDiff.Dual` primal & derivative through `SumLog`
        θ = variable(:θ)
        sl_θ = SumLog(1:50, @λ i -> xs[i] * θ + i)
        f_dual(t) = eval_scalar(sl_θ, Dict(θ => t))
        @test f_dual(2.5) ≈ sum(i -> log(xs[i] * 2.5 + i), 1:50)
        @test ForwardDiff.derivative(f_dual, 2.5) ≈ sum(i -> xs[i] / (xs[i] * 2.5 + i), 1:50)

        # Other monoids: `LogSumExp`, `Maximum`, `Minimum`
        vals = [-1000.0, -999.5, -1001.2]
        @test eval_scalar(LogSumExp(1:3, @λ i -> vals[i])) ≈ logsumexp(vals)
        @test eval_scalar(Maximum(1:3, @λ i -> vals[i])) == -999.5
        @test eval_scalar(Minimum(1:3, @λ i -> vals[i])) == -1001.2
    end

    @testset "Pure scalar staging, CSE/LICM, and emitted Julia Expr codegen" begin
        rng = Random.Xoshiro(99)
        N = 400
        x_vec = 1e7 .+ randn(rng, N)
        y_vec = 2.0 .* x_vec .- 3.0 .+ 0.5 .* randn(rng, N)

        X_v, Y_v, n_v = variable(:x), variable(:y), variable(:n)
        α_v, β_v = variable(:α), variable(:β)
        senv = StageEnv(
            model_args = [X_v, n_v],
            conditioned = [Y_v],
            eval_vars = [α_v, β_v],
        )

        ssq_expr = Sum(1:n_v, @λ i -> (Y_v[i] - α_v - β_v * X_v[i])^2)
        plan = compile_staged(ssq_expr, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0

        runner = StagedRunner(plan)
        bound = bind_stages!(runner; x = x_vec, y = y_vec, n = N)
        val_staged = bound(; α = -3.1, β = 2.0000001)
        val_big = Float64(sum(i -> (BigFloat(y_vec[i]) - BigFloat(-3.1) - BigFloat(2.0000001) * BigFloat(x_vec[i]))^2, 1:N))
        # At `y ≈ 2e7` (`eps(2e7) ≈ 3.7e-9`), centered Welford preserves ~8+ digits (`rtol < 1e-7`)
        # whereas naive raw moments `∑y² - ...` (`∑y² ≈ 1.6e17`, `ulp = 32.0`) lose all digits
        @test isapprox(val_staged, val_big; rtol = 1e-7)

        # `log(α + β)` is moved out of a loop that doesn't separate, if the loop is known to run
        licm_body = @λ i -> log1pexp(X_v[i] * log(α_v + β_v)) + log(α_v + β_v)^2
        @test eval_scalar(scoped_cse_and_licm(Sum(1:n_v, licm_body)), Dict(n_v => 0, X_v => [], α_v => -1.0, β_v => 0.0)) == 0
        licm_in = Sum(SymCall(SC.NonEmpty, Any[1:n_v]), licm_body)
        licm_out = scoped_cse_and_licm(licm_in)
        @test licm_out isa LetTerm || ((licm_out isa SymCall) && any(a -> a isa LetTerm, licm_out.args))
        @test eval_scalar(licm_out, Dict(n_v => 10, X_v => x_vec[1:10] .* 1e-7, α_v => 1.5, β_v => 2.5)) ≈
              eval_scalar(licm_in, Dict(n_v => 10, X_v => x_vec[1:10] .* 1e-7, α_v => 1.5, β_v => 2.5))

        # Verify pure emitted Julia `Expr` compiles and matches `eval_scalar`
        sym_map = Dict{Variable,Any}(n_v => :n, X_v => :x, Y_v => :y, α_v => :α, β_v => :β)
        fn_ex = :(function (n, x, y, α, β)
            $(emit_julia_expr(licm_out, sym_map))
        end)
        fn_compiled = Core.eval(Module(), fn_ex)
        @test Base.invokelatest(fn_compiled, 10, x_vec[1:10] .* 1e-7, y_vec[1:10], 1.5, 2.5) ≈
              eval_scalar(licm_out, Dict(n_v => 10, X_v => x_vec[1:10] .* 1e-7, α_v => 1.5, β_v => 2.5))

        # IEEE-754 exactness of multiplicative AllTrue sign separation `∀ i: a[i] * b >= 0` & `> 0`
        a_v, b_v, m_v = variable(:a), variable(:b), variable(:m)
        g_ge = AllTrue(1:m_v, @λ i -> symge(a_v[i] * b_v, 0))
        g_gt = AllTrue(1:m_v, @λ i -> symgt(a_v[i] * b_v, 0))
        for arr in (
            Float64[],
            [1.0, 2.0],
            [0.0, 2.0],
            [-0.0, 2.0],
            [-2.0, -1.0],
            [-1.0, 1.0],
            [1.0, Inf],
            [0.0, Inf],
            [1.0, NaN],
            [-1e-200, 1.0],
        )
            for b_val in (-Inf, -2.0, -1e-200, -0.0, 0.0, 1e-200, 2.0, Inf, NaN)
                env_ab = Dict(a_v => arr, m_v => length(arr), b_v => b_val)
                @test eval_scalar(g_ge, env_ab) === all(x -> (x * b_val) >= 0, arr)
                @test eval_scalar(g_gt, env_ab) === all(x -> (x * b_val) > 0, arr)
            end
        end
    end

    @testset "General Tabulate + Cauchy Sum + Fubini + Universal L2 Centered QR (nonlinear bases, weights, multi-matrix)" begin
        rng = Random.Xoshiro(1234)
        N, P, Q = 300, 3, 2
        # Large 1e7 offsets to test numerical stability of the QR factorization
        X_mat = 1.0e7 .+ randn(rng, N, P)
        Z_mat = -5.0e6 .+ randn(rng, N, Q)
        t_vec = rand(rng, N)
        ω_vec = [1.5, 3.0, 4.5]
        w_vec = 0.5 .+ rand(rng, N)

        α_true = 10.0
        β_true = [0.4, -0.7, 1.1]
        γ_true = [-0.3, 0.8]
        y_vec = [
            α_true + dot(@view(X_mat[i, :]), β_true) + dot(@view(Z_mat[i, :]), γ_true) + 0.2 * randn(rng)
            for i in 1:N
        ]

        n_v, p_v, q_v = variable(:n), variable(:p), variable(:q)
        X_v, Z_v, y_v, w_v, t_v, ω_v = variable(:X), variable(:Z), variable(:y), variable(:w), variable(:t), variable(:ω)
        α_v, β_v, γ_v = variable(:α), variable(:β), variable(:γ)

        senv = StageEnv(
            model_args = [n_v, p_v, q_v, X_v, Z_v, w_v, t_v, ω_v],
            conditioned = [y_v],
            eval_vars = [α_v, β_v, γ_v],
            dims = Dict{Variable,Any}(
                n_v => N, p_v => P, q_v => Q,
                X_v => (N, P), Z_v => (N, Q), w_v => N, t_v => N, ω_v => P, y_v => N,
                β_v => P, γ_v => Q,
            ),
        )

        # 6a. Weighted multi-matrix + intercept sum of squares using explicit inner `Sum`s (no `dot` needed!)
        wls_expr = Sum(
            1:n_v,
            (@λ i -> w_v[i] * (
                y_v[i] - α_v -
                Sum(1:p_v, @λ j -> X_v[i, j] * β_v[j]) -
                Sum(1:q_v, @λ l -> Z_v[i, l] * γ_v[l])
            )^2),
        )
        plan_qr = compile_staged(wls_expr, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan_qr.schedules) == 0

        b_qr = bind_stages!(
            StagedRunner(plan_qr);
            n = N, p = P, q = Q, X = X_mat, Z = Z_mat, w = w_vec, y = y_vec,
        )
        α_q = 9.8
        β_q = [0.400001, -0.699999, 1.100002]
        γ_q = [-0.300001, 0.799998]
        val_qr = b_qr(; α = α_q, β = β_q, γ = γ_q)
        val_big = Float64(sum(1:N) do i
            ri = BigFloat(y_vec[i]) - BigFloat(α_q) -
                 sum(j -> BigFloat(X_mat[i, j]) * BigFloat(β_q[j]), 1:P) -
                 sum(l -> BigFloat(Z_mat[i, l]) * BigFloat(γ_q[l]), 1:Q)
            BigFloat(w_vec[i]) * ri * ri
        end)
        @test isapprox(val_qr, val_big; rtol = 1e-6)

        # 6b. Nonlinear data basis `Sum(1:p, j -> sin(ω[j] * t[i]) * cos(β[j]))` (both `prefer_qr = true` and `prefer_qr = false`!)
        y_trig = [sum(j -> sin(ω_vec[j] * t_vec[i]) * cos(β_true[j]), 1:P) + 0.1 * randn(rng) for i in 1:N]
        trig_expr = Sum(
            1:n_v,
            (@λ i -> (y_v[i] - Sum(1:p_v, @λ j -> SymCall(sin, Any[ω_v[j] * t_v[i]]) * SymCall(cos, Any[β_v[j]])))^2),
        )
        for pref_qr in (true, false)
            pl = compile_staged(trig_expr, senv; workload = Workload(prefer_qr = pref_qr))
            # Observation loop `1:N` is gone at `STAGE_EVAL`
            @test !any(s -> s.stage == STAGE_EVAL && s.domain == (1:N), pl.schedules)
            bt = bind_stages!(StagedRunner(pl); n = N, p = P, t = t_vec, ω = ω_vec, y = y_trig)
            ref_trig = sum(i -> (y_trig[i] - sum(j -> sin(ω_vec[j] * t_vec[i]) * cos(β_q[j]), 1:P))^2, 1:N)
            @test isapprox(bt(; β = β_q), ref_trig; rtol = 1e-11)
        end
    end

    @testset "Direct Metatheory v3 @theory equality saturation & e-class coexistence" begin
        using MeasureTheory.SymbolicCodegen:
            assemble_codegen_theory,
            l2_qr_design, l2_qr_eval_ssq, matched, symview
        using MeasureTheory.SymbolicCodegen.Metatheory: saturate!, in_same_class, SaturationParams

        n_v, X_v, y_v, β_v = variable(:n), variable(:X), variable(:y), variable(:β)
        senv = StageEnv(
            model_args = [n_v, X_v],
            conditioned = [y_v],
            eval_vars = [β_v],
            dims = Dict{Variable,Any}(n_v => 200, X_v => (200, 4), y_v => 200, β_v => 4),
        )

        # 7a. Exchanging the sums over rows and columns saturates (binders are numbered
        #     canonically, so a rule that fires again adds nothing), and puts `∑_i y_i ⟨X_i, β⟩`
        #     in the same e-class as `∑_j (∑_i y_i X_ij) β_j`
        lin_term = Sum(1:n_v, @λ i -> y_v[i] * dot(symview(X_v, i, :), β_v))
        g_lin = SC.term_graph(lin_term)
        rep_lin = saturate!(g_lin, assemble_codegen_theory(senv), SaturationParams(timeout = 16, eclasslimit = 2000, enodelimit = 8000, timer = false))
        rebuild!(g_lin)
        @test rep_lin.reason === :saturated
        columns = axes(X_v, 2)
        totals = Tabulate(columns, @λ j -> Sum(1:n_v, @λ i -> SymCall(SC.checked_mul, Any[SymCall(SC.wide, [y_v[i]]), SymCall(SC.wide, [X_v[i, j]])])))
        by_column = Sum(eachindex(columns), @λ k -> totals[k] * SymCall(SC.inexact, [SymCall(matched, Any[β_v, columns])[columns[k]]]))
        @test in_same_class(g_lin, g_lin.root, addexpr!(g_lin, alphacanonicalize(by_column)))

        # 7b. An element of a broadcast over `X * β` is a sum over the columns
        iv = variable(:i)
        bcast_i = GetIndex(SymCall(Base.Broadcast.materialize, Any[SymCall(Base.Broadcast.broadcasted, Any[+, 1.5, X_v * β_v])]), Any[iv])
        desug_bc = SC.desugar(bcast_i)
        @test desug_bc isa SymCall && desug_bc.op === (+) && any(a -> a isa Reduction, desug_bc.args)

        # With an argument that may be an array, the element is only the same if it is a number
        α_v, u_v, k_v = variable(:α), variable(:u), variable(:k)
        bcast(args...) = SymCall(Base.Broadcast.materialize, Any[SymCall(Base.Broadcast.broadcasted, Any[args...])])
        Xβ = X_v * β_v
        # Applying inv inside the broadcast makes the sign of a zero product observable.
        reciprocal = exp(bcast(inv, Xβ)[1])
        kw = (X = zeros(UInt8, 2, 2), β = [-2.0, -2.0])
        @test StagedRunner(compile_staged(reciprocal))(; kw...) == eval_scalar(reciprocal; kw...) == Inf
        scaled = exp(bcast(/, α_v, Xβ)[1])
        @test StagedRunner(compile_staged(scaled))(; kw..., α = 1.0) == Inf
        positive = IfTerm(symgt(bcast(*, α_v, Xβ)[1], 0.0), 1.0, 2.0)
        @test StagedRunner(compile_staged(positive))(; X = Int8[1 0; 1 0], β = Int8[1, 2], α = 1.0) == 1.0
        @test SC.desugar(GetIndex(bcast(+, α_v, Xβ), Any[iv])) === nothing
        by_element = SC.scalar_broadcasts(Sum(1:n_v, @λ i -> bcast(+, α_v, bcast(*, 2.0, Xβ))[i]))
        @test by_element isa IfTerm && by_element.cond == SymCall(isa, Any[α_v, Number]) && by_element.else_branch == -Inf
        @test alphaequiv(by_element.then_branch, Sum(1:n_v, @λ i -> α_v + 2.0 * Xβ[i]))
        Xm, βm = [1.0 2.0; 3.0 4.0; 5.0 6.0], [0.5, -1.0]
        for α in (0.25, [1.0, 2.0, 3.0])
            definition = Sum(1:3, @λ i -> bcast(+, α_v, Xβ)[i])
            plan = compile_staged(definition, StageEnv(model_args = [X_v], eval_vars = [α_v, β_v]))
            @test StagedRunner(plan)(; X = Xm, α, β = βm) ≈ sum(α .+ Xm * βm)
        end
        # Two arrays may have different shapes, and a condition can't depend on a loop variable
        for t in (Sum(1:n_v, @λ i -> bcast(+, Xβ, Xβ)[i]),
                  Sum(1:n_v, @λ i -> Sum(1:n_v, @λ j -> bcast(+, u_v[j], Xβ)[i])))
            @test SC.scalar_broadcasts(t) isa Reduction
        end

        # 7c. The direct `O(np)` loop, and least-squares summaries with and without a stored
        #     factorization, coexist in one e-graph, and the `Workload` decides between them
        ols_term = Sum(1:n_v, @λ i -> (y_v[i] - dot(symview(X_v, i, :), β_v))^2)
        g_ols = SC.term_graph(ols_term)
        rep_ols = saturate!(g_ols, assemble_codegen_theory(senv), SaturationParams(timeout = 16, eclasslimit = 2000, enodelimit = 8000, timer = false))
        rebuild!(g_ols)
        @test rep_ols.reason === :saturated

        wl_qr = Workload(expected_evaluations = 1000, prefer_qr = true)
        wl_small = Workload(expected_evaluations = 1000, memory_budget = 1000)
        wl_direct = Workload(expected_evaluations = 1, memory_budget = 32)

        extracted(wl) = SC.extract_workload_optimal(analyze_egraph_stages(g_ols, senv, wl))
        ex_qr, ex_small, ex_direct = extracted(wl_qr), extracted(wl_small), extracted(wl_direct)
        uses(f, t) = t isa SymCall && (t.op === f || any(a -> uses(f, a), t.args))

        @test ex_qr isa SymCall && ex_qr.op === l2_qr_eval_ssq && uses(l2_qr_design, ex_qr)
        @test ex_small isa SymCall && ex_small.op === l2_qr_eval_ssq && !uses(l2_qr_design, ex_small)
        @test ex_direct isa Reduction
    end
end
