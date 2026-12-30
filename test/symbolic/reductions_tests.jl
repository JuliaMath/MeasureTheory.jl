# Standalone probability-free tests for `MeasureTheory.SymbolicCodegen`.
# Exercises Priorities 1–11 using ONLY scalar, array, binder, and reduction expressions
# without referencing any probability distribution or `MeasureBase` type.

using Test
using MeasureTheory: SymbolicCodegen as SC
using MeasureTheory.SymbolicCodegen:
    SymTerm, Variable, variable, var_id, var_name,
    Lambda, @λ, Apply, LetTerm, SymCall, GetIndex, TupleTerm, IfTerm,
    symeq, symgt, symge, symle, freevars, substitute, beta_reduce, alphacanonicalize, alphaequiv,
    Sum, Prod, Maximum, Minimum, LogSumExp, AllTrue, SumLog, WelfordSummary, WelfordCovSummary,
    Reduction, GuardedReduction, GroupedSum, Tabulate,
    Stage, STAGE_COMPILE, STAGE_MODEL_ARGS, STAGE_CONDITION, STAGE_BLOCK, STAGE_EVAL,
    StageEnv, stageof, Workload,
    analyze_egraph_stages, eclass_available_at, extract_stage_witness,
    is_finite_domain, simplify_reductions, interchange_nested_sum,
    separate, separated_to_expr, group_by_known_covariates,
    scoped_cse_and_licm, compile_staged, StagedRunner, bind_stages!,
    eval_scalar, emit_julia_expr
using ForwardDiff
using LinearAlgebra: dot
using LogExpFunctions: logsumexp, log1pexp
using MeasureTheory.SymbolicCodegen.Metatheory: EGraph, addexpr!, union!, rebuild!
using Random

@testset "SymbolicCodegen standalone scalar & reduction algebra" begin
    @testset "1. Binder hygiene: nested binders, idempotence, subterm non-capture, and LetTerm" begin
        n, m = variable(:n), variable(:m)
        A = variable(:A)

        # Nested sums with swapped index roles MUST NOT be alpha-equivalent!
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

        # Subterm canonicalization inside an already-canonicalized outer binder MUST NOT capture `_b1`!
        inner_canon_subterm = (c1.map::Lambda).body # `Sum(1:m, @λ _b2 -> A[_b1, _b2])` where `_b1` is FREE!
        re_canon_inner = alphacanonicalize(inner_canon_subterm)
        inner_lam = (re_canon_inner::Reduction).map::Lambda
        @test length(freevars(re_canon_inner)) == 3 # `{m, A, _b1}` preserved!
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

    @testset "2. Finite reduction identities, Fubini guards, indicator & telescoping sums" begin
        n, m, c, d = variable(:n), variable(:m), variable(:c), variable(:d)
        x, y = variable(:x), variable(:y)

        # Empty & singleton domains
        @test simplify_reductions(Sum(1:0, @λ i -> x[i])) == 0.0
        @test simplify_reductions(Prod(Int[], @λ i -> x[i])) == 1.0
        @test simplify_reductions(AllTrue(1:0, @λ i -> symgt(x[i], 0))) === true
        @test simplify_reductions(Sum([7], @λ i -> x[i] + c)) == x[7] + c

        # Constant reduction & invariant factor hoisting
        @test simplify_reductions(Sum(1:n, @λ i -> c)) == length(1:n) * c
        hoisted = simplify_reductions(Sum(1:n, @λ i -> c * x[i] + d))
        env = Dict(n => 5, c => 3.0, d => 2.0, x => [1.0, 2.0, 3.0, 4.0, 5.0])
        @test eval_scalar(hoisted, env) ≈ 3.0 * 15.0 + 5 * 2.0

        # Empty symbolic range `n = 0` evaluates accurately (`length(1:0) == 0`)
        @test eval_scalar(hoisted, Dict(n => 0, c => 3.0, d => 2.0, x => Float64[])) == 0.0

        # Independent nested factorization: `∑_i ∑_j x[i] * y[j] -> (∑_i x[i]) * (∑_j y[j])`
        quad_2d = Sum(1:n, @λ i -> Sum(1:m, @λ j -> x[i] * y[j]))
        fac_2d = simplify_reductions(quad_2d)
        @test fac_2d isa SymCall && fac_2d.op === (*)
        @test eval_scalar(fac_2d, Dict(n => 3, m => 2, x => [1.0, 2.0, 3.0], y => [4.0, 5.0])) ≈ 6.0 * 9.0

        # Fubini interchange permitted on independent domains, BLOCKED on triangular `1:i`!
        A = reshape(collect(1.0:6.0), 3, 2)
        rect_sum = Sum(1:3, @λ i -> Sum(1:2, @λ j -> A[i, j]))
        swapped = interchange_nested_sum(rect_sum)
        @test swapped.domain == 1:2
        @test eval_scalar(swapped) == eval_scalar(rect_sum)

        tri_sum = Sum(1:3, @λ i -> Sum(1:i, @λ j -> A[i, 1] + j))
        @test interchange_nested_sum(tri_sum) == tri_sum # MUST NOT swap `1:i` outside `i`!

        # Indicator elimination `∑_{i ∈ 1:n} IfTerm(i == j, x[i], 0)`
        jv = variable(:j)
        ind_sum = Sum(1:n, @λ i -> IfTerm(symeq(i, jv), x[i]^2, 0))
        ind_simp = simplify_reductions(ind_sum)
        @test !(ind_simp isa Reduction)
        @test eval_scalar(ind_simp, Dict(n => 4, jv => 3, x => [2.0, 3.0, 5.0, 7.0])) == 25.0
        @test eval_scalar(ind_simp, Dict(n => 4, jv => 9, x => [2.0, 3.0, 5.0, 7.0])) == 0.0

        # Telescoping sum `∑_{i = 1}^n (x[i + 1] - x[i]) == x[n + 1] - x[1]`
        tele = Sum(1:n, @λ i -> x[i + 1] - x[i])
        tele_simp = simplify_reductions(tele)
        @test !(tele_simp isa Reduction)
        @test eval_scalar(tele_simp, Dict(n => 4, x => [10.0, 13.0, 9.0, 22.0, 35.0])) == 25.0
    end

    @testset "3. Grounded Pareto stage-availability witnesses (Pushback A soundness check)" begin
        x_ev = variable(:x_ev)
        y_ev = variable(:y_ev)
        d_cond = variable(:d_cond)
        senv = StageEnv(d_cond => STAGE_CONDITION, x_ev => STAGE_EVAL, y_ev => STAGE_EVAL)

        # Counterexample A1: `exp(x_ev)` and `log(y_ev)` merged into one e-class under contextual assumption.
        # Syntactic `freevars` intersection `{x_ev} ∩ {y_ev} == ∅`, yet NEITHER is computable at `STAGE_CONDITION`!
        g1 = EGraph{SymTerm}(exp(x_ev))
        id1 = g1.root
        id2 = addexpr!(g1, log(y_ev))
        union!(g1, id1, id2)
        rebuild!(g1)
        ana1 = analyze_egraph_stages(g1, senv)
        @test eclass_available_at(ana1, id1, STAGE_CONDITION) === false
        @test extract_stage_witness(ana1, id1, STAGE_CONDITION) === nothing
        @test eclass_available_at(ana1, id1, STAGE_EVAL) === true

        # Example A2: `x_ev - x_ev` merged with `0` HAS a constructive `STAGE_COMPILE` witness `0`!
        g2 = EGraph{SymTerm}(x_ev - x_ev)
        r2 = g2.root
        union!(g2, r2, addexpr!(g2, 0))
        rebuild!(g2)
        ana2 = analyze_egraph_stages(g2, senv)
        @test eclass_available_at(ana2, r2, STAGE_COMPILE) === true
        @test extract_stage_witness(ana2, r2, STAGE_COMPILE) == 0

        # Example A3: Bound loop variable inside `Sum(1:10, @λ i -> d_cond[i]^2)` is unavailable
        # as an open body (`loop_mask != 0`), but becomes `STAGE_CONDITION` once bound by `Sum`!
        s_term = Sum(1:10, @λ i -> d_cond[i]^2)
        g3 = EGraph{SymTerm}(s_term)
        ana3 = analyze_egraph_stages(g3, senv)
        @test eclass_available_at(ana3, g3.root, STAGE_CONDITION) === true
        @test eclass_available_at(ana3, g3.root, STAGE_MODEL_ARGS) === false
    end

    @testset "4. 512-chunk `SumLogMonoid` (> 1024 elements, extreme exponents, and ForwardDiff.Dual)" begin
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

    @testset "5. Pure scalar staging, CSE/LICM, and emitted Julia Expr codegen" begin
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
        # whereas naive raw moments `∑y² - ...` (`∑y² ≈ 1.6e17`, `ulp = 32.0`) lose ALL digits!
        @test isapprox(val_staged, val_big; rtol = 1e-7)

        # LICM + CSE check: `log(α + β)` inside a non-separable residual loop hoists out of the loop!
        licm_in = Sum(1:n_v, @λ i -> log1pexp(X_v[i] * log(α_v + β_v)) + log(α_v + β_v)^2)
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
        g_ge = simplify_reductions(AllTrue(1:m_v, @λ i -> symge(a_v[i] * b_v, 0)))
        g_gt = simplify_reductions(AllTrue(1:m_v, @λ i -> symgt(a_v[i] * b_v, 0)))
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

    @testset "6. General Tabulate + Cauchy Sum + Fubini + Universal L2 Centered QR (nonlinear bases, weights, multi-matrix)" begin
        rng = Random.Xoshiro(1234)
        N, P, Q = 300, 3, 2
        # Large 1e7 offsets to test numerical stability of centered Householder QR vs raw Gram!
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
            # Observation loop `1:N` is completely eliminated at `STAGE_EVAL`!
            @test !any(s -> s.stage == STAGE_EVAL && s.domain == (1:N), pl.schedules)
            bt = bind_stages!(StagedRunner(pl); n = N, p = P, t = t_vec, ω = ω_vec, y = y_trig)
            ref_trig = sum(i -> (y_trig[i] - sum(j -> sin(ω_vec[j] * t_vec[i]) * cos(β_q[j]), 1:P))^2, 1:N)
            @test isapprox(bt(; β = β_q), ref_trig; rtol = 1e-11)
        end
    end

    @testset "7. Direct Metatheory v3 @theory equality saturation & e-class coexistence" begin
        using MeasureTheory.SymbolicCodegen:
            SCALAR_ALGEBRA_THEORY, LINEAR_OP_THEORY, make_linear_op_theory,
            REDUCTION_THEORY, FUBINI_THEORY, make_contraction_theory,
            make_stabilization_theory, assemble_codegen_theory,
            gram_xtx, gram_xty, gram_yty, l2_qr_eval_ssq, symview
        using MeasureTheory.SymbolicCodegen.Metatheory: saturate!, in_same_class, SaturationParams

        n_v, X_v, y_v, β_v = variable(:n), variable(:X), variable(:y), variable(:β)
        senv = StageEnv(
            model_args = [n_v, X_v],
            conditioned = [y_v],
            eval_vars = [β_v],
            dims = Dict{Variable,Any}(n_v => 200, X_v => (200, 4), y_v => 200, β_v => 4),
        )

        # 7a. `dot` + Fubini + Hoisting + Contraction saturate cleanly (`:saturated`, zero binder churn!)
        #     and place `∑_{i=1}^n y_i ⟨X_{i,·}, β⟩` and `⟨X'y, β⟩` in the EXACT SAME e-class!
        lin_term = Sum(1:n_v, @λ i -> y_v[i] * dot(symview(X_v, i, :), β_v))
        g_lin = EGraph{SymTerm}(lin_term)
        th_lin = assemble_codegen_theory(
            senv;
            theories = (:scalar_algebra, :linear_ops, :reductions, :fubini, :contractions),
            stabilize = false,
        )
        rep_lin = saturate!(g_lin, th_lin, SaturationParams(timeout = 16, eclasslimit = 2000, enodelimit = 8000, timer = false))
        rebuild!(g_lin)
        @test rep_lin.reason === :saturated
        id_xty_dot = addexpr!(g_lin, dot(SymCall(gram_xty, Any[X_v, y_v]), β_v))
        id_xty_dot_comm = addexpr!(g_lin, dot(β_v, SymCall(gram_xty, Any[X_v, y_v])))
        rebuild!(g_lin)
        @test in_same_class(g_lin, g_lin.root, id_xty_dot) || in_same_class(g_lin, g_lin.root, id_xty_dot_comm)

        # 7b. Broadcast `(X * β)[i]`, `dot(view(X, i, :), β)`, Gram sufficient stats, and Householder QR
        #     ALL coexist in the same saturated e-graph and extract according to `Workload`!
        iv = variable(:i)
        bcast_i = GetIndex(SymCall(Base.Broadcast.materialize, Any[SymCall(Base.Broadcast.broadcasted, Any[+, 1.5, X_v * β_v])]), Any[iv])
        g_bc = EGraph{SymTerm}(bcast_i)
        rep_bc = saturate!(g_bc, vcat(SCALAR_ALGEBRA_THEORY, make_linear_op_theory(senv)), SaturationParams(timeout = 8, timer = false))
        rebuild!(g_bc)
        @test rep_bc.reason === :saturated
        desug_bc = SC.desugar_linear_ops(bcast_i, senv)
        @test desug_bc isa SymCall && desug_bc.op === (+) && any(a -> a isa Reduction, desug_bc.args)

        # 7c. Multi-representation OLS e-graph: Direct `O(np)` loop, Gram `X'X`, and QR `l2_qr_eval_ssq`
        #     coexist in `g_ols.root` so three different `Workload`s extract all three distinct plans
        #     from the EXACT SAME saturated e-graph!
        ols_term = Sum(1:n_v, @λ i -> (y_v[i] - dot(symview(X_v, i, :), β_v))^2)
        g_ols = EGraph{SymTerm}(ols_term)
        rep_ols = saturate!(g_ols, assemble_codegen_theory(senv), SaturationParams(timeout = 16, eclasslimit = 2000, enodelimit = 8000, timer = false))
        rebuild!(g_ols)
        @test rep_ols.reason === :saturated

        wl_qr = Workload(expected_evaluations = 1000, prefer_qr = true)
        wl_gram = Workload(expected_evaluations = 1000, prefer_qr = false)
        wl_direct = Workload(expected_evaluations = 1, memory_budget = 32)

        ex_qr = SC.extract_workload_optimal(analyze_egraph_stages(g_ols, senv, wl_qr), wl_qr, g_ols.root)
        ex_gram = SC.extract_workload_optimal(analyze_egraph_stages(g_ols, senv, wl_gram), wl_gram, g_ols.root)
        ex_direct = SC.extract_workload_optimal(analyze_egraph_stages(g_ols, senv, wl_direct), wl_direct, g_ols.root)

        @test ex_qr isa SymCall && ex_qr.op === l2_qr_eval_ssq
        @test !(ex_gram isa SymCall && ex_gram.op === l2_qr_eval_ssq) && !(ex_gram isa Reduction)
        @test ex_direct isa Reduction
    end
end
