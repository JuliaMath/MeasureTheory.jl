# End-to-end tests for the Guarded Measure-to-Reduction Bridge and Multi-Stage
# Sufficient-Statistic Discovery (`MeasureTheory.Symbolic.compile_measure_logdensity`)
# covering all 14 mandatory acceptance scenarios + unoptimized reference plans.

using Test
using MeasureTheory
using MeasureTheory.Symbolic
using ForwardDiff
using LinearAlgebra: dot
using Random

@testset "MeasureTheory.Symbolic Reduction Bridge & 14 Staged Acceptance Cases" begin
    @test !haskey(Base.loaded_modules, Base.PkgId(Base.UUID("73a6ac3c-4b34-4cca-a813-308f7589d80d"), "Tilde"))

    rng = Random.Xoshiro(2026)

    @testset "Case 1 & 12: IID Normal O(1) centered statistics & large-offset (1e8) numerical stability" begin
        n_v, x_v, μ_v, σ_v = variable(:n), variable(:x), variable(:μ), variable(:σ)
        senv = StageEnv(model_args = [n_v], conditioned = [x_v], eval_vars = [μ_v, σ_v])

        plan = compile_measure_logdensity(Normal(μ_v, σ_v)^n_v, x_v, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0

        # Large-offset data (`1e8 + noise`) where raw moments `∑x² - 2μ∑x + nμ²` catastrophically cancel!
        N = 1000
        x_big_off = 1.0e8 .+ 0.75 .* randn(rng, N)
        runner = StagedRunner(plan)
        bound = bind_stages!(runner; n = N, x = x_big_off)

        μ_test, σ_test = 1.0e8 + 0.35, 1.2
        val_staged = bound(; μ = μ_test, σ = σ_test)
        # Exact BigFloat reference
        c0_bf = -BigFloat(0.5) * log(2 * BigFloat(π))
        val_bf = Float64(sum(xi -> c0_bf - log(BigFloat(σ_test)) - BigFloat(0.5) * ((BigFloat(xi) - BigFloat(μ_test)) / BigFloat(σ_test))^2, x_big_off))
        @test isapprox(val_staged, val_bf; rtol = 1e-7)
        # Contrast: naive raw-moment expansion `∑x² - 2μ∑x + nμ²` at `1e8` loses all accuracy (`err > 100`)!
        raw_ssq = sum(abs2, x_big_off) - 2 * μ_test * sum(x_big_off) + N * μ_test^2
        val_naive_raw = -0.5 * N * log(2π) - N * log(σ_test) - 0.5 * raw_ssq / σ_test^2
        @test abs(val_staged - val_bf) < 1e-4
        @test abs(val_naive_raw - val_bf) > 100.0

        # Out-of-domain parameter `σ <= 0` returns `-Inf`
        @test bound(; μ = μ_test, σ = -0.5) == -Inf
    end

    @testset "Case 2: IID Gamma (unknown shape AND rate) -> O(1) single-pass GuardedReduction" begin
        n_v, x_v, a_v, b_v = variable(:n), variable(:x), variable(:a), variable(:b)
        senv = StageEnv(model_args = [n_v], conditioned = [x_v], eval_vars = [a_v, b_v])

        plan = compile_measure_logdensity(Gamma(k = a_v, λ = b_v)^n_v, x_v, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0
        # Verify stage-1 fused into a SINGLE guarded pass (`GuardedReduction` checking `x[i] > 0` + `(Sum, SumLog)`)!
        cond_scheds = [s for s in plan.schedules if s.stage == STAGE_CONDITION]
        @test length(cond_scheds) == 1
        @test cond_scheds[1].kind === :guarded_fused

        x_pos = exp.(randn(rng, 600))
        runner = StagedRunner(plan)
        bound = bind_stages!(runner; n = 600, x = x_pos)
        @test isapprox(bound(; a = 2.3, b = 1.7), logdensityof(Gamma(k = 2.3, λ = 1.7)^600, x_pos); rtol = 1e-12)

        # Out-of-support observation `x[2] = -2.0` short-circuits BEFORE `SumLog` (no DomainError!) -> `-Inf`
        bound_bad = bind_stages!(runner; n = 3, x = [1.5, -2.0, 0.8])
        @test bound_bad(; a = 2.3, b = 1.7) == -Inf
    end

    @testset "Case 3: IID Bernoulli (`p` and `logistic(η)` link) -> O(1) evaluation" begin
        n_v, y_v, p_v, η_v = variable(:n), variable(:y), variable(:p), variable(:η)
        senv_p = StageEnv(model_args = [n_v], conditioned = [y_v], eval_vars = [p_v])
        senv_η = StageEnv(model_args = [n_v], conditioned = [y_v], eval_vars = [η_v])

        plan_p = compile_measure_logdensity(Bernoulli(p_v)^n_v, y_v, senv_p)
        plan_η = compile_measure_logdensity(Bernoulli(1 / (1 + exp(-η_v)))^n_v, y_v, senv_η)
        @test count(s -> s.stage == STAGE_EVAL, plan_p.schedules) == 0
        @test count(s -> s.stage == STAGE_EVAL, plan_η.schedules) == 0

        y_bool = rand(rng, Bool, 500)
        b_p = bind_stages!(StagedRunner(plan_p); n = 500, y = y_bool)
        b_η = bind_stages!(StagedRunner(plan_η); n = 500, y = y_bool)
        @test b_p(; p = 0.37) ≈ logdensityof(Bernoulli(0.37)^500, y_bool)
        @test b_η(; η = -0.6) ≈ logdensityof(Bernoulli(logitp = -0.6)^500, y_bool)
        # Boundary `p = 0.0` with all-false vs mixed observations (no `0 * -Inf = NaN`!)
        b_all0 = bind_stages!(StagedRunner(plan_p); n = 4, y = [false, false, false, false])
        @test b_all0(; p = 0.0) == 0.0
        @test b_p(; p = 0.0) == -Inf
    end

    @testset "Case 4: Non-IID Poisson regression with exposure offset `Y_i ~ Poisson(t_i * λ)` -> O(1)" begin
        n_v, t_v, y_v, λ_v = variable(:n), variable(:t), variable(:y), variable(:λ)
        senv = StageEnv(model_args = [n_v, t_v], conditioned = [y_v], eval_vars = [λ_v])

        meas = IndexedProduct(1:n_v, @λ i -> Poisson(t_v[i] * λ_v))
        plan = compile_measure_logdensity(meas, y_v, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0
        # `∑ t_i` is precomputed at `STAGE_MODEL_ARGS`, `∑ y_i` & offset constants at `STAGE_CONDITION`!
        @test !isempty(plan.model_args_bindings)
        @test !isempty(plan.condition_bindings)

        N = 300
        t_exp = 0.5 .+ 2.0 .* rand(rng, N)
        y_cnt = [rand(rng, Poisson(t_exp[i] * 1.8)) for i in 1:N]
        runner = StagedRunner(plan)
        bound = bind_stages!(runner; n = N, t = t_exp, y = y_cnt)
        ref_for = MeasureTheory.For(i -> Poisson(t_exp[i] * 2.4), 1:N)
        @test isapprox(bound(; λ = 2.4), logdensityof(ref_for, y_cnt); rtol = 1e-12)
    end

    @testset "Case 5: Scalar linear regression -> O(1) evaluation" begin
        n_v, x_v, y_v = variable(:n), variable(:x), variable(:y)
        α_v, β_v, σ_v = variable(:α), variable(:β), variable(:σ)
        senv = StageEnv(model_args = [n_v, x_v], conditioned = [y_v], eval_vars = [α_v, β_v, σ_v])

        meas = IndexedProduct(1:n_v, @λ i -> Normal(α_v + β_v * x_v[i], σ_v))
        plan = compile_measure_logdensity(meas, y_v, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0

        N = 400
        xv = randn(rng, N)
        yv = 1.2 .- 0.8 .* xv .+ 0.5 .* randn(rng, N)
        bound = bind_stages!(StagedRunner(plan); n = N, x = xv, y = yv)
        ref_m = MeasureTheory.For(i -> Normal(1.1 - 0.75 * xv[i], 0.6), 1:N)
        @test isapprox(bound(; α = 1.1, β = -0.75, σ = 0.6), logdensityof(ref_m, yv); rtol = 1e-12)
    end

    @testset "Case 6 & 14: Multiple regression 3-stage QR O(p^2) vs Workload O(np) & cache invalidation" begin
        n_v, X_v, y_v = variable(:n), variable(:X), variable(:y)
        β_v, σ_v = variable(:β), variable(:σ)
        N, P = 500, 4
        X_mat = randn(rng, N, P)
        y_vec = X_mat * [1.0, -0.5, 0.25, 2.0] .+ 0.4 .* randn(rng, N)

        senv_tall = StageEnv(
            model_args = [n_v, X_v],
            conditioned = [y_v],
            eval_vars = [β_v, σ_v],
            dims = Dict{Variable,Any}(X_v => (N, P), n_v => N),
        )
        meas = IndexedProduct(1:n_v, @λ i -> Normal(dot(symview(X_v, i, :), β_v), σ_v))

        # 6a. High-evaluation workload (`expected_evaluations = 1000`, `N = 500, P = 4`) chooses 3-stage QR `O(p^2)` (`0` eval loops!)
        plan_qr = compile_measure_logdensity(meas, y_v, senv_tall; workload = Workload(expected_evaluations = 1000))
        @test count(s -> s.stage == STAGE_EVAL, plan_qr.schedules) == 0

        runner = StagedRunner(plan_qr)
        bound1 = bind_stages!(runner; n = N, X = X_mat, y = y_vec)
        @test runner.ma_compute_count == 1
        @test runner.cond_compute_count == 1

        β_test = [0.9, -0.4, 0.3, 1.8]
        ref_m = MeasureTheory.For(i -> Normal(dot(@view(X_mat[i, :]), β_test), 0.55), 1:N)
        @test isapprox(bound1(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec); rtol = 1e-12)

        # Case 14a: Changing `y` to `y_vec2` REUSES `STAGE_MODEL_ARGS` (`qr(X)` not recomputed!) while recomputing `STAGE_CONDITION`!
        y_vec2 = copy(y_vec) .+ 1.0
        bound2 = bind_stages!(runner; n = N, X = X_mat, y = y_vec2)
        @test runner.ma_compute_count == 1
        @test runner.cond_compute_count == 2
        @test isapprox(bound2(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec2); rtol = 1e-12)

        # Case 14b: Mutating `y_vec2` IN-PLACE (`same objectid`) invalidates `cond_cache` automatically!
        y_vec2[1] += 50.0
        bound3 = bind_stages!(runner; n = N, X = X_mat, y = y_vec2)
        @test runner.ma_compute_count == 1
        @test runner.cond_compute_count == 3
        @test isapprox(bound3(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec2); rtol = 1e-12)

        # 6b. Single-evaluation / memory-constrained workload keeps direct `O(np)` residual loop!
        plan_direct = compile_measure_logdensity(meas, y_v, senv_tall; workload = Workload(expected_evaluations = 1, memory_budget = 32))
        @test count(s -> s.stage == STAGE_EVAL, plan_direct.schedules) == 1
        b_dir = bind_stages!(StagedRunner(plan_direct); n = N, X = X_mat, y = y_vec)
        @test isapprox(b_dir(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec); rtol = 1e-12)

        # Reference `optimize = false` plan check
        plan_unopt = compile_measure_logdensity(meas, y_v, senv_tall; optimize = false)
        @test !plan_unopt.optimized
        b_unopt = bind_stages!(StagedRunner(plan_unopt); n = N, X = X_mat, y = y_vec)
        @test isapprox(b_unopt(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec); rtol = 1e-12)
    end

    @testset "Case 7 & 8: Logistic regression partial separation + repeated-covariate GroupedSum" begin
        n_v, X_v, y_v, β_v = variable(:n), variable(:X), variable(:y), variable(:β)
        senv = StageEnv(model_args = [n_v, X_v], conditioned = [y_v], eval_vars = [β_v])

        # Build 600 rows drawn from only 5 unique covariate rows!
        patterns = randn(rng, 5, 3)
        row_ids = rand(rng, 1:5, 600)
        X_rep = patterns[row_ids, :]
        β_true = [0.8, -1.1, 0.5]
        y_bin = [rand(rng, Bernoulli(logitp = dot(@view(X_rep[i, :]), β_true))) for i in 1:600]

        meas = IndexedProduct(1:n_v, @λ i -> Bernoulli(1 / (1 + exp(-dot(symview(X_v, i, :), β_v)))))

        # Case 7: Partial separation hoists `X' * y` to `STAGE_CONDITION` (`!isempty(condition_bindings)`)
        # and leaves 1 `log1pexp` residual loop at `STAGE_EVAL`!
        plan_partial = compile_measure_logdensity(meas, y_v, senv)
        @test !isempty(plan_partial.condition_bindings)
        @test count(s -> s.stage == STAGE_EVAL, plan_partial.schedules) == 1

        b_part = bind_stages!(StagedRunner(plan_partial); n = 600, X = X_rep, y = y_bin)
        β_q = [0.4, -0.9, 0.2]
        ref_lr = MeasureTheory.For(i -> Bernoulli(logitp = dot(@view(X_rep[i, :]), β_q)), 1:600)
        @test isapprox(b_part(; β = β_q), logdensityof(ref_lr, y_bin); rtol = 1e-12)

        # Case 8: Repeated-covariate grouping (`group_covariates = true`) turns the 600-row residual loop
        # into a 5-element `GroupedSum`!
        plan_grp = compile_measure_logdensity(meas, y_v, senv; group_covariates = true)
        ev_scheds = [s for s in plan_grp.schedules if s.stage == STAGE_EVAL]
        @test length(ev_scheds) == 1
        @test ev_scheds[1].kind === :grouped_unique
        b_grp = bind_stages!(StagedRunner(plan_grp); n = 600, X = X_rep, y = y_bin)
        tbls = [v for v in values(b_grp.frozen_env) if v isa GroupedTable]
        @test length(tbls) == 1 && length(tbls[1].unique_keys) == 5
        @test isapprox(b_grp(; β = β_q), logdensityof(ref_lr, y_bin); rtol = 1e-12)
    end

    @testset "Case 9: Latent covariates -> NO invalid data-only precomputation" begin
        n_v, x_lat, y_v, α_v, β_v, σ_v = variable(:n), variable(:x_lat), variable(:y), variable(:α), variable(:β), variable(:σ)
        # `x_lat` is at `STAGE_EVAL` (latent!), NOT `STAGE_MODEL_ARGS` or `STAGE_CONDITION`!
        senv = StageEnv(model_args = [n_v], conditioned = [y_v], eval_vars = [x_lat, α_v, β_v, σ_v])

        meas = IndexedProduct(1:n_v, @λ i -> Normal(α_v + β_v * x_lat[i], σ_v))
        plan = compile_measure_logdensity(meas, y_v, senv)

        # Verify `x_lat` NEVER appears in any `STAGE_MODEL_ARGS` or `STAGE_CONDITION` binding!
        for (_, rhs) in plan.model_args_bindings
            @test !(x_lat in freevars(rhs))
        end
        for (_, rhs) in plan.condition_bindings
            @test !(x_lat in freevars(rhs))
        end
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) >= 1

        N = 40
        yv = randn(rng, N)
        bound = bind_stages!(StagedRunner(plan); n = N, y = yv)
        xv1 = randn(rng, N)
        xv2 = randn(rng, N)
        @test bound(; x_lat = xv1, α = 0.2, β = 1.3, σ = 0.9) ≈
              logdensityof(MeasureTheory.For(i -> Normal(0.2 + 1.3 * xv1[i], 0.9), 1:N), yv)
        @test bound(; x_lat = xv2, α = 0.2, β = 1.3, σ = 0.9) ≈
              logdensityof(MeasureTheory.For(i -> Normal(0.2 + 1.3 * xv2[i], 0.9), 1:N), yv)
    end

    @testset "Case 10: Hierarchical group model -> O(G) group-specific summaries from O(n) observations" begin
        n_v, g_v, y_v, θ_v, σ_v = variable(:n), variable(:group), variable(:y), variable(:θ), variable(:σ)
        G = 12
        N = 600
        groups = rand(rng, 1:G, N)
        θ_true = randn(rng, G)
        yv = [θ_true[groups[i]] + 0.7 * randn(rng) for i in 1:N]

        senv = StageEnv(
            model_args = [n_v, g_v],
            conditioned = [y_v],
            eval_vars = [θ_v, σ_v],
            dims = Dict{Variable,Any}(θ_v => G),
        )
        meas = IndexedProduct(1:n_v, @λ i -> Normal(θ_v[g_v[i]], σ_v))
        plan = compile_measure_logdensity(meas, y_v, senv)

        # Stage-1 builds `ScatterWelfordBuild`, reducing Stage-2 loop from `1:600` to `1:12`!
        @test any(s -> s.kind === :scatter_group && s.stage == STAGE_CONDITION, plan.schedules)
        ev_scheds = [s for s in plan.schedules if s.stage == STAGE_EVAL]
        @test length(ev_scheds) == 1 && ev_scheds[1].domain == 1:G

        bound = bind_stages!(StagedRunner(plan); n = N, group = groups, y = yv)
        θ_q = randn(rng, G)
        @test isapprox(
            bound(; θ = θ_q, σ = 0.8),
            logdensityof(MeasureTheory.For(i -> Normal(θ_q[groups[i]], 0.8), 1:N), yv);
            rtol = 1e-12,
        )
    end

    @testset "Case 11 & Pushback F: Empty observations, axis mismatch, and infinite-product guard" begin
        n_v, x_v, μ_v, σ_v = variable(:n), variable(:x), variable(:μ), variable(:σ)
        senv = StageEnv(model_args = [n_v], conditioned = [x_v], eval_vars = [μ_v, σ_v])
        plan = compile_measure_logdensity(Normal(μ_v, σ_v)^n_v, x_v, senv)

        # Empty `n = 0`, `x = Float64[]` -> `0.0` (when `σ > 0`), `-Inf` (when `σ <= 0`)
        b_empty = bind_stages!(StagedRunner(plan); n = 0, x = Float64[])
        @test b_empty(; μ = 1.5, σ = 2.0) == 0.0
        @test b_empty(; μ = 1.5, σ = -1.0) == -Inf

        # As for `logdensityof`: data of the wrong shape or element type is an error, while
        # data of the right type outside the support has log-density `-Inf`.
        for x in ([1.0, 2.0], [1.0, 2.0, 3.0, 4.0], 2.0, "abc", Any[1.0, "a", 3.0], [1.0, 2.0im, 3.0], [1.0, missing, 3.0])
            @test_throws ArgumentError bind_stages!(StagedRunner(plan); n = 3, x)
        end
        for x in ([1.0, NaN, 3.0], [1.0, Inf, 3.0])
            @test bind_stages!(StagedRunner(plan); n = 3, x)(; μ = 1.5, σ = 2.0) == -Inf
        end

        # Pushback F: Infinite product `IndexedProduct(Counting(ℤ), ...)` MUST NOT lower to `Sum`!
        inf_ip = IndexedProduct(CountingTerm(MeasureBase.ℤ), @λ i -> Bernoulli(0.5))
        @test is_finite_domain(inf_ip.index_set) === false
        exp_inf = expand_logdensity(LogDensity(inf_ip, x_v))
        @test exp_inf == LogDensity(inf_ip, x_v)
    end

    @testset "Wrong element types are errors in every family: $(nameof(typeof(d)))" for (d, outside) in [
        (Normal(0.0, 1.0), Inf), (HalfNormal(1.0), -1.0), (Cauchy(0.0, 1.0), Inf), (Uniform(0.0, 1.0), 2.0),
        (Gamma(k = 2.0, σ = 1.0), -1.0), (Bernoulli(p = 0.3), 2), (Poisson(λ = 2.0), 1.5),
        (Exponential(λ = 1.0), -1.0), (Beta(2.0, 3.0), 2.0), (Binomial(5, 0.3), 6),
    ]
        n, x, c = variable(:n), variable(:x), variable(:c)
        senv = StageEnv(model_args = [n], conditioned = [x], eval_vars = [c])
        plan = compile_measure_logdensity(d^n, x, senv)
        @test bind_stages!(StagedRunner(plan); n = 2, x = [outside, outside])(; c = 0.0) == -Inf
        @test_throws ArgumentError bind_stages!(StagedRunner(plan); n = 2, x = ["a", "b"])
        @test_throws ArgumentError bind_stages!(StagedRunner(plan); n = 2, x = [1.0im, 2.0im])
    end

    @testset "Case 13: ForwardDiff primal and gradient across all compiled sufficient-statistic plans" begin
        # 1. Gamma unknown shape + rate
        n_v, x_v, a_v, b_v = variable(:n), variable(:x), variable(:a), variable(:b)
        senv_g = StageEnv(model_args = [n_v], conditioned = [x_v], eval_vars = [a_v, b_v])
        plan_g = compile_measure_logdensity(Gamma(k = a_v, λ = b_v)^n_v, x_v, senv_g)
        xg = exp.(randn(rng, 80))
        bg = bind_stages!(StagedRunner(plan_g); n = 80, x = xg)

        grad_staged = ForwardDiff.gradient(v -> bg(; a = v[1], b = v[2]), [2.2, 1.4])
        grad_ref = ForwardDiff.gradient(v -> logdensityof(Gamma(k = v[1], λ = v[2])^80, xg), [2.2, 1.4])
        @test isapprox(grad_staged, grad_ref; rtol = 1e-11)

        # Out-of-support `-Inf` under ForwardDiff returns finite zero-partial gradient (no NaN / type error!)
        bg_bad = bind_stages!(StagedRunner(plan_g); n = 3, x = [1.0, -1.0, 2.0])
        d_bad = bg_bad(; a = ForwardDiff.Dual(2.2, 1.0, 0.0), b = ForwardDiff.Dual(1.4, 0.0, 1.0))
        @test d_bad isa ForwardDiff.Dual
        @test ForwardDiff.value(d_bad) == -Inf

        # 2. 3-stage QR multiple regression gradient w.r.t. `(β..., σ)`
        X_v, y_v, β_v, σ_v = variable(:X), variable(:y), variable(:β), variable(:σ)
        Xm = randn(rng, 100, 3)
        yv = Xm * [1.0, -2.0, 0.5] .+ 0.3 .* randn(rng, 100)
        senv_r = StageEnv(
            model_args = [n_v, X_v],
            conditioned = [y_v],
            eval_vars = [β_v, σ_v],
            dims = Dict{Variable,Any}(X_v => (100, 3), n_v => 100),
        )
        plan_r = compile_measure_logdensity(
            IndexedProduct(1:n_v, @λ i -> Normal(dot(symview(X_v, i, :), β_v), σ_v)),
            y_v,
            senv_r,
        )
        br = bind_stages!(StagedRunner(plan_r); n = 100, X = Xm, y = yv)
        g_qr = ForwardDiff.gradient(v -> br(; β = v[1:3], σ = v[4]), [0.8, -1.7, 0.4, 0.5])
        g_qr_ref = ForwardDiff.gradient(
            v -> logdensityof(MeasureTheory.For(i -> Normal(dot(@view(Xm[i, :]), v[1:3]), v[4]), 1:100), yv),
            [0.8, -1.7, 0.4, 0.5],
        )
        @test isapprox(g_qr, g_qr_ref; rtol = 1e-11)
    end
end
