# Staged log-densities of whole models: what is computed at which stage, and the results.

using Test
using MeasureTheory
using MeasureTheory.Symbolic
using ForwardDiff
using LinearAlgebra: dot
using Random

@testset "Staged log-densities" begin
    rng = Random.Xoshiro(2026)

    @testset "iid Normal: O(1) evaluation, accurate for data far from zero" begin
        n_v, x_v, μ_v, σ_v = variable(:n), variable(:x), variable(:μ), variable(:σ)
        senv = StageEnv(model_args = [n_v], conditioned = [x_v], eval_vars = [μ_v, σ_v])

        plan = compile_measure_logdensity(Normal(μ_v, σ_v)^n_v, x_v, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0

        # Large-offset data (`1e8 + noise`) for which `∑x² - 2μ∑x + nμ²` loses all digits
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
        # For comparison, the raw moments
        raw_ssq = sum(abs2, x_big_off) - 2 * μ_test * sum(x_big_off) + N * μ_test^2
        val_naive_raw = -0.5 * N * log(2π) - N * log(σ_test) - 0.5 * raw_ssq / σ_test^2
        @test abs(val_staged - val_bf) < 1e-4
        @test abs(val_naive_raw - val_bf) > 100.0

        # Parameters that make no sense give what `logdensityof` gives
        for σ in (-0.5, 0.0, Inf, NaN)
            @test isequal(bound(; μ = μ_test, σ), logdensityof(Normal(μ_test, σ)^N, x_big_off)) ||
                  bound(; μ = μ_test, σ) ≈ logdensityof(Normal(μ_test, σ)^N, x_big_off)
        end
    end

    @testset "iid Gamma: O(1) evaluation, one pass over the data" begin
        n_v, x_v, a_v, b_v = variable(:n), variable(:x), variable(:a), variable(:b)
        senv = StageEnv(model_args = [n_v], conditioned = [x_v], eval_vars = [a_v, b_v])

        plan = compile_measure_logdensity(Gamma(k = a_v, λ = b_v)^n_v, x_v, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0
        # The support, `Σ x` and `Σ log(x)` are computed in the same loop
        cond_scheds = [s for s in plan.schedules if s.stage == STAGE_CONDITION]
        @test length(cond_scheds) == 1
        @test cond_scheds[1].kind === :guarded_fused

        x_pos = exp.(randn(rng, 600))
        runner = StagedRunner(plan)
        bound = bind_stages!(runner; n = 600, x = x_pos)
        @test isapprox(bound(; a = 2.3, b = 1.7), logdensityof(Gamma(k = 2.3, λ = 1.7)^600, x_pos); rtol = 1e-12)

        # The loop stops at `x[2]`, before `log` can fail
        bound_bad = bind_stages!(runner; n = 3, x = [1.5, -2.0, 0.8])
        @test bound_bad(; a = 2.3, b = 1.7) == -Inf
    end

    @testset "iid Bernoulli: O(1) evaluation, for a probability or a logit" begin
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

    @testset "Poisson with exposures `y[i] ~ Poisson(t[i] * λ)`: O(1) evaluation" begin
        n_v, t_v, y_v, λ_v = variable(:n), variable(:t), variable(:y), variable(:λ)
        senv = StageEnv(model_args = [n_v, t_v], conditioned = [y_v], eval_vars = [λ_v])

        meas = IndexedProduct(1:n_v, @λ i -> Poisson(t_v[i] * λ_v))
        plan = compile_measure_logdensity(meas, y_v, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0
        # `∑ t_i` doesn't depend on `y`, so it is computed a stage earlier
        @test all(s -> !isempty(s.bindings), plan.preparation)

        N = 300
        t_exp = 0.5 .+ 2.0 .* rand(rng, N)
        y_cnt = [rand(rng, Poisson(t_exp[i] * 1.8)) for i in 1:N]
        runner = StagedRunner(plan)
        bound = bind_stages!(runner; n = N, t = t_exp, y = y_cnt)
        ref_for = MeasureTheory.For(i -> Poisson(t_exp[i] * 2.4), 1:N)
        @test isapprox(bound(; λ = 2.4), logdensityof(ref_for, y_cnt); rtol = 1e-12)
    end

    @testset "Regression on one covariate: O(1) evaluation" begin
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

    @testset "Multiple regression: the workload chooses the summary, and changed data is noticed" begin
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
        @test runner.computations == [1, 1]

        β_test = [0.9, -0.4, 0.3, 1.8]
        ref_m = MeasureTheory.For(i -> Normal(dot(@view(X_mat[i, :]), β_test), 0.55), 1:N)
        @test isapprox(bound1(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec); rtol = 1e-12)

        # A new `y` doesn't require a new factorization of `X`
        y_vec2 = copy(y_vec) .+ 1.0
        bound2 = bind_stages!(runner; n = N, X = X_mat, y = y_vec2)
        @test runner.computations == [1, 2]
        @test isapprox(bound2(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec2); rtol = 1e-12)

        # Neither does changing `y_vec2` in place, which is noticed
        y_vec2[1] += 50.0
        bound3 = bind_stages!(runner; n = N, X = X_mat, y = y_vec2)
        @test runner.computations == [1, 3]
        @test isapprox(bound3(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec2); rtol = 1e-12)

        # For a single evaluation, or with little memory, nothing is computed ahead
        plan_direct = compile_measure_logdensity(meas, y_v, senv_tall; workload = Workload(expected_evaluations = 1, memory_budget = 32))
        @test count(s -> s.stage == STAGE_EVAL, plan_direct.schedules) == 1
        b_dir = bind_stages!(StagedRunner(plan_direct); n = N, X = X_mat, y = y_vec)
        @test isapprox(b_dir(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec); rtol = 1e-12)

        # Reference `optimize = false` plan check
        plan_unopt = compile_measure_logdensity(meas, y_v, senv_tall; optimize = false)
        @test isempty(plan_unopt.preparation)
        b_unopt = bind_stages!(StagedRunner(plan_unopt); n = N, X = X_mat, y = y_vec)
        @test isapprox(b_unopt(; β = β_test, σ = 0.55), logdensityof(ref_m, y_vec); rtol = 1e-12)
    end

    @testset "Logistic regression, also with repeated covariates" begin
        n_v, X_v, y_v, β_v = variable(:n), variable(:X), variable(:y), variable(:β)
        senv = StageEnv(model_args = [n_v, X_v], conditioned = [y_v], eval_vars = [β_v])

        # 600 rows, of which 5 are distinct
        patterns = randn(rng, 5, 3)
        row_ids = rand(rng, 1:5, 600)
        X_rep = patterns[row_ids, :]
        β_true = [0.8, -1.1, 0.5]
        y_bin = [rand(rng, Bernoulli(logitp = dot(@view(X_rep[i, :]), β_true))) for i in 1:600]

        meas = IndexedProduct(1:n_v, @λ i -> Bernoulli(1 / (1 + exp(-dot(symview(X_v, i, :), β_v)))))

        # A loop over the data remains
        plan_partial = compile_measure_logdensity(meas, y_v, senv)
        @test !isempty(last(plan_partial.preparation).bindings)
        @test count(s -> s.stage == STAGE_EVAL, plan_partial.schedules) == 1

        b_part = bind_stages!(StagedRunner(plan_partial); n = 600, X = X_rep, y = y_bin)
        β_q = [0.4, -0.9, 0.2]
        ref_lr = MeasureTheory.For(i -> Bernoulli(logitp = dot(@view(X_rep[i, :]), β_q)), 1:600)
        @test isapprox(b_part(; β = β_q), logdensityof(ref_lr, y_bin); rtol = 1e-12)

        # With `group_covariates`, the loop is over the 5 distinct rows
        plan_grp = compile_measure_logdensity(meas, y_v, senv; group_covariates = true)
        ev_scheds = [s for s in plan_grp.schedules if s.stage == STAGE_EVAL]
        @test length(ev_scheds) == 1
        @test ev_scheds[1].kind === :grouped_unique
        r_grp = StagedRunner(plan_grp)
        b_grp = bind_stages!(r_grp; n = 600, X = X_rep, y = y_bin)
        tbls = [v for v in values(last(r_grp.stages).env) if v isa GroupedTable]
        @test length(tbls) == 1 && length(tbls[1].unique_keys) == 5
        @test isapprox(b_grp(; β = β_q), logdensityof(ref_lr, y_bin); rtol = 1e-12)
    end

    @testset "Latent covariates are not taken for data" begin
        n_v, x_lat, y_v, α_v, β_v, σ_v = variable(:n), variable(:x_lat), variable(:y), variable(:α), variable(:β), variable(:σ)
        # `x_lat` is a parameter
        senv = StageEnv(model_args = [n_v], conditioned = [y_v], eval_vars = [x_lat, α_v, β_v, σ_v])

        meas = IndexedProduct(1:n_v, @λ i -> Normal(α_v + β_v * x_lat[i], σ_v))
        plan = compile_measure_logdensity(meas, y_v, senv)

        # so nothing computed ahead may depend on it
        for s in plan.preparation, (_, rhs) in s.bindings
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

    @testset "Groups: a loop over the groups, not the observations" begin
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

        # The loop is over the groups that occur in the data, whatever their number
        @test any(s -> s.kind === :scatter_group && s.stage == STAGE_CONDITION, plan.schedules)
        ev_scheds = [s for s in plan.schedules if s.stage == STAGE_EVAL]
        @test length(ev_scheds) == 1 && ev_scheds[1].kind === :grouped_unique

        bound = bind_stages!(StagedRunner(plan); n = N, group = groups, y = yv)
        θ_q = randn(rng, G)
        @test isapprox(
            bound(; θ = θ_q, σ = 0.8),
            logdensityof(MeasureTheory.For(i -> Normal(θ_q[groups[i]], 0.8), 1:N), yv);
            rtol = 1e-12,
        )
    end

    @testset "Empty data, data of the wrong shape or type, and infinite products" begin
        n_v, x_v, μ_v, σ_v = variable(:n), variable(:x), variable(:μ), variable(:σ)
        senv = StageEnv(model_args = [n_v], conditioned = [x_v], eval_vars = [μ_v, σ_v])
        plan = compile_measure_logdensity(Normal(μ_v, σ_v)^n_v, x_v, senv)

        # No data has log-density 0, whatever the parameters
        b_empty = bind_stages!(StagedRunner(plan); n = 0, x = Float64[])
        @test b_empty(; μ = 1.5, σ = 2.0) == 0.0
        @test b_empty(; μ = 1.5, σ = -1.0) == logdensityof(Normal(1.5, -1.0)^0, Float64[]) == 0.0

        # As for `logdensityof`: data of the wrong shape or element type is an error, while
        # data of the right type outside the support has log-density `-Inf`.
        for x in ([1.0, 2.0], [1.0, 2.0, 3.0, 4.0], 2.0, "abc", Any[1.0, "a", 3.0], [1.0, 2.0im, 3.0], [1.0, missing, 3.0])
            @test_throws ArgumentError bind_stages!(StagedRunner(plan); n = 3, x)
        end
        for x in ([1.0, NaN, 3.0], [1.0, Inf, 3.0])
            @test bind_stages!(StagedRunner(plan); n = 3, x)(; μ = 1.5, σ = 2.0) == -Inf
        end

        # An infinite product is not a sum over data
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

    @testset "Gradients with ForwardDiff" begin
        # Gamma with unknown shape and rate
        n_v, x_v, a_v, b_v = variable(:n), variable(:x), variable(:a), variable(:b)
        senv_g = StageEnv(model_args = [n_v], conditioned = [x_v], eval_vars = [a_v, b_v])
        plan_g = compile_measure_logdensity(Gamma(k = a_v, λ = b_v)^n_v, x_v, senv_g)
        xg = exp.(randn(rng, 80))
        bg = bind_stages!(StagedRunner(plan_g); n = 80, x = xg)

        grad_staged = ForwardDiff.gradient(v -> bg(; a = v[1], b = v[2]), [2.2, 1.4])
        grad_ref = ForwardDiff.gradient(v -> logdensityof(Gamma(k = v[1], λ = v[2])^80, xg), [2.2, 1.4])
        @test isapprox(grad_staged, grad_ref; rtol = 1e-11)

        # Out of the support, the value is `-Inf`
        bg_bad = bind_stages!(StagedRunner(plan_g); n = 3, x = [1.0, -1.0, 2.0])
        d_bad = bg_bad(; a = ForwardDiff.Dual(2.2, 1.0, 0.0), b = ForwardDiff.Dual(1.4, 0.0, 1.0))
        @test d_bad isa ForwardDiff.Dual
        @test ForwardDiff.value(d_bad) == -Inf

        # Multiple regression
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

@testset "ways to write a linear predictor" begin
    n, X, y, β, σ = map(variable, (:n, :X, :y, :β, :σ))
    senv = StageEnv(conditioned = [n, X, y], eval_vars = [β, σ])
    rng = Random.Xoshiro(5)
    data = (n = 20, X = randn(rng, 20, 2), y = randn(rng, 20))
    predictors = [
        (X, i, β) -> dot(X[i, :], β), (X, i, β) -> dot(view(X, i, :), β), (X, i, β) -> dot(β, X[i, :]),
        (X, i, β) -> X[i, :]' * β, (X, i, β) -> X[i, 1] * β[1] + X[i, 2] * β[2],
    ]
    for η in predictors
        model(n, X, β, σ) = For(i -> Normal(η(X, i, β), σ), 1:n)
        plan = compile_measure_logdensity(model(n, X, β, σ), y, senv)
        @test !any(s -> s.stage == STAGE_EVAL, plan.schedules)
        @test bind_stages!(StagedRunner(plan); data...)(β = [0.3, -0.2], σ = 0.8) ≈
              logdensityof(model(data.n, data.X, [0.3, -0.2], 0.8), data.y)
        @test_throws Exception bind_stages!(StagedRunner(plan); data...)(β = [0.3], σ = 0.8)
    end
end

@testset "linear models with an evaluation that doesn't depend on the number of data" begin
    n, X, Z, s, y = map(variable, (:n, :X, :Z, :s, :y))
    α, β, γ, σ = map(variable, (:α, :β, :γ, :σ))
    rng = Random.Xoshiro(11)
    N = 300
    Xm, Zm = randn(rng, N, 4), randn(rng, N, 2)
    scales = 0.5 .+ rand(rng, N)

    # The parameters as a vector, for ForwardDiff, and back
    flat(θ) = reduce(vcat, [x isa Number ? [x] : x for x in values(θ)])
    function unflat(θ, v)
        k = Ref(0)
        part(x) = x isa Number ? v[k[] += 1] : v[(k[] + 1):(k[] += length(x))]
        return NamedTuple{keys(θ)}(map(part, values(θ)))
    end
    allocated(bound, θ) = (bound(; θ...); @allocated bound(; θ...))

    # The value and the gradient agree with `logdensityof`. Unless the plan falls back to
    # its definition, an evaluation doesn't loop over the data, isn't given the data and
    # doesn't allocate.
    function check(bound, θ, reference; summarized = true)
        @test bound(; θ...) ≈ reference(θ) rtol = 1e-10
        gradient = ForwardDiff.gradient(v -> bound(; unflat(θ, v)...), flat(θ))
        @test gradient ≈ ForwardDiff.gradient(v -> reference(unflat(θ, v)), flat(θ)) rtol = 1e-8
        summarized || return
        @test !any(s -> s.stage == STAGE_EVAL, bound.plan.schedules)
        @test all(x -> !(x isa AbstractArray) || length(x) < N, values(bound.frozen_env))
        @test allocated(bound, θ) == 0
    end

    # The response for parameters `θ`, with noise of size `noise`
    simulate(mean, θ, noise) = mean(θ) .+ noise .* randn(rng, N)

    @testset "a broadcast: ŷ = α .+ X * β, y[i] ~ Normal(ŷ[i], σ)" begin
        ŷ = SymCall(Base.Broadcast.materialize, Any[SymCall(Base.Broadcast.broadcasted, Any[+, α, X * β])])
        model(n, ŷ, σ) = For(i -> Normal(ŷ[i], σ), 1:n)
        senv = StageEnv(model_args = [n, X], conditioned = [y], eval_vars = [α, β, σ])
        mean(θ) = θ.α .+ Xm * θ.β
        reference(ys) = θ -> logdensityof(model(N, mean(θ), θ.σ), ys)
        θ = (α = 1.4, β = [0.45, -0.9, 0.35, 0.7], σ = 0.4)
        y_noisy = simulate(mean, θ, 0.3)
        y_exact = simulate(mean, θ, 1e-10)
        for workload in (Workload(), Workload(prefer_qr = false))
            runner = StagedRunner(compile_measure_logdensity(model(n, ŷ, σ), y, senv; workload))
            bound = bind_stages!(runner; n = N, X = Xm, y = y_noisy)
            check(bound, θ, reference(y_noisy))
            # A vector `α` isn't a scalar
            check(bound, (α = fill(1.4, N), β = θ.β, σ = 0.4), reference(y_noisy); summarized = false)
            # Residuals far below the rounding error of the fitted values
            check(bind_stages!(runner; n = N, X = Xm, y = y_exact), (θ..., σ = 1e-9), reference(y_exact); summarized = false)
            # Data outside the support
            y_inf = copy(y_noisy)
            y_inf[3] = Inf
            @test bind_stages!(runner; n = N, X = Xm, y = y_inf)(; θ...) == reference(y_inf)(θ) == -Inf
        end
    end

    @testset "a loop over the coefficients: y[i] ~ Normal(α + Σⱼ X[i, j] * β[j], σ)" begin
        j = variable(:j)
        model(n, X, α, β, σ) = For(i -> Normal(α + Sum(j, axes(X, 2), X[i, j] * β[j]), σ), 1:n)
        senv = StageEnv(model_args = [n, X], conditioned = [y], eval_vars = [α, β, σ])
        mean(θ) = θ.α .+ Xm * θ.β
        reference(ys) = θ -> logdensityof(For(i -> Normal(mean(θ)[i], θ.σ), 1:N), ys)
        θ = (α = 1.4, β = [0.45, -0.9, 0.35, 0.7], σ = 0.4)
        y_noisy = simulate(mean, θ, 0.3)
        y_exact = simulate(mean, θ, 1e-10)
        runner = StagedRunner(compile_measure_logdensity(model(n, X, α, β, σ), y, senv))
        check(bind_stages!(runner; n = N, X = Xm, y = y_noisy), θ, reference(y_noisy))
        check(bind_stages!(runner; n = N, X = Xm, y = y_exact), (θ..., σ = 1e-9), reference(y_exact); summarized = false)
    end

    @testset "a scale for each datum: y[i] ~ Normal(α + X[i, :]' * β + Z[i, :]' * γ, s[i] * σ)" begin
        model(n, X, Z, s, α, β, γ, σ) =
            For(i -> Normal(α + dot(view(X, i, :), β) + dot(view(Z, i, :), γ), s[i] * σ), 1:n)
        senv = StageEnv(model_args = [n, X, Z, s], conditioned = [y], eval_vars = [α, β, γ, σ])
        mean(θ) = θ.α .+ Xm * θ.β .+ Zm * θ.γ
        reference(ys; s = scales) = θ -> logdensityof(model(N, Xm, Zm, s, θ...), ys)
        θ = (α = 1.4, β = [0.45, -0.9, 0.35, 0.7], γ = [-0.4, 0.6], σ = 0.4)
        y_noisy = mean(θ) .+ 0.3 .* scales .* randn(rng, N)
        y_exact = simulate(mean, θ, 1e-10)
        runner = StagedRunner(compile_measure_logdensity(model(n, X, Z, s, α, β, γ, σ), y, senv))
        check(bind_stages!(runner; n = N, X = Xm, Z = Zm, s = scales, y = y_noisy), θ, reference(y_noisy))
        check(
            bind_stages!(runner; n = N, X = Xm, Z = Zm, s = scales, y = y_exact), (θ..., σ = 1e-9), reference(y_exact);
            summarized = false,
        )
        # Scales that are negative or zero
        for bad in (-1.0, 0.0)
            s_bad = copy(scales)
            s_bad[5] = bad
            value = bind_stages!(runner; n = N, X = Xm, Z = Zm, s = s_bad, y = y_noisy)(; θ...)
            @test isequal(value, reference(y_noisy; s = s_bad)(θ)) || value ≈ reference(y_noisy; s = s_bad)(θ)
        end
    end
end

@testset "plans say what they are" begin
    n, x, μ, σ = map(variable, (:n, :x, :μ, :σ))
    plan = compile_measure_logdensity(Normal(μ, σ)^n, x, StageEnv(conditioned = [n, x], eval_vars = [μ, σ]))
    @test repr(plan) == "StagedPlan(no loops per evaluation)"
    @test repr(StagedRunner(plan)) == "StagedRunner(StagedPlan(no loops per evaluation))"
    @test repr(bind_stages!(StagedRunner(plan); n = 2, x = [0.1, 0.2])) == "BoundStagedCallable(; μ, σ)"
    unoptimized = compile_measure_logdensity(Normal(μ, σ)^n, x, StageEnv(conditioned = [n, x], eval_vars = [μ, σ]); optimize = false)
    @test repr(unoptimized) == "StagedPlan(not optimized)"
end

# These belong in `test/runtests.jl`
