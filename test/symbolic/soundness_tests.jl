# Hand-picked cases where a rewrite once changed a result. The laws they are instances of
# are tested on random input in `properties/`.

module StagedSoundness

using Test
using ForwardDiff
using LinearAlgebra
using LogExpFunctions: xlogy, xlog1py
using MeasureBase: MeasureBase, ▷, ⋄
using MeasureTheory
using MeasureTheory.Symbolic

const SC = MeasureTheory.SymbolicCodegen

"The value of `f()`, or the type of the exception it throws"
outcome(f) = try
    f()
catch e
    e isa Union{InterruptException,OutOfMemoryError,StackOverflowError} && rethrow()
    typeof(e)
end

agree(a, b; rtol = 1e-10) = a === b || isequal(a, b)
agree(a::Real, b::Real; rtol = 1e-10) = isequal(a, b) || a == b || isapprox(a, b; rtol, atol = rtol)

# Bind the data, then evaluate, all by keyword as in `StagedRunner(plan)(; ...)`
run_staged(expr, senv; kwargs...) = StagedRunner(compile_staged(expr, senv))(; kwargs...)
run_exact(expr; kwargs...) = eval_scalar(expr; kwargs...)
same_value(expr, senv; kwargs...) =
    agree(outcome(() -> run_staged(expr, senv; kwargs...)), outcome(() -> run_exact(expr; kwargs...)))

"Log-density of `measure` at `point` through a staged plan"
staged_logdensity(measure, point, senv; kwargs...) =
    StagedRunner(compile_measure_logdensity(measure, point, senv))(; kwargs...)

# `family(params...)^n` at `x`, with symbolic parameters, size and data
function staged_iid(family, params, x)
    vars = ntuple(i -> variable(Symbol(:p, i)), length(params))
    n, data = variable(:n), variable(:data)
    senv = StageEnv(model_args = [n], conditioned = [data], eval_vars = collect(vars))
    kwargs = NamedTuple{ntuple(i -> Symbol(:p, i), length(params))}(params)
    return staged_logdensity(family(vars...)^n, data, senv; n = length(x), data = x, kwargs...)
end
iid_agrees(family, params, x; rtol = 1e-10) = agree(
    outcome(() -> staged_iid(family, params, x)),
    outcome(() -> logdensityof(family(params...)^length(x), x));
    rtol,
)

@testset "Combining plain and symbolic measures and kernels" begin
    k, f, m = (@λ x -> Normal(x, 1.0)), (@λ x -> 2x), Normal(variable(:a), 1.0)
    for μ in (Normal(), tosym(m))
        @test isequal(MeasureBase.mbind(k, μ), SymBind(μ, k))
        @test isequal(μ ▷ k, SymBind(μ, k))
        @test isequal(pushfwd(f, μ), SymPushforward(f, μ))
        @test isequal(f ⋄ μ, SymPushforward(f, μ))
    end
    @test isempty(Test.detect_ambiguities(MeasureTheory.Symbolic, MeasureTheory.SymbolicCodegen))
end

# Functions can also refer to variables as globals
const LEVELS, SPREAD = variable(:levels), variable(:spread)
helper(i) = Normal(LEVELS[i], SPREAD)
@testset "variables that a function uses as globals" begin
    y = variable(:y)
    senv = StageEnv(conditioned = [y], eval_vars = [LEVELS, SPREAD])
    levels, spread, ys = [0.3, -0.4], 1.2, [0.1, 0.5]
    for f in (i -> Normal(LEVELS[i], SPREAD), helper, i -> helper(i), i -> only(map(j -> Normal(LEVELS[j], SPREAD), (i,))))
        @test staged_logdensity(For(f, 1:2), y, senv; y = ys, levels, spread) ≈
              logdensityof(For(i -> Normal(levels[i], spread), 1:2), ys)
    end
    pair = MeasureBase.mbind(x -> Normal(x, SPREAD), Normal(), tuple)
    @test staged_logdensity(pair, y, senv; y = (0.1, 0.5), levels, spread) ≈
          logdensityof(Normal(), 0.1) + logdensityof(Normal(0.1, 1.2), 0.5)
    # A branch on the index can't be traced, so the variable stays hidden
    branching = For(i -> i > 1 ? Normal(LEVELS[i], SPREAD) : Normal(), 1:2)
    @test_throws Exception staged_logdensity(branching, y, senv; y = ys, levels, spread)
end

@testset "Rewrites never change a result" begin
    n, m, x, y, z, c = map(variable, (:n, :m, :x, :y, :z, :c))
    β, σ, λ = map(variable, (:β, :σ, :λ))
    t, w, X = map(variable, (:t, :w, :X))
    s = StageEnv(model_args = [n, m], conditioned = [x, y, z], eval_vars = [c])

    @testset "dot products inside nonlinear predictors and conditions" begin
        # Every product is -0.0, but dot on these arrays gives +0.0.
        rows, b, ys = zeros(UInt8, 2, 2), [-2.0, -2.0], [-3.0, -3.0]
        senv = StageEnv(model_args = [n, X], conditioned = [y], eval_vars = [β, c])
        regression = IndexedProduct(1:n, @λ i -> Normal(exp(c / dot(symview(X, i, :), β)), 1.0))
        runner = StagedRunner(compile_measure_logdensity(regression, y, senv))
        @test runner(; n = 2, X = rows, y = ys, β = b, c = 1.0) == -Inf
        @test runner(; n = 2, X = rows, y = ys, β = b, c = -1.0) ≈ logdensityof(Normal()^2, ys)

        # A comparison can hide both a change of sign and the NaN from inexact(::Integer).
        branch = IndexedProduct(1:n, @λ i -> Normal(IfTerm(symgt(c / dot(X[i, :], β), 0.0), 1.0, 2.0), 1.0))
        choose = StagedRunner(compile_measure_logdensity(branch, y, senv))
        expected = logdensityof(Normal(1.0, 1.0)^2, ys)
        @test choose(; n = 2, X = rows, y = ys, β = b, c = 1.0) ≈ expected
        @test choose(; n = 2, X = Int8[1 0; 1 0], y = ys, β = Int8[1, 2], c = 1.0) ≈ expected

        product = IndexedProduct(1:n, @λ i -> Normal(exp(c / (X[i, :]' * β)), 1.0))
        @test staged_logdensity(product, y, senv; n = 2, X = rows, y = ys, β = b, c = 1.0) == -Inf

        # At half an ulp, a Float32 dot can round to zero while a widened sum
        # is positive. Compare to the definition on this platform's BLAS.
        select = IndexedProduct(1:n, @λ i -> Normal(IfTerm(symgt(dot(symview(X, i, :), β), 0.0), 1.0, 2.0), 1.0))
        plan = compile_measure_logdensity(select, y, senv)
        data = repeat(Float32[1 0x1p-24 -1], 2, 1)
        kw = (n = 2, X = data, y = ys, β = ones(Float32, 3))
        @test StagedRunner(plan)(; kw...) ≈ eval_scalar(plan.definition; kw...)
        @test runner(; kw..., X = -data, c = 1.0) ≈ eval_scalar(runner.plan.definition; kw..., X = -data, c = 1.0)

        # Even the sign can be wrong. The first product rounds to 1 in
        # Float32. Summing the rounded products in Float64 gives 2^-27,
        # while the exact dot product is -2^-27.
        δ = Float32(2.0^-13)
        data = repeat(Float32[(1 - δ) 0x1p-27 -1], 2, 1)
        kw = (n = 2, X = data, y = ys, β = Float32[1 + δ, 1, 1])
        @test StagedRunner(plan)(; kw...) ≈ eval_scalar(plan.definition; kw...)
        @test runner(; kw..., X = -data, c = 1.0) ≈ eval_scalar(runner.plan.definition; kw..., X = -data, c = 1.0)
        by_row = IndexedProduct(1:n, @λ i -> Normal(IfTerm(symgt(X[i, :]' * β, 0.0), 1.0, 2.0), 1.0))
        indexed = compile_measure_logdensity(by_row, y, senv)
        @test StagedRunner(indexed)(; kw...) ≈ eval_scalar(indexed.definition; kw...)

        # A zero primal can have nonzero derivatives.
        logits = IndexedProduct(1:n, @λ i -> Bernoulli(logitp = dot(symview(X, i, :), β)))
        env = StageEnv(model_args = [n, X], conditioned = [y], eval_vars = [β])
        score = StagedRunner(compile_measure_logdensity(logits, y, env))
        ll = θ -> score(; n = 2, X = [1.0 2.0; 2.0 4.0], y = [true, false], β = θ)
        @test ForwardDiff.gradient(ll, [2.0, -1.0]) ≈ [-0.5, -1.0]
    end

    @testset "a summary cannot hide the sign of zero or a failed rewrite" begin
        weighted = Sum(1:n, @λ i -> c * x[i])
        # Summing -1 and 1 gives +0.0. Taking c out of the sum gives -0.0.
        @test run_staged(exp(1 / weighted), s; n = 2, x = [1.0, -1.0], c = -1.0) == Inf
        # The marker must have turned back into an ordinary sum before code generation.
        @test SC._contains_sum(SC.optimize_scalar(exp(1 / weighted), s))
        # log1pexp(-Inf) would conceal the overflow in sum(x) * c.
        xs = fill(floatmax(Float64), 2)
        @test same_value(SC.log1pexp(weighted), s; n = 2, x = xs, c = -inv(floatmax(Float64)))
        magnitude = StagedRunner(compile_staged(abs(weighted), s))
        @test ForwardDiff.derivative(a -> magnitude(; n = 2, x = [-3.0, 1.0], c = a), 0.0) == -2.0
        choice = IfTerm(symgt(weighted, 0.0), 1.0, 2.0)
        @test run_staged(choice, s; n = 2, x = [1, 2], c = 1) == 1.0
        # The same sum can still be summarized outside the comparison.
        plan = compile_staged(weighted + choice, s)
        @test any(b -> last(b) isa SC.Reduction, SC.prepared_bindings(plan))
        @test StagedRunner(plan)(; n = 2, x = [1.0, 2.0], c = 2.0) == 7.0
    end

    @testset "a sum over part of an array reads only that part" begin
        @test same_value(c * Sum(1:n, @λ i -> x[i]^2), s; n = 2, x = [1.0, 2.0, 3.0], c = 1.0)
        @test same_value(c * Sum(1:n, @λ i -> x[i] * y[i]), s; n = 2, x = [1.0, 2.0, 3.0], y = [1.0, 2.0], c = 1.0)

        senv = StageEnv(model_args = [n, t, w, X], conditioned = [y], eval_vars = [β, σ, λ])
        poisson = IndexedProduct(1:n, @λ i -> Poisson(t[i] * w[i] * λ))
        ts, ws = [0.5, 1.5, 2.0, 9.0], [1.0, 2.0, 0.5, 9.0]
        @test staged_logdensity(poisson, y, senv; n = 2, t = ts, w = ws, y = [1, 2], λ = 0.7) ≈
              logdensityof(For(i -> Poisson(ts[i] * ws[i] * 0.7), 1:2), [1, 2])

        through_origin = IndexedProduct(1:n, @λ i -> Normal(β * t[i], σ))
        @test staged_logdensity(through_origin, y, senv; n = 2, t = ts, y = [0.3, 0.1], β = 0.2, σ = 1.1) ≈
              logdensityof(For(i -> Normal(0.2 * ts[i], 1.1), 1:2), [0.3, 0.1])

        rows = [1.0 2.0; 0.5 -1.0; 2.0 0.1; -1.0 1.0; 9.0 9.0; 8.0 8.0]
        b, ys = [0.4, -0.3], [0.1, 0.2, 0.3, 0.4]
        regression = IndexedProduct(1:n, @λ i -> Normal(dot(symview(X, i, :), β), σ))
        @test staged_logdensity(regression, y, senv; n = 4, X = rows, y = ys, β = b, σ = 0.9) ≈
              logdensityof(For(i -> Normal(dot(view(rows, i, :), b), 0.9), 1:4), ys)
        # A coefficient vector of the wrong length is an error, not a truncated product
        @test_throws DimensionMismatch staged_logdensity(
            regression, y, senv; n = 4, X = rows, y = ys, β = [0.4, -0.3, 1.0], σ = 0.9,
        )
    end

    @testset "0 * log(0) is 0 in a density" begin
        @test iid_agrees(Beta, (1.0, 2.0), [0.0, 0.5])
        @test iid_agrees(Beta, (2.0, 1.0), [1.0, 0.5])
        senv = StageEnv(model_args = [n, t], conditioned = [y], eval_vars = [λ])
        poisson = IndexedProduct(1:n, @λ i -> Poisson(t[i] * λ))
        @test staged_logdensity(poisson, y, senv; n = 2, t = [0.5, 2.0], y = [0, 0], λ = 0.0) == 0.0
        @test staged_logdensity(poisson, y, senv; n = 2, t = [0.5, 2.0], y = [0, 1], λ = 0.0) == -Inf
    end

    @testset "log1p keeps the digits of small arguments" begin
        @test same_value(c * Sum(1:n, @λ i -> log1p(x[i])), s; n = 2, x = [1e-17, 2e-17], c = 1e17)
        @test iid_agrees(Beta, (1.0, 1e17), [1e-17, 2e-17])
    end

    @testset "sums of logs do not overflow in any precision" begin
        for T in (Float16, Float32, Float64)
            xs = fill(T(0.95), 2_000)
            @test SC.reduce_over(SC.SumLogMonoid(), eachindex(xs), i -> xs[i]) ≈ T(sum(log ∘ Float64, xs))
        end
        @test iid_agrees(Cauchy, (0.0f0, 1.0f0), fill(0.95f0, 300); rtol = 1e-5)
        extremes = [floatmax(), floatmin(), nextfloat(0.0), 1.0, 1e300, 1e-300]
        sumlog(xs) = SC.reduce_over(SC.SumLogMonoid(), eachindex(xs), i -> xs[i])
        @test sumlog(extremes) ≈ sum(log, extremes)
        @test sumlog([0.0, 1.0]) == -Inf
        @test sumlog([Inf, 1.0]) == Inf
        @test isnan(sumlog([0.0, Inf]))
        @test isnan(sumlog([1.0, NaN]))
        @test sumlog(Any[0.5f0, 1e-9]) ≈ log(0.5) + log(1e-9)
        mixed = Any[2.0, ForwardDiff.Dual(3.0, 1.0)]
        @test ForwardDiff.partials(sumlog(mixed), 1) ≈ 1 / 3
        for v in (0.0, Inf, NaN)
            duals = [ForwardDiff.Dual(v, 1.0), ForwardDiff.Dual(2.0, 1.0)]
            @test isequal(ForwardDiff.value(sumlog(duals)), log(v))
        end
    end

    @testset "a variable bound twice keeps its inner meaning" begin
        j, k = variable(:j), variable(:k)
        e = Sum(1:n, Lambda(j, Sum(1:m, Lambda(j, x[j])) * Sum(1:m, Lambda(k, y[k] * z[j]))))
        @test same_value(c * e, s; n = 2, m = 2, x = [1.0, 2.0], y = [3.0, 4.0], z = [10.0, 20.0], c = 1.0)
    end

    @testset "densities at extreme scales" begin
        for (σ, xs) in ((1e200, [1e200, -2e200]), (1e-200, [1e-200, 3e-200]))
            @test iid_agrees(Normal, (0.0, σ), xs)
        end
        @test iid_agrees(Normal, (0.0f0, 1.0f20), [1.0f20, -2.0f20]; rtol = 1e-5)
        @test iid_agrees(Normal, (0.0f0, 1.0f-23), [1.0f-23, 3.0f-23]; rtol = 1e-5)
        for η in (Inf, -Inf)
            @test iid_agrees(p -> Bernoulli(logitp = p), (η,), [η > 0, η > 0])
            @test iid_agrees(p -> Bernoulli(logitp = p), (η,), [true, false])
        end
        binomial_logit(n, η) = Binomial(n = n, logitp = η)
        @test staged_iid(binomial_logit, (3, 1e200), [3]) == 0.0
        @test staged_iid(binomial_logit, (3, -1e200), [0, 0]) == 0.0
        @test iid_agrees(binomial_logit, (3, 1e200), [2, 3])
        p = prevfloat(1.0)
        ℓ = staged_iid(Binomial, (3, ForwardDiff.Dual(p, 1.0)), [3])
        @test only(ForwardDiff.partials(ℓ)) ≈ 3 / p
        @test iid_agrees(p -> Poisson(λ = p), (Inf,), [1, 2])
        @test same_value(Sum(1:n, @λ i -> (x[i] * c)^2), s; n = 2, x = [1e200, 1e200], c = 1e-200)
    end

    @testset "Float32 in, Float32 out" begin
        @test staged_iid(Normal, (0.5f0, 2.0f0), Float32[1, 2, 3]) isa Float32
        @test staged_iid(Normal, (0.5f0, 2.0f0), Float32[]) isa Float32
        @test staged_iid(p -> Bernoulli(p), (0.5f0,), [true, false]) isa Float32
        @test staged_iid(Normal, (0.5, 2.0f0), Float32[1, 2, 3]) isa Float64
        @test staged_iid(Normal, (0, 2), [1, 2, 3]) isa Float64
    end

    @testset "relative densities outside the support of either measure" begin
        cases = [
            (Normal(), Exponential(1.0), -1.0), (Exponential(1.0), Normal(), -1.0),
            (Exponential(1.0), Gamma(2.0, 1.0), -1.0), (Dirac(0.5), Normal(), 0.5),
            (Normal(), Dirac(0.5), 0.2), (Normal(), Dirac(0.5), 0.5),
            (Poisson(1.0), Bernoulli(0.5), 3), (Uniform(0.0, 2.0), Uniform(0.0, 1.0), 1.5),
            (Uniform(0.0, 1.0), Uniform(0.0, 2.0), 1.5), (Uniform(0.0, 1.0), Uniform(0.0, 2.0), 3.0),
            (Normal(1.0, 2.0), Normal(0.0, 1.0), 0.3), (Normal()^2, Exponential(1.0)^2, [-1.0, 1.0]),
        ]
        for (μ, ν, point) in cases
            expected = logdensity_rel(μ, ν, point)
            p = variable(:p)
            plan = compile_staged(LogDensityRel(μ, ν, p), StageEnv(eval_vars = [p]))
            @test agree(StagedRunner(plan)(; p = point), expected)
            @test agree(eval_scalar(expand_logdensity(LogDensityRel(μ, ν, p)); p = point), expected)
        end
    end

    @testset "points of the wrong shape are errors" begin
        pair = Product(Normal(), Normal())
        named = NamedProduct((a = Normal(), b = Normal()))
        cases = [
            (pair, (1.0, 2.0, 3.0), productmeasure((Normal(), Normal()))),
            (pair, [1.0, 2.0], productmeasure((Normal(), Normal()))),
            (named, (a = 1.0, b = 2.0, c = 3.0), productmeasure((a = Normal(), b = Normal()))),
            (named, (b = 1.0, a = 2.0), productmeasure((a = Normal(), b = Normal()))),
            (named, (a = 1.0, b = 2.0), productmeasure((a = Normal(), b = Normal()))),
            (Normal()^6, ones(2, 3), Normal()^6),
            (Normal()^2, (1.0, 2.0), Normal()^2),
            (Normal()^(2, 3), ones(2, 3), Normal()^(2, 3)),
            (Normal()^(2, 3), ones(6), Normal()^(2, 3)),
            (Counting(MeasureBase.ℤ), 1.5, Counting(MeasureBase.ℤ)),
            (Counting(MeasureBase.ℤ), "a", Counting(MeasureBase.ℤ)),
            (Counting(MeasureBase.ℤ)^2, [1.5, 2.0], Counting(MeasureBase.ℤ)^2),
        ]
        for (measure, point, reference) in cases
            p = variable(:p)
            run(stage) = outcome(() -> staged_logdensity(measure, p, StageEnv(p => stage); p = point))
            expected = outcome(() -> logdensityof(reference, point))
            @test agree(run(STAGE_CONDITION), expected)
            @test agree(run(STAGE_EVAL), expected)
        end
    end

    @testset "code is not moved past the condition that protects it" begin
        guarded = Sum(1:n, @λ i -> IfTerm(symgt(c, 0), log(c) * x[i], -x[i] * c))
        for c0 in (-1.0, 2.0)
            @test same_value(guarded, s; n = 3, x = [1.0, 2.0, 3.0], c = c0)
        end
        @test same_value(Sum(1:n, @λ i -> log(c) * x[i]), s; n = 0, x = Float64[], c = -1.0)
        @test same_value(Sum(1:n, @λ i -> log(c) * x[i]), s; n = 1, x = [1.0], c = -1.0)
    end

    @testset "a plan fits data of any size, whatever its size hints" begin
        g, θ = variable(:g), variable(:θ)
        senv = StageEnv(
            model_args = [n, g], conditioned = [y], eval_vars = [θ, σ], dims = Dict{Variable,Any}(θ => 3, n => 4),
        )
        plan = compile_measure_logdensity(IndexedProduct(1:n, @λ i -> Normal(θ[g[i]], σ)), y, senv)
        for (gs, θs) in (([1, 2, 1, 2], [0.1, 0.2]), ([5, 1, 3, 3, 2], [1.0, 2.0, 3.0, 4.0, 5.0]), ([1, 1], [0.5, Inf, NaN]))
            ys = collect(0.1:0.1:0.1 * length(gs))
            staged = bind_stages!(StagedRunner(plan); n = length(gs), g = gs, y = ys)(; θ = θs, σ = 0.7)
            @test staged ≈ logdensityof(For(i -> Normal(θs[gs[i]], 0.7), eachindex(gs)), ys)
        end
    end

    @testset "regression keeps its digits when the covariate is far from zero" begin
        senv = StageEnv(model_args = [n, t], conditioned = [y], eval_vars = [β, σ])
        plan = compile_measure_logdensity(IndexedProduct(1:n, @λ i -> Normal(β * t[i], σ)), y, senv)
        for offset in (1e7, 1e8)
            ts = offset .+ sin.(1:100)
            ys = 2 .* ts .+ cos.(1:100)
            staged = bind_stages!(StagedRunner(plan); n = 100, t = ts, y = ys)(; β = 2 + 1e-9, σ = 1.0)
            exact = sum(zip(ts, ys)) do (ti, yi)
                r = big(yi) - big(2 + 1e-9) * big(ti)
                -log(2 * big(π)) / 2 - r^2 / 2
            end
            @test staged ≈ Float64(exact) rtol = 1e-7
        end
    end

    @testset "infinities and NaN follow the arithmetic of the original expression" begin
        data = [1.0, 2.0]
        @test same_value(0 * c + Sum(1:n, @λ i -> x[i]), s; n = 2, x = data, c = Inf)
        @test same_value(c - c + Sum(1:n, @λ i -> x[i]), s; n = 2, x = data, c = Inf)
        @test same_value(exp(log(c)), s; c = -1.0)
        @test same_value(Sum(1:n, @λ i -> c * x[i]), s; n = 0, x = Float64[], c = Inf)
        @test same_value(Sum(1:n, @λ i -> log(x[i] * c)), s; n = 2, x = [-1.0, -2.0], c = -3.0)
        @test same_value(Sum(1:n, @λ i -> (x[i] - c)^2), s; n = 2, x = [Inf, 1.0], c = 0.5)
        @test same_value(LogSumExp(1:n, @λ i -> x[i]), s; n = 2, x = [Inf, Inf])
        @test eval_scalar(LogSumExp(1:2, @λ i -> [Inf, Inf][i])) == Inf
        @test isnan(eval_scalar(LogSumExp(1:2, @λ i -> [NaN, 1.0][i])))
        duals = [ForwardDiff.Dual(Inf, 1.0), ForwardDiff.Dual(Inf, 2.0)]
        @test ForwardDiff.value(eval_scalar(LogSumExp(1:2, @λ i -> duals[i]))) == Inf
        @test same_value(Sum(1:n, @λ i -> 0 * x[i]), s; n = 2, x = [NaN, 1.0])
    end

    @testset "numbers of any type have the density of the same Float64" begin
        for T in (UInt8, UInt16, UInt32, UInt64, Int8, Int16, Int32, Int64, Float32)
            for (family, params, xs) in [
                (Exponential, (0.5,), [6, 3]), (Gamma, (2.0, 0.5), [6, 1]), (Normal, (1.0, 2.0), [0, 3]), (Cauchy, (1.0, 2.0), [0, 3]),
                (Poisson, (3.0,), [0, 100]), (Beta, (2.0, 1.0), [1, 1]), (Bernoulli, (0.3,), [0, 1]),
            ]
                @test staged_iid(family, params, T.(xs)) ≈ logdensityof(family(params...)^2, Float64.(xs))
            end
        end
        @test iid_agrees(Beta, (2.0, 1.5), UInt8[1])
        k, l, a, b = map(variable, (:k, :l, :a, :b))
        senv = StageEnv(model_args = [n, k, l], conditioned = [y], eval_vars = [a, b])
        # The same model with variables and with numbers. Its own arithmetic keeps the types that it has.
        both(f; data...) = isapprox(
            staged_logdensity(IndexedProduct(1:n, @λ i -> f(k[i], l[i], a, b)), y, senv; n = 2, data...),
            logdensityof(For(i -> f(data[:k][i], data[:l][i], data[:a], data[:b]), 1:2), data[:y]),
        )
        for T in (UInt8, Int8, Int32, Int64)
            values = (k = T[100, 20], l = T[90, 3], y = [7.0, 1.0], a = 0.1, b = 0.01)
            @test both((k, l, a, b) -> Normal(a - k * b, 1.0); values...)
            @test both((k, l, a, b) -> Normal((k * 1.0) * l * b, 1e2); values...)
            @test both((k, l, a, b) -> Normal((k + 0.0) * l * b, 1e2); values...)
            @test both((k, l, a, b) -> Normal(-(k * 1.0) * b, 1.0); values...)
            @test both((k, l, a, b) -> Normal((k / 1) * l + b, 1e2); values...)
            @test both((k, l, a, b) -> Normal(k * l + b, 1e2); values...)
            @test both((k, l, a, b) -> Exponential(logλ = a - l * b); values...)
            @test both((k, l, a, b) -> Gamma(k = l + a, λ = exp(b * k)); values...)
            # Negative only where it is the parameter
            flipped(k, x, y) = k isa Integer ? (k > 50 ? x : y) : IfTerm(symgt(k, 50), x, y)
            @test both((k, l, a, b) -> Normal(-flipped(k, a, l), 1e2); values...)
        end
        large = (k = [2^40, 2^41], l = [2^30, 2^30], y = [0.5, 0.7], a = 0.1, b = 0.2)
        @test both((k, l, a, b) -> Normal((k / 1) * l + b, 1e20); large...)
        @test both((k, l, a, b) -> Normal(k * l + b, 1e20); large...)
        # Integers as parameters: `y - a` is exact, and `a * k` can wrap around
        @test both((k, l, a, b) -> Normal(a, 1.0); large..., y = [2^60 + 5, 2^60 - 3], a = 2^60)
        @test both((k, l, a, b) -> Normal(a * k + b, 1e19); large..., a = 2^23)
        @test both((k, l, a, b) -> Normal(a * k + b, 1.0); large..., k = UInt8[100, 200], a = 0x03)
    end

    @testset "an index is computed as it is written" begin
        θ, g = variable(:θ), variable(:g)
        senv = StageEnv(model_args = [n, g], conditioned = [y], eval_vars = [θ, σ])
        θs, ys = collect(0.1:0.1:1.0), [0.3, 0.1, 0.4]
        @test staged_logdensity(IndexedProduct(1:n, @λ i -> Normal(θ[g[i]^2 + 0], σ)), y, senv; n = 3, g = [2, 1, 3], y = ys, θ = θs, σ = 0.7) ≈
              logdensityof(For(i -> Normal(θs[(2, 1, 3)[i]^2], 0.7), 1:3), ys)
    end

    @testset "a probability is between zero and one" begin
        a, b = variable(:a), variable(:b)
        senv = StageEnv(model_args = [n, t], conditioned = [y], eval_vars = [a, b])
        ts = [0.1, 0.5]
        for (as, ys) in ((0.9, [1, 1]), (0.9, [0, 1]), (-0.2, [0, 0]), (-0.2, [1, 0]), (0.2, [0, 1]))
            @test staged_logdensity(IndexedProduct(1:n, @λ i -> Bernoulli(a + b * t[i])), y, senv; n = 2, t = ts, y = ys, a = as, b = 0.6) ≈
                  logdensityof(For(i -> Bernoulli(as + 0.6 * ts[i]), 1:2), ys)
        end
        for p in (-1.0, -0.1, 0.0, 0.3, 1.0, 1.5), x in (0, 1)
            @test iid_agrees(Bernoulli, (p,), [x, x])
        end
    end

    @testset "a sum over the columns stays in the loop if a factor depends on the row" begin
        a, b, g = map(variable, (:a, :b, :g))
        senv = StageEnv(model_args = [n, t, g, X], conditioned = [y], eval_vars = [a, b, β])
        rows, bs, as, ts = [1.0 2.0; 0.5 -1.0; 2.0 0.1], [0.4, -0.3], [0.7, 1.2], [0.5, 1.0, 1.5]
        for (f, ys) in [
            ((a, b, g, t, η) -> Poisson(logλ = a[g] * η)) => [1, 0, 2],
            ((a, b, g, t, η) -> Poisson(logλ = η * exp(-b * t))) => [1, 0, 2],
            ((a, b, g, t, η) -> Normal(μ = 0.0, logσ = a[g] * η)) => [0.3, 0.1, 0.4],
            ((a, b, g, t, η) -> Gamma(k = exp(η), logλ = abs(b + η))) => [0.3, 0.1, 0.4],
        ], workload in (Workload(), Workload(expected_evaluations = 1), Workload(prefer_qr = false))
            model = IndexedProduct(1:n, @λ i -> f(a, b, g[i], t[i], dot(symview(X, i, :), β)))
            plan = compile_measure_logdensity(model, y, senv; workload)
            @test StagedRunner(plan)(; n = 3, g = [1, 2, 1], X = rows, t = ts, y = ys, a = as, b = 0.2, β = bs) ≈
                  logdensityof(For(i -> f(as, 0.2, (1, 2, 1)[i], ts[i], dot(rows[i, :], bs)), 1:3), ys)
        end
        # A rewrite that forgets a loop is an error when the plan is made
        i = variable(:i)
        @test_throws ArgumentError compile_staged(a * i, StageEnv(eval_vars = [a, i]); definition = a * Sum(i, 1:3, i))
        @test_throws ArgumentError SC.Part(1, 1, a, i => 1:3)
    end

    @testset "results need the precision of the constants in the plan" begin
        @test iid_agrees(Normal, (big"0.1", big"1.1"), [0.3, 0.4]; rtol = 1e-60)
    end

    @testset "what isn't understood stays as it is" begin
        p = variable(:p)
        for m in (For(i -> Normal(i, 1.0), 3), For((i, j) -> Normal(i, j), 2, 2), For(i -> Normal(i, 1.0), Base.OneTo(3)))
            @test expand_logdensity(tosym(m), p) == LogDensity(m, p)
        end
        # A nonlinear mean still requires the original kernel.
        nonlinear = Joint(Normal(1.0, 2.0), @λ x -> Normal(x^2, 1.5))
        @test simplify(marginal(nonlinear, 2)) isa SymBind
        @test logdensityof(materialize(simplify(condition_measure(nonlinear, 2, 0.2))), 0.8) ≈
              logdensityof(Normal(1.0, 2.0), 0.8) + logdensityof(Normal(0.8^2, 1.5), 0.2)
    end

    @testset "A fixed slope scales the prior variance by its square" begin
        scaled = Joint(Normal(1.0, 2.0), @λ x -> Normal(2 * x, 1.5))
        @test simplify(marginal(scaled, 2)) == tosym(Normal(2.0, sqrt(4.0^2 + 1.5^2)))
        @test logdensityof(materialize(simplify(condition_measure(scaled, 2, 0.2))), 0.8) ≈
              logdensityof(Normal(1.0, 2.0), 0.8) + logdensityof(Normal(1.6, 1.5), 0.2)
    end

    @testset "two variables cannot share a name" begin
        a, b = variable(:a), variable(:a)
        @test_throws ArgumentError StagedRunner(compile_staged(a + b, StageEnv(eval_vars = [a, b])))
    end
end

@testset "Simplification keeps mass and support" begin
    indexed = IndexedProduct(1:3, @λ i -> Scale(2.0, Normal(i, 1.0)))
    listed = Product(Any[Scale(2.0, Normal(i, 1.0)) for i in 1:3])
    @test materialize(simplify(Mass(marginal(indexed, 2)))) == materialize(simplify(Mass(marginal(listed, 2)))) == 8
    @test_throws BoundsError simplify(marginal(IndexedProduct(1:3, @λ i -> Normal(i, 1.0)), 7))

    @test simplify(normalize_measure(LogWeight(-Inf, Normal()))) != tosym(Normal())
    @test simplify(normalize_measure(LogWeight(0.5, Normal()))) == tosym(Normal())

    @test is_probability(Normalize(Lebesgue())) !== true
    @test is_probability(Gamma(k = -1.0, λ = 1.0)) !== true
    @test is_probability(Product(Scale(2.0, Normal()), Scale(0.5, Normal()))) !== false
    @test is_probability(Product(Scale(2.0, Normal()), Normal())) === false
    @test logdensityof(materialize(ZeroMeasure()), 0.3) == -Inf
end

@testset "Products retain their dimensions and their arguments" begin
    n, m, a, b, y = map(variable, (:n, :m, :a, :b, :y))
    data = [0.3, 0.2, 0.7]
    paired = For((i, j) -> Normal(a, 1.0), 1:3, 2:4)
    @test simplify(paired) == Power(Normal(a, 1.0), 3)
    @test materialize(simplify(Mass(IndexedProduct((1:3, 2:4), @λ (i, j) -> Scale(2.0, Normal()))))) == 8
    pairs = IndexedProduct((1:3, 2:4), @λ (i, j) -> Normal(i + j, 1.0))
    @test logdensityof(materialize(pairs), data) ≈ sum(i -> logdensityof(Normal(2i + 1, 1.0), data[i]), 1:3)
    @test materialize(simplify(marginal(pairs, 2))) == Normal(5, 1.0)
    for I in (CartesianIndices((2, 3)), reshape(1:6, 2, 3))
        iid = IndexedProduct(I, @λ i -> Normal(a, 1.0))
        @test simplify(iid) == Power(Normal(a, 1.0), (2, 3))
        @test size(materialize(simplify(iid); a = 0.0)) == size(I)
    end
    @test size(materialize(Normal()^(n, m); n = 2, m = 3)) == (2, 3)
    @test size(materialize(Normal()^(2, m); m = 3)) == (2, 3)

    # For(f, n) for a count or an array, and For(f, n, m) for a grid
    senv = StageEnv(conditioned = [n, y], eval_vars = [a])
    plan = compile_measure_logdensity(For(i -> Normal(a * i, 1.0), n), y, senv)
    for inds in (3, [0.1, 0.3, 0.5])
        @test StagedRunner(plan)(; n = inds, y = data, a = 0.2) ≈
              logdensityof(For(i -> Normal(0.2 * i, 1.0), inds), data)
    end
    grid = For((i, j) -> Normal(a + i + j, 1.0), n, m)
    @test staged_logdensity(grid, y, StageEnv(conditioned = [n, m, y], eval_vars = [a]); n = 2, m = 3, a = 0.2, y = zeros(2, 3)) ≈
          logdensityof(For((i, j) -> Normal(0.2 + i + j, 1.0), 2, 3), zeros(2, 3))

    # Literal vectors are single arguments, including when their length is one.
    for xs in ([5.0], [1.0, 2.0, 3.0])
        @test materialize(simplify(pushfwd(@λ(x -> 2 * x), Dirac(xs)))) == Dirac(2 * xs)
        joint = Joint(Normal(), @λ x -> Normal(x, 1.0)^length(xs))
        posterior = materialize(simplify(condition_measure(joint, 2, xs)))
        @test logdensityof(posterior, 0.7) ≈ logdensityof(Normal(), 0.7) + logdensityof(Normal(0.7, 1.0)^length(xs), xs)
    end
    nested = IndexedProduct([[1, 2], [3, 4]], @λ v -> Scale(v[1], Normal()))
    @test materialize(simplify(Mass(nested))) == 3
    @test_throws ArgumentError materialize(Normal(a, 1.0); a = 0.1, zz = 2)

    # The reduction of a repeated constant needn't read the data at evaluation.
    uniform = compile_measure_logdensity(Uniform(a, b)^n, y, StageEnv(conditioned = [n, y], eval_vars = [a, b]))
    @test !any(s -> s.stage == STAGE_EVAL, uniform.schedules)
    @test StagedRunner(uniform)(n = 3, y = data, a = 0.0, b = 2.0) ≈ -3 * log(2)
    @test expand_logdensity(Power(StudentT(3.0, a, b), n), y) == LogDensity(Power(StudentT(3.0, a, b), n), y)
end

@testset "A simplified measure can be made with its parameters" begin
    a = variable(:a)
    for (model, x) in (
        (s -> Normal(σ = exp(s)), 0.2),
        (s -> HalfNormal(σ = exp(s)), 0.2),
        (s -> Normal(s, exp(s)), 0.2),
        (s -> Normal(s, inv(sqrt(s))), 0.2),
        (s -> Normal(s, 1 / sqrt(s)), 0.2),
        (s -> Bernoulli(1 / (1 + exp(-s))), 1),
        (s -> Binomial(5, 1 / (1 + exp(-s))), 1),
        (s -> Poisson(exp(s)), 1),
        (s -> Exponential(λ = exp(s)), 0.2),
        (s -> Exponential(β = exp(s)), 0.2),
    )
        @test logdensityof(materialize(simplify(model(a)); a = 0.7), x) ≈ logdensityof(model(0.7), x)
    end
    for expr in (a * 1.0, a + 0.0, a / 1)
        @test materialize(simplify(-expr); a = UInt8(3)) == -3.0
    end
    @test materialize(clamp(sin(a[end]), 0.0, 1.0); a = [1.0]) == sin(1.0)
    @test materialize(mod1(a, 2); a = 3) == 1
    @test materialize(zero(a) + tanh(a); a = 0.5) == tanh(0.5)
    @test logdensityof(materialize(weightedmeasure(a, Normal()); a = 0.5), 0.4) ≈ 0.5 + logdensityof(Normal(), 0.4)
    @test logdensityof(materialize(a * Normal(); a = 0.5), 0.4) ≈ log(0.5) + logdensityof(Normal(), 0.4)
end

@testset "Conditioning and dependent steps" begin
    joint = Joint(Beta(2.0, 2.0), @λ p -> Binomial(5, p))
    symbolic_prior = Joint(Beta(variable(:α), 2.0), @λ p -> Binomial(5, p))
    for k in (6, -1, 2.5)
        @test simplify(normalize_measure(condition_measure(joint, 2, k))) isa Normalize
        @test simplify(normalize_measure(condition_measure(symbolic_prior, 2, k))) isa Normalize
    end
    @test materialize(simplify(normalize_measure(condition_measure(joint, 2, 2)))) == Beta(4.0, 5.0)
    @test simplify(marginal(Joint(Normal(), @λ x -> Normal(x, 1 + x^2)), 2)) isa SymBind
    chain = Scan(Exponential(1.0), @λ((t, x) -> Exponential(sqrt(x) * t)), 2:3)
    @test logdensityof(materialize(chain), [-1.0, 1.0, 1.0]) == -Inf
end

@testset "Conditioning keeps the observation reference" begin
    pair = NamedProduct((a = Normal(), b = Normal()))
    conditioned = simplify(condition_measure(pair, :b, 0.0, Normal()))
    @test materialize(simplify(Mass(conditioned))) == 1
    @test logdensityof(materialize(conditioned), (a = 0.0,)) ≈ logdensityof(Normal(), 0.0)
    joint = Joint(Normal(), @λ a -> Normal(a, 1.0))
    named = Joint(NamedProduct((a = Normal(),)), @λ(x -> NamedProduct((b = Normal(symfield(x, :a), 1.0),))), :merge)
    for y in (0.0, 1.5)
        for (model, target, point) in ((joint, 2, 0.4), (named, :b, (a = 0.4,)))
            conditioned = simplify(condition_measure(model, target, y, Normal()))
            @test logdensityof(materialize(conditioned), point) ≈
                  logdensityof(Normal(), 0.4) + logdensity_rel(Normal(0.4, 1.0), Normal(), y)
        end
    end
    for (d, y) in ((Dirac(1), 0), (Exponential(1.0)^2, [-1.0, 3.0]), (Scale(0.0, Normal()), 0.0))
        impossible = condition_measure(NamedProduct((a = Normal(), b = d)), :b, y)
        @test simplify(normalize_measure(impossible)) isa Normalize
    end
end

@testset "Relative densities keep the support of a weighted atom" begin
    w = variable(:w)
    atom = DiracTerm(0.0)
    for (a, zero_weight, positive_weight) in (
        (Scale(w, atom), 0.0, 0.5), (Weight(w, atom), 0.0, 0.5), (LogWeight(w, atom), -Inf, -1000.0),
    )
        # Even a log weight of -1000 still gives the atom positive mass.
        for (μ, ν, at_zero, at_positive) in (
            (a, Normal(), -Inf, Inf), (Normal(), a, Inf, -Inf), (a, a, NaN, 0.0),
        )
            q = LogDensityRel(μ, ν, 0.0)
            for f in (simplify, densityplan)
                t = f(q)
                @test isequal(materialize(t, Dict(w => zero_weight)), at_zero)
                @test materialize(t, Dict(w => positive_weight)) == at_positive
                @test isequal(materialize(f(substitute(q, w => zero_weight))), at_zero)
            end
        end
    end
end

@testset "Densities on the same space" begin
    a, b, x = map(variable, (:a, :b, :x))
    q = LogDensityRel(Normal(a, 1.0), Normal(b, 1.0), x)
    runner = StagedRunner(compile_staged(expand_logdensity(q); definition = q))
    for y in (1e12, 1e16, -1e18)
        @test runner(; a = 1.0, b = 0.0, x = y) == logdensity_rel(Normal(1.0, 1.0), Normal(0.0, 1.0), y)
    end
    @test reference_relation(Normal(), Normal()^1) == REL_UNKNOWN
    @test reference_relation(Normal(), Product(Normal())) == REL_UNKNOWN
    @test reference_relation(Normal()^2, Product(Normal(), Normal())) == REL_UNKNOWN
    @test reference_relation(Normal()^2, Normal(1.0, 2.0)^2) == REL_EQUIVALENT
end

@testset "Functions supplied as weights and restrictions" begin
    x = variable(:x)
    for m in (Weight(t -> t^2, Normal()), LogWeight(t -> -t^2, Normal()), RestrictTerm(t -> t > 1, Normal()))
        @test simplify(normalize_measure(m)) isa Normalize
        f = StagedRunner(compile_measure_logdensity(m, x))
        for point in (0.5, 2.0)
            @test f(; x = point) ≈ logdensityof(materialize(m), point)
        end
    end
    a = variable(:a)
    tilted = LogWeight(t -> -a * t^2, Normal())
    @test staged_logdensity(tilted, x, StageEnv(); a = 3.0, x = 2.0) ≈ logdensityof(Normal(), 2.0) - 12
    for family in (HalfNormal, HalfCauchy, HalfLogistic, HalfLaplace)
        @test logdensityof(materialize(family(σ = exp(a)); a = 0.0), 0.5) ≈ logdensityof(family(σ = 1.0), 0.5)
    end
end

@testset "Compiled results keep their shape" begin
    x = variable(:x)
    for term in (
        AllTrue(1:2, @λ i -> symgt(x[i], 0)), TupleTerm([x[1], x[2]]), Tabulate(1:2, @λ i -> x[i]),
        WelfordSummary(1:2, @λ i -> x[i]), Sum(1:2, @λ i -> x[i]),
    )
        for optimize in (true, false)
            f = StagedRunner(compile_staged(term; optimize))
            @test isequal(f(x = [1, 2]), materialize(term; x = [1, 2]))
        end
    end
end

@testset "For accepts one collection of tuples or an iterator" begin
    a, y = variable(:a), variable(:y)
    for domain in ((1.0, 2.0), (1.0,), (i + 1.0 for i in 1:2), zip([1.0, 2.0], [4.0, 5.0]))
        value(i) = domain isa Base.Iterators.Zip ? i[1] : i
        model(μ) = For(i -> Normal(μ + value(i), 1.0), domain)
        data = zeros(length(domain))
        expected = logdensityof(model(1.0), data)
        @test logdensityof(materialize(model(a); a = 1.0), data) ≈ expected
        for optimize in (true, false)
            plan = compile_measure_logdensity(model(a), y, StageEnv(conditioned = [y], eval_vars = [a]); optimize)
            @test StagedRunner(plan)(; y = data, a = 1.0) ≈ expected
        end
    end
end

@testset "QR roundoff can be large relative to the noise" begin
    n, x, y, b, s = map(variable, (:n, :x, :y, :b, :s))
    stages = StageEnv(model_args = [n, x], conditioned = [y], eval_vars = [b, s])
    model = For(i -> Normal(b * x[i], s), 1:n)
    for workload in (Workload(prefer_qr = true), Workload(memory_budget = 1000))
        plan = compile_measure_logdensity(model, y, stages; workload)
        for (offset, scale) in ((1e18, 1.0), (1e12, 1e-6), (1e8, 1e-10))
            xs = offset .+ (1:100)
            ys = 2 .* xs
            bound = bind_stages!(StagedRunner(plan); n = 100, x = xs, y = ys)
            @test bound(; b = 2.0, s = scale) ≈ logdensityof(For(i -> Normal(2 * xs[i], scale), 1:100), ys)
        end
    end
end

@testset "Derivatives with respect to nearly dependent regression columns" begin
    n, X, y, β, s = map(variable, (:n, :X, :y, :β, :s))
    stages = StageEnv(model_args = [n, X], conditioned = [y], eval_vars = [β, s])
    model = For(i -> Normal(dot(symview(X, i, :), β), s), 1:n)
    b, σ = [-10.0, -10.0], 0.05000000000000001
    direct(t, z, θ) = logdensityof(For(i -> Normal(θ[1] + θ[2] * t[i], σ), eachindex(t)), z)

    # Exercise both a stored factorization and the reduction a few rows at a time.
    for prefer_qr in (true, false)
        plan = compile_measure_logdensity(model, y, stages; workload = Workload(; prefer_qr))
        runner = StagedRunner(plan)
        bind(t, z) = bind_stages!(runner; n = length(t), X = hcat(ones(length(t)), t), y = z)
        for (xs, ys) in (
            ([-10.0, -10.0], [-10.0, -9.988899230957031]),
            (fill(-10.0, 3), [-10.0, 10.0, -10.0]),
            ([0.0, eps(10.0), 2 * eps(10.0)], [-10.0, 10.0, -10.0]),
        )
            bound = bind(xs, ys)
            @test has_summaries(bound)
            @test !has_summaries(bind(ForwardDiff.Dual.(xs, 1.0), ys))
            @test ForwardDiff.gradient(t -> bind(t, ys)(; β = b, s = σ), xs) ≈
                  ForwardDiff.gradient(t -> direct(t, ys, b), xs) rtol = 1e-9
            @test ForwardDiff.gradient(z -> bind(xs, z)(; β = b, s = σ), ys) ≈
                  ForwardDiff.gradient(z -> direct(xs, z, b), ys)
            @test ForwardDiff.gradient(θ -> bound(; β = θ, s = σ), b) ≈
                  ForwardDiff.gradient(θ -> direct(xs, ys, θ), b)
        end
    end
end

@testset "An outer loop index is not a conditioned input" begin
    n, m, X, Y, a, b, i, j = map(variable, (:n, :m, :X, :Y, :a, :b, :i, :j))
    stages = StageEnv(eval_vars = [a, b], default_stage = STAGE_CONDITION)
    expr = Sum(1:m, Lambda(j, Sum(1:n, Lambda(i, (Y[i, j] - a - b * X[i, j])^2))))
    runner = StagedRunner(compile_staged(expr, stages))
    xs = fill(-10.0, 3, 2)
    ys = [-10.0 -10.0; 10.0 10.0; -10.0 -10.0]
    staged(t) = runner(; n = 3, m = 2, X = t, Y = ys, a = -10.0, b = -10.0)
    @test ForwardDiff.gradient(staged, xs) ≈ 20 .* (ys .+ 10 .+ 10 .* xs)
end

@testset "Rebinding notices changes in a captured predictor" begin
    a, b, y = map(variable, (:a, :b, :y))
    xs = [1.0, 2.0, 3.0]
    model = For(i -> Normal(a + b * xs[i], 1.0), 1:3)
    stages = StageEnv(conditioned = [y], eval_vars = [a, b])
    runner = StagedRunner(compile_measure_logdensity(model, y, stages))
    ys = zeros(3)
    for t in (1.0, 100.0)
        xs[1] = t
        @test runner(; y = ys, a = 1.0, b = 1.0) ≈ logdensityof(For(i -> Normal(1 + xs[i], 1.0), 1:3), ys)
    end
end

@testset "Composite relative densities retain tail precision" begin
    a, b, x = map(variable, (:a, :b, :x))
    for (product, y) in (
        (d -> d^2, [1e16, 1e16]), (d -> Product(d, d), (1e16, 1e16)),
        (d -> Scale(2.0, d), 1e16), (d -> NamedProduct((c = d,)), (c = 1e16,)),
    )
        q = LogDensityRel(product(Normal(a, 1.0)), product(Normal(b, 1.0)), x)
        r = StagedRunner(compile_staged(expand_logdensity(q); definition = q))
        @test r(; a = 1.0, b = 0.0, x = y) ≈ materialize(q; a = 1.0, b = 0.0, x = y)
    end
end

@testset "Equal arrays can change independently within and across plans" begin
    a, b, y = map(variable, (:a, :b, :y))
    stages = StageEnv(conditioned = [y], eval_vars = [a, b])
    for optimize in (true, false)
        xs = [1.0, 2.0, 3.0]
        zs = copy(xs)
        ids = [3.0, 2.0, 1.0]
        opaque(data) = For(i -> Normal(data[i], 1.0), 1:3)
        paired(data, α, β) = For((u, v) -> Normal(α * u + β * v, 1.0), data, ids)
        one_input(data, α, β) = For(i -> Normal(α + β * data[i], 1.0), 1:3)
        both(α, β) = For(i -> Normal(α * xs[i] + β * zs[i], 1.0), 1:3)
        compile(m) = StagedRunner(compile_measure_logdensity(m, y, stages; optimize))
        rx, rz, rxz = compile(one_input(xs, a, b)), compile(one_input(zs, a, b)), compile(both(a, b))
        closures = map(t -> compile(opaque(t)), (xs, zs))
        pairs = map(t -> compile(paired(t, a, b)), (xs, zs))
        ys = zeros(3)
        for (xs1, zs1) in ((1.0, 1.0), (1.0, 10.0), (4.0, 10.0))
            xs[1], zs[1] = xs1, zs1
            @test rx(y = ys, a = 1.0, b = 2.0) ≈ logdensityof(one_input(xs, 1.0, 2.0), ys)
            @test rz(y = ys, a = 1.0, b = 2.0) ≈ logdensityof(one_input(zs, 1.0, 2.0), ys)
            @test rxz(y = ys, a = 1.0, b = 2.0) ≈ logdensityof(both(1.0, 2.0), ys)
            for (t, f, g) in zip((xs, zs), closures, pairs)
                @test f(y = ys) ≈ logdensityof(opaque(t), ys)
                @test g(y = ys, a = 1.0, b = 2.0) ≈ logdensityof(paired(t, 1.0, 2.0), ys)
            end
        end
    end
end

@testset "A merged joint needs disjoint field names" begin
    base = NamedProduct((a = Normal(0.0, 1.0),))
    repeat_a = @λ x -> NamedProduct((a = Normal(10.0, 1.0),))
    @test_throws ArgumentError Joint(base, repeat_a, :merge)
    @test_throws ArgumentError Joint(Scale(2.0, base), repeat_a, :merge)
    @test_throws ArgumentError Joint(base, @λ(x -> NamedProduct((b = Normal(), a = Normal()))), :merge)
    @test_throws ArgumentError Joint(base, @λ(x -> NamedProduct((a = Normal(symfield(x, :a), 1.0),))), :merge)
    @test Joint(base, repeat_a, :tuple) isa Joint

    joint = Joint(base, @λ(x -> NamedProduct((b = Normal(10.0, 1.0),))), :merge)
    @test materialize(simplify(marginal(joint, :a))) == Normal(0.0, 1.0)
    @test_throws ArgumentError Joint(joint, repeat_a, :merge)

    # When the names depend on data, simplifying would assume the original
    # fields are all still present in the result.
    unknown = variable(:unknown)
    before = Joint(unknown, repeat_a, :merge)
    after = Joint(base, @λ(x -> unknown), :merge)
    @test simplify(marginal(after, :a)) isa Marginal
    @test simplify(condition_measure(before, :a, 0.0)) isa Conditioned
    @test simplify(Disintegrate(before, :a)) isa Disintegrate
end

@testset "Merged joints preserve fields through normalization and superposition" begin
    A(μ) = NamedProduct((a = Normal(μ, 1.0),))
    kernel = @λ x -> NamedProduct((b = Normal(symfield(x, :a), 1.0),))
    mixture = Superpose(Scale(0.3, A(-1.0)), Scale(0.7, A(1.0)))
    joint = Joint(mixture, kernel, :merge)
    posterior = materialize(simplify(condition_measure(joint, :b, 0.5)))
    for a in (-1.0, 0.0, 1.0)
        @test logdensityof(posterior, (; a)) ≈ logdensityof(materialize(joint), (; a, b = 0.5))
    end

    # The restricted prior has unknown mass, but its likelihood is still known.
    prior = Normalize(RestrictTerm(x -> x.a > 0, A(0.0)))
    conditioned = simplify(condition_measure(Joint(prior, kernel, :merge), :b, 0.5))
    @test materialize(conditioned) isa MeasureBase.AbstractMeasure
    @test conditioned.base == prior
    @test materialize(conditioned.logpotential)((a = 1.0,)) ≈ logdensityof(Normal(1.0, 1.0), 0.5)

    for base in (mixture, prior)
        @test_throws ArgumentError Joint(base, @λ(x -> A(2.0)), :merge)
    end
    for other in (NamedProduct((c = Normal(),)), variable(:unknown))
        uncertain = Joint(Superpose(A(0.0), other), kernel, :merge)
        @test simplify(condition_measure(uncertain, :b, 0.5)) isa Conditioned
    end
end

@testset "Relative densities of merged joints use each factor's fields" begin
    a = NamedProduct((a = Normal(),))
    by_length = Joint(a, @λ(x -> NamedProduct((b = Normal(length(x), 1.0),))), :merge)
    independent = Joint(a, @λ(x -> NamedProduct((b = Normal(),))), :merge)
    q = LogDensityRel(by_length, independent, (a = 2.0, b = 3.0))
    @test materialize(q) ≈ 2.5
    @test materialize(simplify(q)) ≈ 2.5

    # The same three fields can be grouped as (a, bc) or (ab, c).
    c = @λ x -> NamedProduct((c = Normal(),))
    reference = Joint(NamedProduct((a = Normal(), b = Normal())), c, :merge)
    ab = Joint(a, @λ(x -> NamedProduct((b = Normal(symfield(x, :a), 1.0),))), :merge)
    bc = @λ x -> NamedProduct((b = Normal(symfield(x, :a), 1.0), c = Normal()))
    for target in (Joint(a, bc, :merge), Joint(ab, c, :merge))
        q = LogDensityRel(target, reference, (a = 0.4, b = 1.2, c = 0.3))
        @test materialize(q) ≈ 0.4
        @test materialize(simplify(q)) ≈ 0.4
    end
end

@testset "Only xlogy and xlog1py assign zero to the boundary product" begin
    i, u, x, a, b = map(variable, (:i, :u, :x, :a, :b))
    stages = StageEnv(conditioned = [u, x], eval_vars = [a, b])
    isdata(v) = v in (u, x)
    for (g, boundary) in ((log, 0.0), (log1p, -1.0)), op in (xlogy, xlog1py)
        # The first argument still contains an ordinary 0 * (-Inf) after
        # the parameter a has been factored out of the loop.
        body = op(a * u[i] * g(x[i]), b)
        expr = Sum(i, 1:2, body)
        separated = SC.separate_sum(1:2, i, body, isdata)
        data = (u = [0.0, 1.0], x = [boundary, 2.0], a = 1.0, b = 2.0)
        @test isnan(eval_scalar(expr; data...))
        @test isnan(eval_scalar(separated; data...))
        @test isnan(run_staged(expr, stages; data...))
    end

    for (op, boundary) in ((xlogy, 0.0), (xlog1py, -1.0))
        body = op(a * u[i], x[i])
        separated = SC.separate_sum(1:2, i, body, isdata)
        data = (u = [0.0, 1.0], x = [boundary, 2.0], a = 1.0)
        @test eval_scalar(separated; data...) ≈ op(1.0, 2.0)
        @test run_staged(Sum(i, 1:2, body), stages; data...) ≈ op(1.0, 2.0)
    end
end

end # module
