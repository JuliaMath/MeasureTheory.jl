# Hand-picked cases where a rewrite once changed a result. The laws they are instances of
# are tested on random input in `properties/`.

module StagedSoundness

using Test
using ForwardDiff
using LinearAlgebra
using MeasureBase: MeasureBase, ▷, ⋄
using MeasureTheory
using MeasureTheory.Symbolic

const SC = MeasureTheory.SymbolicCodegen

"The value of `f()`, or the type of the exception it throws"
outcome(f) = try
    f()
catch e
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

    @testset "what isn't understood stays as it is" begin
        p = variable(:p)
        for m in (For(i -> Normal(i, 1.0), 3), For((i, j) -> Normal(i, j), 2, 2), For(i -> Normal(i, 1.0), Base.OneTo(3)))
            @test expand_logdensity(tosym(m), p) == LogDensity(m, p)
        end
        # The mean is not `x` plus a constant, so this is not one of the known conjugate pairs
        scaled = Joint(Normal(1.0, 2.0), @λ x -> Normal(2 * x, 1.5))
        @test simplify(marginal(scaled, 2)) isa SymBind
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

end # module
