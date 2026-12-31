# `StagedRunner` / `bind_stages!`: rebinding a compiled plan to changed data must be
# correct (never a stale summary) and cheap (preparation is a few passes over the data).

using Test
using Random
using MeasureTheory
using MeasureTheory.Symbolic
using ForwardDiff

# Counts element reads, so the number of passes over the data can be tested directly.
struct ReadCounter <: AbstractVector{Float64}
    data::Vector{Float64}
    reads::Base.RefValue{Int}
end
ReadCounter(data) = ReadCounter(data, Ref(0))
Base.size(a::ReadCounter) = size(a.data)
Base.getindex(a::ReadCounter, i::Int) = (a.reads[] += 1; a.data[i])

mutable struct Observations
    y::Vector{Float64}
end

@testset "StagedRunner rebinding" begin
    iid_normal_plan() = begin
        n, y, μ, σ = variable(:n), variable(:y), variable(:μ), variable(:σ)
        senv = StageEnv(model_args = [n], conditioned = [y], eval_vars = [μ, σ])
        compile_measure_logdensity(Normal(μ, σ)^n, y, senv)
    end

    @testset "an in-place edit of any single element of a large array is noticed" begin
        # `Base.hash(::AbstractArray)` only samples the elements of large arrays, so it
        # cannot serve as a content fingerprint.
        N = 50_000
        y = randn(MersenneTwister(1), N)
        runner = StagedRunner(iid_normal_plan())
        bind_stages!(runner; n = N, y)
        missed = Int[]
        for i in round.(Int, range(1, N; length = 25))
            y[i] += 100.0
            rebound = bind_stages!(runner; n = N, y)
            fresh = bind_stages!(StagedRunner(runner.plan); n = N, y)
            rebound(; μ = 0.2, σ = 1.3) ≈ fresh(; μ = 0.2, σ = 1.3) || push!(missed, i)
        end
        @test missed == Int[]
    end

    @testset "an in-place edit inside a nested container is noticed: $label" for (label, wrap, path) in [
        ("Tuple", y -> (y,), d -> GetIndex(d, Any[1])),
        ("NamedTuple", y -> (; y), d -> GetField(d, :y)),
        ("Vector of Vectors", y -> [y], d -> GetIndex(d, Any[1])),
        ("mutable struct", Observations, d -> GetField(d, :y)),
    ]
        N = 50_000
        d, μ, i = variable(:d), variable(:μ), variable(:i)
        senv = StageEnv(conditioned = [d], eval_vars = [μ])
        plan = compile_staged(μ * Sum(1:N, Lambda(i, GetIndex(path(d), Any[i]))), senv)
        # Not constant: sampling happens to find the odd one out in constant data.
        y = randn(MersenneTwister(1), N)
        data = wrap(y)
        runner = StagedRunner(plan)
        @test bind_stages!(runner; d = data)(; μ = 1.0) ≈ sum(y)
        y[2084] += 100.0
        @test bind_stages!(runner; d = data)(; μ = 1.0) ≈ sum(y)
    end

    sum_plan(N) = begin
        d, μ, i = variable(:d), variable(:μ), variable(:i)
        senv = StageEnv(conditioned = [d], eval_vars = [μ])
        compile_staged(μ * Sum(1:N, Lambda(i, GetIndex(d, Any[i]))), senv)
    end

    @testset "every element counts, whatever the length: $T" for T in (Float64, Int64, Float32)
        for N in 1:9, i in 1:N
            y = T.(1:N)
            runner = StagedRunner(sum_plan(N))
            bind_stages!(runner; d = y)
            y[i] += 100
            @test bind_stages!(runner; d = y)(; μ = 1.0) ≈ sum(y)
        end
    end

    @testset "unchanged data is not summarized again: $(typeof(data))" for data in (
        randn(MersenneTwister(1), 50_000), Float32[1, 2, 3], 1:50_000, (1.0, 2.0, 3.0), [big"1.0", big"2.0"],
    )
        runner = StagedRunner(sum_plan(length(data)))
        for _ in 1:3
            @test bind_stages!(runner; d = data)(; μ = 1.0) ≈ sum(data)
        end
        @test runner.computations[end] == 1
    end

    @testset "a summary may be used before the point where it was hoisted" begin
        d, μ, σ, i = variable(:d), variable(:μ), variable(:σ), variable(:i)
        senv = StageEnv(conditioned = [d], eval_vars = [μ, σ])
        total = Sum(1:3, Lambda(i, GetIndex(d, Any[i])))
        plan = compile_staged(μ * SymCall(sin, Any[total]) + σ * total, senv)
        bound = bind_stages!(StagedRunner(plan); d = [1.0, 2.0, 3.0])
        @test bound(; μ = 2.0, σ = 3.0) ≈ 2 * sin(6.0) + 3 * 6.0
    end

    @testset "a summary with no Julia `Expr` form is still computed" begin
        # A `Lambda` passed as a value cannot be emitted, so this stage is interpreted.
        d, μ, z = variable(:d), variable(:μ), variable(:z)
        senv = StageEnv(conditioned = [d], eval_vars = [μ])
        plan = compile_staged(μ * SymCall(mapreduce, Any[Lambda(z, z^2), +, d]), senv)
        runner = StagedRunner(plan)
        @test bind_stages!(runner; d = [1.0, 2.0, 3.0])(; μ = 2.0) ≈ 28.0
        @test bind_stages!(runner; d = [1.0, 2.0, 4.0])(; μ = 2.0) ≈ 42.0
    end

    regression_plan() = begin
        n, x, y = variable(:n), variable(:x), variable(:y)
        α, β, σ = variable(:α), variable(:β), variable(:σ)
        senv = StageEnv(model_args = [n, x], conditioned = [y], eval_vars = [α, β, σ])
        compile_measure_logdensity(IndexedProduct(1:n, @λ i -> Normal(α + β * x[i], σ)), y, senv)
    end

    # The same data for a new runner, which can't have anything from before
    fresh(runner; data...) = bind_stages!(StagedRunner(runner.plan); data...)
    θ = (; α = 0.1, β = 0.2, σ = 1.0)

    @testset "summaries of the response are not used for other model arguments" begin
        runner = StagedRunner(regression_plan())
        x1, x2, y = [1.0, 2.0, 3.0], [5.0, 2.0, -1.0], [1.0, 2.0, 3.0]
        for x in (x1, x2, x1)
            @test bind_stages!(runner; n = 3, x, y)(; θ...) == fresh(runner; n = 3, x, y)(; θ...)
        end
    end

    @testset "a bind that fails leaves nothing behind" begin
        runner = StagedRunner(regression_plan())
        x1, x2, y = [1.0, 2.0, 3.0], [5.0, 2.0, -1.0], [1.0, 2.0, 3.0]
        bind_stages!(runner; n = 3, x = x1, y)
        # The second time, everything but the error could come from a cache
        for _ in 1:2
            @test_throws ArgumentError bind_stages!(runner; n = 3, x = x2, y = y[1:2])
        end
        @test bind_stages!(runner; n = 3, x = x2, y)(; θ...) == fresh(runner; n = 3, x = x2, y)(; θ...)
        for _ in 1:2
            @test_throws ArgumentError bind_stages!(runner; n = 2, x = x1, y)
        end
        @test bind_stages!(runner; n = 3, x = x1, y)(; θ...) == fresh(runner; n = 3, x = x1, y)(; θ...)
    end

    @testset "derivatives with respect to the data: $name" for (name, wrap) in [
        ("Vector", identity), ("view", v -> view(v, :)), ("Tuple of a Vector", v -> (v,)),
    ]
        d, μ, i = variable(:d), variable(:μ), variable(:i)
        elements = name == "Tuple of a Vector" ? GetIndex(d, Any[1]) : d
        senv = StageEnv(conditioned = [d], eval_vars = [μ])
        runner = StagedRunner(compile_staged(μ * Sum(1:30, Lambda(i, GetIndex(elements, Any[i])^2)), senv))
        # More than one chunk, so the same values come with other partials
        gradient = ForwardDiff.gradient(v -> bind_stages!(runner; d = wrap(v))(; μ = 0.5), collect(1.0:30.0))
        @test gradient ≈ 1.0:30.0
    end

    @testset "the precision of a number counts: $(typeof(first(xs)))" for xs in [
        (1.0, 1.0f0), (big"1.0", BigFloat(1; precision = 64)), (1, 1.0), (true, 1), (0.0, -0.0),
    ]
        d, μ = variable(:d), variable(:μ)
        runner = StagedRunner(compile_staged(μ * d, StageEnv(conditioned = [d], eval_vars = [μ])))
        foreach(x -> bind_stages!(runner; d = x), xs)
        @test runner.computations[end] == length(xs)
    end

    @testset "tasks can share a runner" begin
        runner = StagedRunner(regression_plan())
        x = randn(MersenneTwister(1), 50)
        ys = [randn(MersenneTwister(seed), 50) for seed in 1:8]
        right = [fresh(runner; n = 50, x, y)(; θ...) for y in ys]
        results = Vector{Vector{Float64}}(undef, length(ys))
        Threads.@sync for (k, y) in enumerate(ys)
            Threads.@spawn results[k] = map(1:100) do _
                yield()
                bind_stages!(runner; n = 50, x, y)(; θ...)
            end
        end
        @test all(k -> all(==(right[k]), results[k]), eachindex(ys))
    end

    @testset "values are given to the variables of the model, once" begin
        plan = regression_plan()
        runner = StagedRunner(plan)
        named(name) = runner.variables[name]
        data = (; n = 3, x = [1.0, 2.0, 3.0], y = [1.0, 2.0, 3.0])
        by_variable = Dict{Variable,Any}(named(k) => v for (k, v) in pairs(data))
        bound = bind_stages!(runner, by_variable)
        @test bound(Dict(named(:α) => 0.1, named(:β) => 0.2); σ = 1.0) == bound(; θ...)
        @test runner(merge(by_variable, Dict(named(k) => v for (k, v) in pairs(θ)))) == bound(; θ...)

        other_y, other_α = variable(:y), variable(:α)
        @test_throws ArgumentError bind_stages!(runner, Dict(other_y => data.y); n = 3, data.x)
        @test_throws ArgumentError bind_stages!(runner, Dict(other_y => data.y); data...)
        @test_throws ArgumentError bind_stages!(runner, Dict(named(:y) => data.y); data...)
        @test_throws ArgumentError bound(Dict(other_α => 5.0); β = 0.2, σ = 1.0)
        @test_throws ArgumentError bound(Dict(other_α => 5.0); θ...)
        @test_throws ArgumentError bound(Dict(named(:α) => 0.1); θ...)
        @test_throws ArgumentError runner(Dict(other_α => 5.0); data..., θ...)
    end

    G = 12
    hierarchical_plan() = begin
        n, g, y, θ, σ = variable(:n), variable(:g), variable(:y), variable(:θ), variable(:σ)
        senv = StageEnv(
            model_args = [n, g], conditioned = [y], eval_vars = [θ, σ], dims = Dict{Variable,Any}(θ => G),
        )
        compile_measure_logdensity(IndexedProduct(1:n, @λ i -> Normal(θ[g[i]], σ)), y, senv)
    end
    preparation_cases(N) = (
        "iid Normal" => (iid_normal_plan(), (;)),
        "regression" => (regression_plan(), (; x = randn(MersenneTwister(2), N))),
        "hierarchical" => (hierarchical_plan(), (; g = rand(MersenneTwister(2), 1:G, N))),
    )

    @testset "preparation reads each datum a fixed number of times: $name" for (name, (plan, args)) in preparation_cases(1_000)
        # One read fingerprints the input, one checks its support, and one feeds the summary.
        # The first datum is read once more, to find the type of the summary.
        N = 1_000
        y = ReadCounter(randn(MersenneTwister(3), N))
        bind_stages!(StagedRunner(plan); n = N, y, args...)
        @test y.reads[] <= 3N + 1
    end

    @testset "preparation does not allocate per datum: $name" for (name, (plan, args)) in preparation_cases(20_000)
        N = 20_000
        ys = [randn(MersenneTwister(s), N) for s in 5:7]
        runner = StagedRunner(plan)
        foreach(y -> bind_stages!(runner; n = N, y, args...), ys[1:2])
        @test @allocated(bind_stages!(runner; n = N, y = ys[3], args...)) < N
    end

    @testset "a plan compiled on $k data points evaluates without a data loop" for k in 0:4
        # The plan can be rebound to any amount of data, so its first size is no reason to
        # keep a loop in `STAGE_EVAL`.
        n, x, y = variable(:n), variable(:x), variable(:y)
        α, β, σ = variable(:α), variable(:β), variable(:σ)
        senv = StageEnv(
            model_args = [n, x], conditioned = [y], eval_vars = [α, β, σ],
            dims = Dict{Variable,Any}(n => k, x => k, y => k),
        )
        m = IndexedProduct(1:n, @λ i -> Normal(α + β * x[i], σ))
        plan = compile_measure_logdensity(m, y, senv)
        @test count(s -> s.stage == STAGE_EVAL, plan.schedules) == 0
    end

    # Packages that build on a plan, such as Tilde, use these instead of the fields.
    @testset "accessors for plans, runners and bound functions" begin
        n, x, y = variable(:n), variable(:x), variable(:y)
        α, β, σ = variable(:α), variable(:β), variable(:σ)
        senv = StageEnv(model_args = [n, x], conditioned = [y], eval_vars = [β, σ, α])
        m = IndexedProduct(1:n, @λ i -> Normal(α + β * x[i], σ))
        plan = compile_measure_logdensity(m, y, senv)
        @test is_optimized(plan)
        @test !isempty(prepared_bindings(plan))
        names = parameter_names(plan)
        @test sort(collect(names)) == [:α, :β, :σ]

        xs, ys = [0.0, 1.0, 2.0, 3.0], [1.0, 3.0, 4.0, 7.0]
        runner = StagedRunner(plan)
        @test preparation_counts(runner) == [0, 0]
        ℓ = bind_stages!(runner; n = 4, x = xs, y = ys)
        @test preparation_counts(runner) == [1, 1]
        @test has_summaries(ℓ)
        @test !isempty(prepared_values(ℓ))
        @test all(p -> first(p) isa Variable, prepared_values(ℓ))
        θ = (α = 1.0, β = 2.0, σ = 1.0)
        direct = logdensityof(For(i -> Normal(θ.α + θ.β * xs[i], θ.σ), 1:4), ys)
        @test ℓ(; NamedTuple{names}(map(k -> θ[k], names))...) ≈ direct
        # Taking the parameters in the plan's order doesn't allocate
        ordered = NamedTuple{names}(map(k -> θ[k], names))
        evaluate(ℓ, p) = ℓ(; p...)
        evaluate(ℓ, ordered)
        @test @allocated(evaluate(ℓ, ordered)) == 0

        # New responses reuse the summaries of the predictors
        bind_stages!(runner; n = 4, x = xs, y = ys .+ 1)
        @test preparation_counts(runner) == [1, 2]

        # Data outside the support: the definition is evaluated, and there are no summaries
        ℓ_out = bind_stages!(runner; n = 4, x = xs, y = [1.0, Inf, 4.0, 7.0])
        @test !has_summaries(ℓ_out)
        @test isempty(prepared_values(ℓ_out))
        @test ℓ_out(; θ...) == -Inf

        unoptimized = compile_measure_logdensity(m, y, senv; optimize = false)
        @test !is_optimized(unoptimized)
        @test !has_summaries(bind_stages!(StagedRunner(unoptimized); n = 4, x = xs, y = ys))
        @test sort(collect(parameter_names(unoptimized))) == [:α, :β, :σ]
    end
end
