module PartialReductions

using Test, ForwardDiff, Random
using LinearAlgebra: dot
using MeasureTheory, MeasureTheory.Symbolic
using MeasureTheory.StatsFuns: normlogccdf
import MeasureTheory.SymbolicCodegen as SC

struct Tracked{T} <: AbstractVector{T}
    data::Vector{T}
    reads::Base.RefValue{Int}
end
Tracked(data) = Tracked(data, Ref(0))
Base.size(v::Tracked) = size(v.data)
Base.getindex(v::Tracked, i::Int) = (v.reads[] += 1; v.data[i])
reset!(vs...) = foreach(v -> v.reads[] = 0, vs)

@testset "Negative multipliers remain outside the squared norm" begin
    y, μ, i = variable.((:y, :μ, :i))
    for factor in (-0.5, -2.0, 0.0, 0.5)
        body = factor * abs2(y[i] - μ)
        summary = SC.square_sum(1:3, i, body, ==(y); store_factorization = false)
        @test summary !== nothing
        @test eval_scalar(summary; y = [1., -1., 3.], μ = 1.) ≈ factor * 8
    end
end

@testset "Group intercepts with varying covariates" begin
    a, b, g, z, y, n = variable.((:a, :b, :g, :z, :y, :n))
    env = StageEnv(model_args = [n, g, z], conditioned = [y], eval_vars = [a, b], dims = Dict(a => 4))
    m = IndexedProduct(1:n, @λ i -> Normal(a[g[i]] + b * z[i], 1.0))
    plan = compile_measure_logdensity(m, y, env)
    runner = StagedRunner(plan)
    rng = Xoshiro(175)
    for N in (10_000, 5, 0)
        groups = Tracked(N == 5 ? [1, 3, 3, 4, 3] : rand(rng, 1:4, N))
        values = Tracked(randn(rng, N))
        obs = Tracked(randn(rng, N))
        bound = bind_stages!(runner; n = N, g = groups, z = values, y = obs)
        N > 0 && @test has_summaries(bound)
        pars = [-0.2, 0.1, 0.6, 0.7, 0.5]
        f(θ) = bound(; a = θ[1:4], b = θ[5])
        function ref(θ)
            return sum(1:N; init = 0.) do i
                logdensityof(Normal(θ[groups.data[i]] + θ[5] * values.data[i], 1.), obs.data[i])
            end
        end
        reset!(groups, values, obs)
        @test f(pars) ≈ ref(pars) rtol = 1e-10
        @test obs.reads[] == values.reads[] == 0
        @test groups.reads[] <= length(unique(groups.data))
        reset!(groups, values, obs)
        @test ForwardDiff.gradient(f, pars) ≈ ForwardDiff.gradient(ref, pars) rtol = 1e-10
        @test obs.reads[] == values.reads[] == 0
        @test groups.reads[] <= length(unique(groups.data))
    end
    @test any(s -> s.stage == STAGE_EVAL && s.kind == :grouped_unique, plan.schedules)
    @test any(s -> s.stage == STAGE_CONDITION && s.kind == :grouped_qr, plan.schedules)
    small = compile_measure_logdensity(m, y, env; workload = Workload(memory_budget = 0))
    @test !any(s -> s.kind == :grouped_qr, small.schedules)

    # Cancellation invalidates the triangle's error bound. Use the definition.
    huge = fill(1e20, 8)
    bound = bind_stages!(runner; n = 8, g = [1, 2, 1, 1, 1, 2, 1, 1], z = huge, y = huge)
    @test bound(; a = zeros(4), b = 1.) ≈ 8 * logdensityof(Normal(), 0.)
end

@testset "Grouped QR retains the indices of a block of columns" begin
    X, g, y, a, b, i = variable.((:X, :g, :y, :a, :b, :i))
    env = StageEnv(model_args = [X, g], conditioned = [y], eval_vars = [a, b], dims = Dict(X => (120, 2)))
    rows = 3:2:119
    expr = Sum(i, rows, abs2(y[i] - a[g[i]] - dot(X[i, :], b)))
    plan = compile_staged(expr, env)
    rng = Xoshiro(36)
    x0, g0, y0 = randn(rng, 120, 2), rand(rng, 1:4, 120), Tracked(randn(rng, 120))
    bound = bind_stages!(StagedRunner(plan); X = x0, y = y0, g = g0)
    f(θ) = bound(; a = θ[1:4], b = θ[5:6])
    ref(θ) = sum(k -> abs2(y0.data[k] - θ[g0[k]] - dot(x0[k, :], θ[5:6])), rows)
    θ = randn(rng, 6)
    reset!(y0)
    @test f(θ) ≈ ref(θ)
    @test ForwardDiff.gradient(f, θ) ≈ ForwardDiff.gradient(ref, θ)
    @test y0.reads[] == 0
    @test any(s -> s.kind == :grouped_qr, plan.schedules)
end

@testset "Only censored observations are visited at evaluation" begin
    y, mask, μ, i = variable.((:y, :mask, :μ, :i))
    env = StageEnv(conditioned = [y, mask], eval_vars = [μ])
    z = y[i] - μ
    ordinary = -0.5 * abs2(z) - 0.5 * log(2π)
    rng = Xoshiro(36)
    for censored in (false, true), reverse in (false, true)
        tail = censored ? SymCall(normlogccdf, (z,)) : 0.
        part = reverse ? IfTerm(mask[i], ordinary, tail) : IfTerm(mask[i], tail, ordinary)
        expr = Sum(i, eachindex(y), part)
        plan = compile_staged(expr, env)
        runner = StagedRunner(plan)
        for (n, c) in ((10_000, 4), (20, 0), (20, 20), (0, 0))
            obs = Tracked(randn(rng, n))
            flags = Tracked([(k <= c) ⊻ reverse for k in 1:n])
            censored || fill!(view(obs.data, 1:c), NaN)  # must never be read by the summary
            bound = bind_stages!(runner; y = obs, mask = flags)
            f(t) = bound(; μ = t)
            function ref(t)
                return sum(1:n; init = 0.) do k
                    if k <= c
                        return censored ? normlogccdf(obs.data[k] - t) : 0.
                    end
                    return logdensityof(Normal(t, 1.), obs.data[k])
                end
            end
            reset!(obs, flags)
            @test f(0.25) ≈ ref(0.25) rtol = 1e-10
            @test obs.reads[] <= (censored ? c : 0)
            @test flags.reads[] == 0
            reset!(obs, flags)
            @test ForwardDiff.derivative(f, 0.25) ≈ ForwardDiff.derivative(ref, 0.25) atol = 1e-9
            @test obs.reads[] <= (censored ? c : 0)
            @test flags.reads[] == 0
        end
    end
end

@testset "Masks respect scope, lazy branches and data mutation" begin
    y, flags, θ, i = variable.((:y, :flags, :θ, :i))
    env = StageEnv(conditioned = [y, flags], eval_vars = [θ])
    term = Sum(i, eachindex(y), IfTerm(flags[i], log(θ), abs2(y[i] - θ)))
    plan = compile_staged(term, env)
    data, mask = [1., 2., 3.], falses(3)
    runner = StagedRunner(plan)
    bound = bind_stages!(runner; y = data, flags = mask)
    @test bound(; θ = -1.) == 29.
    mask[2] = true
    rebound = bind_stages!(runner; y = data, flags = mask)
    @test rebound(; θ = 2.) ≈ 2 + log(2.)
    @test_throws DomainError rebound(; θ = -1.)

    varying = Sum(i, eachindex(y), IfTerm(symgt(y[i], θ), 0., abs2(y[i] - θ)))
    dependent = compile_staged(varying, env)
    @test !any(s -> s.kind == :partition, dependent.schedules)
    run = bind_stages!(StagedRunner(dependent); y = data)
    @test run(; θ = 1.) == 0
    @test run(; θ = 3.) == 5

    # A sensitive consumer must still see the original order.
    ordered = compile_staged(1 / term, env)
    @test !any(s -> s.kind == :partition, ordered.schedules)

    # Splitting two nonlinear predictors into two loops saves no row visits.
    nonlinear = Sum(i, eachindex(y), IfTerm(flags[i], sin(y[i] - θ), cos(y[i] - θ)))
    unsplit = compile_staged(nonlinear, env)
    @test !any(s -> s.kind == :partition, unsplit.schedules)
    @test count(s -> s.stage == STAGE_EVAL, unsplit.schedules) == 1
    @test bind_stages!(StagedRunner(unsplit); y = data, flags = mask)(; θ = 2.) ≈ 2cos(1.)
end

end # module
