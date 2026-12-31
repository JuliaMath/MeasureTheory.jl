using InfiniteArrays: InfiniteArrays, ℵ₀, OneToInf
using Random: Xoshiro
using Supposition
using Supposition: Data
using ForwardDiff
using StatsFuns

# Enumerate all canonical restricted growth strings (set partitions) of length n
function _canonical_partitions(n::Int)
    n == 0 && return [Int[]]
    prev = _canonical_partitions(n - 1)
    out = Vector{Int}[]
    for p in prev
        m = isempty(p) ? 0 : maximum(p)
        for k in 1:(m + 1)
            push!(out, vcat(p, k))
        end
    end
    return out
end

@testset "Nonparametrics, Beta specializations, and Categorical" begin
    @testset "InfiniteArrays extension quality" begin
        ext_inf = Base.get_extension(MeasureTheory, :MeasureTheoryInfiniteArraysExt)
        @test ext_inf isa Module
        @test !isdefined(MeasureTheory, :InfiniteArrays)
    end

    @testset "Beta zero- and single-parameter specializations" begin
        for d in (Beta(), Beta(α = 0.6), Beta(α = 3.2), Beta(β = 0.7), Beta(β = 2.8))
            test_interface(d)
            test_smf(d)
            test_transport(d, Normal())
            test_transport(MeasureBase.StdUniform(), d)
        end
        test_transport(Beta(α = 2.5), Beta(β = 1.8))
        test_transport(Beta(), Beta(α = 0.5))
        test_transport(Beta(2.0, 3.0), Beta(α = 2.5))

        @test Beta(a = 2.5) == Beta(α = 2.5)
        @test Beta(alpha = 2.5) == Beta(α = 2.5)
        @test Beta(b = 3.5) == Beta(β = 3.5)
        @test Beta(beta = 3.5) == Beta(β = 3.5)

        for x in (0.0, 0.15, 0.5, 0.92, 1.0, -0.5, 1.5, Inf, -Inf)
            @test logdensityof(Beta(), x) ≈ logdensityof(Beta(1.0, 1.0), x)
            @test logdensityof(Beta(α = 2.4), x) ≈ logdensityof(Beta(2.4, 1.0), x)
            @test logdensityof(Beta(β = 3.1), x) ≈ logdensityof(Beta(1.0, 3.1), x)
            @test logdensityof(Beta(α = 0.5), x) == logdensityof(Beta(0.5, 1.0), x)
            @test logdensityof(Beta(β = 0.5), x) == logdensityof(Beta(1.0, 0.5), x)
        end

        for (d1, d2) in (
            (Beta(), Beta(1.0, 1.0)),
            (Beta(α = 2.7), Beta(2.7, 1.0)),
            (Beta(β = 1.9), Beta(1.0, 1.9)),
        )
            @test mean(d1) ≈ mean(d2)
            @test var(d1) ≈ var(d2)
            @test std(d1) ≈ std(d2)
            @test smf(d1, 0.37) ≈ smf(d2, 0.37)
            @test csmf(d1, 0.37) ≈ csmf(d2, 0.37)
            @test invsmf(d1, 0.42) ≈ invsmf(d2, 0.42)
            @test invcsmf(d1, 0.42) ≈ invcsmf(d2, 0.42)
            @test logdensityof(d1, 0.37) ≈ Dists.logpdf(distproxy(d1), 0.37)
        end

        rng = Xoshiro(2026)
        draws_a = rand(rng, Beta(α = 2.5)^20_000)
        @test isapprox(mean(draws_a), mean(Beta(α = 2.5)); atol = 1e-2)
        @test isapprox(var(draws_a), var(Beta(α = 2.5)); atol = 5e-3)

        draws_b = rand(rng, Beta(β = 3.0)^20_000)
        @test isapprox(mean(draws_b), mean(Beta(β = 3.0)); atol = 1e-2)
        @test isapprox(var(draws_b), var(Beta(β = 3.0)); atol = 5e-3)
    end

    @testset "Categorical" begin
        p = [0.2, 0.5, 0.3]
        lp = log.(p) .+ 4.2
        c_p = Categorical(p)
        c_lp = Categorical(logp = lp)
        test_interface(c_p)
        test_interface(c_lp)

        for k in 1:3
            @test logdensityof(c_p, k) ≈ log(p[k])
            @test logdensityof(c_lp, k) ≈ log(p[k])
        end
        for bad in (0, 4, -1, 1.5, Inf, -Inf, NaN)
            @test !insupportof(c_p, bad)
            @test isnan(bad) || logdensityof(c_p, bad) == -Inf
            @test isnan(bad) || logdensityof(c_lp, bad) == -Inf
        end

        c_zero = Categorical([0.0, 0.4, 0.6])
        test_interface(c_zero)
        @test logdensityof(c_zero, 1) == -Inf
        @test logdensityof(c_zero, 2) ≈ log(0.4)

        t_cat = asparams(c_p)
        z_cat = randn(Xoshiro(11), TV.dimension(t_cat))
        c_rt = Categorical(TV.transform(t_cat, z_cat))
        @test sum(c_rt.p) ≈ 1.0
    end

    @testset "Lazy infinite sequences, logprod, and InfiniteArrays ext" begin
        v = InfiniteVector(i -> i^2)
        @test v[1] == 1
        @test v[4] == 16
        @test v[2:5] == [4, 9, 16, 25]
        @test first(v, 3) == [1, 4, 9]
        @test view(v, 2:4) == [4, 9, 16]
        @test length(v) == ℵ₀
        @test size(v) == (ℵ₀,)
        @test axes(v) == (OneToInf(),)

        av = AbstractVector(v)
        @test av isa AbstractVector{Int}
        @test length(av) == ℵ₀
        @test av[5] == 25

        f = InfiniteFill(7)
        @test f[100] == 7
        @test f[1:4] == [7, 7, 7, 7]

        bc = v .* 2 .+ f
        @test bc isa BroadcastedInfiniteVector
        @test bc[1:4] == [9, 15, 25, 39]

        idx = InfiniteVector(i -> 2 * i)
        comp = v[idx]
        @test comp isa InfiniteIndexed
        @test comp[1:3] == [4, 16, 36]

        # Reproducibility of forked RNG stream
        rng1 = Xoshiro(99)
        s1 = rand(rng1, iid(Normal()))
        _ = s1[500]
        after1 = rand(rng1)

        rng2 = Xoshiro(99)
        s2 = rand(rng2, iid(Normal()))
        _ = s2[2]
        after2 = rand(rng2)
        @test after1 == after2
        @test s1[1:10] == s2[1:10]

        # logprod overflow/underflow immunity
        tiny = fill(1e-300, 50)
        huge = fill(1e300, 50)
        @test logprod(tiny) ≈ 50 * log(1e-300)
        @test logprod(huge) ≈ 50 * log(1e300)
        @test logprod([0.5, 0.0, 0.2]) == -Inf
    end

    @testset "iid data of any element type" begin
        one_by_one(d, xs) = sum(x -> logdensityof(d, Float64(x)), xs)
        for (d, xs) in (
            (Bernoulli(0.3), Any[1, 0]),
            (Bernoulli(0.3), Union{Missing,Int}[1, 0]),
            (Bernoulli(0.3), Real[1, 0.0]),
            (Bernoulli(0.3), [1.0, 0.0]),
            (Bernoulli(0.3), fill(Float16(1), 5000)),
            (Bernoulli(0.3), ones(Int8, 200)),
            (Normal(0.0, 2.0), Any[0.1, 2]),
            (Beta(α = 2.0), Any[0.1, 0.2]),
            (Beta(β = 2.0), Any[0.1, 0.2]),
            (Poisson(100.0), Any[90, 100]),
            (Poisson(100.0), Union{Missing,Int}[90, 100]),
            (Poisson(100.0), Real[90, 100.0]),
            (Poisson(100.0), UInt8[200, 200, 200]),
            (Poisson(100.0), Float32.(80 .+ (1:100_000) .% 40)),
        )
            @test logdensityof(iid(d), xs) ≈ one_by_one(d, xs) rtol = 1e-6
        end
        @test logdensityof(iid(Categorical([0.25, 0.75])), Any[1, 2]) ≈ log(0.25 * 0.75)
        for d in (Bernoulli(0.3), Poisson(2.0), Normal(0.0, 2.0), Beta(α = 2.0), Categorical([0.5, 0.5]))
            @test logdensityof(iid(d), Any[]) == 0
        end
        for d in (Bernoulli(0.3), Poisson(2.0), Beta(α = 2.0), Categorical([0.5, 0.5]))
            @test logdensityof(iid(d), Any[-5, 1]) == -Inf
        end
        # Wrong types are errors
        @test_throws "each element is a real number" logdensityof(iid(Poisson(2.0)), ["a"])
        for d in (Poisson(2.0), Bernoulli(0.3), Normal()), x in ([1, missing], Any[1, "a"], 1.0, "a", nothing, [[1.0], [2.0]])
            @test_throws ArgumentError logdensityof(iid(d), x)
        end

        # The statistic's large sums nearly cancel, so it needs more precision than the data
        for T in (Float16, Float32)
            xs = T.(80 .+ (1:100_000) .% 40)
            s = suffstat(iid(Poisson()), xs)
            @test s.∑x == sum(Float64, xs)
            @test logdensityof(iid(Poisson(100.0)), s) ≈ one_by_one(Poisson(100.0), xs) rtol = 1e-9
            @test (Gamma(k = 1.0, λ = 1.0) | s) == Gamma(k = 1.0 + sum(Float64, xs), λ = 100_001.0)
        end
        @test suffstat(iid(Poisson()), Any[3, 0]) == suffstat(iid(Poisson()), [3, 0])
        @test suffstat(iid(Bernoulli()), Any[1, 0]) == suffstat(iid(Bernoulli()), [1, 0])
    end

    @testset "IID / iid combinator and sufficient statistics" begin
        @test iid(Normal(), 4) == Normal()^4
        @test (Normal() |> iid(4)) == Normal()^4
        @test (Normal() |> iid(2, 3)) == Normal()^(2, 3)
        @test (Normal()^ℵ₀) == iid(Normal())
        @test iid(Normal(), ℵ₀) == iid(Normal())
        @test (Normal() |> iid(ℵ₀)) == iid(Normal())
        proj = project_finite(iid(Normal()), [1, 5, 1])
        @test proj.distinct_indices == [1, 5] && proj.slot_map == [1, 2, 1] && proj.measure == Normal()^2

        rng = Xoshiro(42)
        xs_norm = randn(rng, 25)

        # Verify all 11 Normal parameterizations with IID and NormalSuffStat
        normal_variants = (
            Normal(),
            Normal(μ = 1.5),
            Normal(σ = 2.2),
            Normal(1.5, 2.2),
            Normal(λ = 0.7),
            Normal(μ = 1.5, λ = 0.7),
            Normal(σ² = 4.84),
            Normal(μ = 1.5, σ² = 4.84),
            Normal(τ = 0.25),
            Normal(μ = 1.5, τ = 0.25),
            Normal(μ = 1.5, logσ = 0.8),
        )
        for d in normal_variants
            d_iid = iid(d)
            tv = testvalue(Float64, d_iid)
            @test insupportof(d_iid, tv)
            @test MeasureBase.basemeasure_depth(d_iid) == MeasureBase.basemeasure_depth(d)
            s = suffstat(d_iid, xs_norm)
            @test logdensityof(d_iid, xs_norm) ≈ logdensityof(d^length(xs_norm), xs_norm)
            @test logdensityof(d_iid, s) ≈ logdensityof(d^length(xs_norm), xs_norm)
            @test logdensity_def(d_iid, xs_norm) + logdensityof(basemeasure(d_iid), xs_norm) ≈
                  logdensityof(d_iid, xs_norm)
        end
        @test logdensity_rel(iid(Normal(1.0, 2.0)), Normal()^25, xs_norm) ≈
              logdensityof(Normal(1.0, 2.0)^25, xs_norm) - logdensityof(Normal()^25, xs_norm)

        # Beta(α = ...) and Beta(β = ...) IID + SuffStat + Gamma conjugacy
        xs_u = rand(rng, Beta(α = 2.3)^30)
        for d_b in (Beta(α = 2.3), Beta(β = 1.8))
            d_iid = iid(d_b)
            s_b = suffstat(d_iid, xs_u)
            @test logdensityof(d_iid, xs_u) ≈ logdensityof(d_b^length(xs_u), xs_u)
            @test logdensityof(d_iid, s_b) ≈ logdensityof(d_b^length(xs_u), xs_u)
        end

        g_prior = Gamma(k = 2.0, λ = 1.5)
        s_ba = suffstat(iid(Beta(α = 1.0)), xs_u)
        g_post = g_prior | s_ba
        # Posterior ratio at two α values must match prior * likelihood ratio
        α1, α2 = 1.7, 3.4
        @test (logdensityof(g_post, α1) - logdensityof(g_post, α2)) ≈
              (logdensityof(g_prior, α1) + logdensityof(iid(Beta(α = α1)), xs_u)) -
              (logdensityof(g_prior, α2) + logdensityof(iid(Beta(α = α2)), xs_u))

        # NormalInvChiSq conjugacy
        nic_prior = NormalInvChiSq(0.5, 2.0, 1.5, 4.0)
        s1 = suffstat(iid(Normal()), xs_norm[1:10])
        s2 = suffstat(iid(Normal()), xs_norm[11:25])
        nic_post1 = (nic_prior | s1) | s2
        nic_post2 = nic_prior | merge(s1, s2)
        for field in (:μ, :σ², :κ, :ν)
            @test getproperty(nic_post1, field) ≈ getproperty(nic_post2, field)
        end
        θ1 = (μ = 0.2, σ = 1.4)
        θ2 = (μ = -0.7, σ = 2.1)
        @test (logdensityof(nic_post2, θ1) - logdensityof(nic_post2, θ2)) ≈
              (logdensityof(nic_prior, θ1) + logdensityof(iid(Normal(θ1)), xs_norm)) -
              (logdensityof(nic_prior, θ2) + logdensityof(iid(Normal(θ2)), xs_norm))

        # Categorical + Dirichlet conjugacy
        cat_d = Categorical([0.2, 0.5, 0.3])
        ws = rand(rng, cat_d^40)
        s_cat = suffstat(iid(cat_d), ws)
        @test logdensityof(iid(cat_d), ws) ≈ logdensityof(cat_d^40, ws)
        @test logdensityof(iid(cat_d), s_cat) ≈ logdensityof(cat_d^40, ws)
        dir_prior = Dirichlet([1.5, 2.0, 0.8])
        dir_post = dir_prior | s_cat
        @test dir_post isa Dirichlet
        @test dir_post.α == [1.5, 2.0, 0.8] .+ s_cat.counts
        cat_pred = dir_prior ▷ Categorical
        @test cat_pred isa Categorical
        @test cat_pred.p ≈ [1.5, 2.0, 0.8] ./ sum([1.5, 2.0, 0.8])

        # Bernoulli + Beta conjugacy
        ys = [true, false, true, true, false, true]
        for d in (Bernoulli(), Bernoulli(0.3), Bernoulli(logitp = 0.4), Bernoulli(probitp = 0.4))
            s = suffstat(iid(d), ys)
            @test logdensityof(iid(d), s) ≈ logdensityof(d^6, ys)
            @test logdensityof(iid(d), ys) ≈ logdensityof(d^6, ys)
            @test logdensityof(iid(d), [1.0, 0.0]) ≈ logdensityof(d^2, [1, 0])
            @test logdensityof(iid(d), [1, 2]) == -Inf
        end
        s_bern = suffstat(iid(Bernoulli()), ys)
        @test n_obs(s_bern) == 6
        @test s_bern == foldl(insert, ys; init = suffstat(iid(Bernoulli())))
        @test s_bern == merge(suffstat(iid(Bernoulli()), ys[1:2]), suffstat(iid(Bernoulli()), ys[3:6]))
        @test delete(insert(s_bern, true), true) == s_bern == delete(insert(s_bern, false), false)
        @test isempty(suffstat(iid(Bernoulli()), Bool[]))
        @test_throws ArgumentError suffstat(iid(Bernoulli()), [1, 2])
        @test_throws ArgumentError delete(suffstat(iid(Bernoulli()), [true]), false)
        @test logdensityof(iid(Bernoulli(0.0)), [false, false]) == 0
        @test logdensityof(iid(Bernoulli(0.0)), [false, true]) == -Inf
        @test ForwardDiff.derivative(p -> logdensityof(iid(Bernoulli(p)), ys), 0.3) ≈ 4 / 0.3 - 2 / 0.7
        @test ForwardDiff.derivative(p -> logdensityof(iid(Bernoulli(p)), [false]), 0.0) == -1

        # Compare posteriors with prior × likelihood, and predictive densities with integrals
        midpoints(hi, n) = range(hi / 2n; step = hi / n, length = n)
        logratio(f, a, b) = f(a) - f(b)
        for prior in (Beta(), Beta(α = 2.0), Beta(β = 3.0), Beta(2.0, 3.0), Beta(μ = 0.4, ν = 5.0), Beta(logitμ = 0.2, ν = 5.0))
            post = prior | s_bern
            @test post isa Beta
            @test logratio(p -> logdensityof(post, p), 0.2, 0.7) ≈
                  logratio(p -> logdensityof(prior, p) + logdensityof(Bernoulli(p)^6, ys), 0.2, 0.7)
            pred = post ▷ Bernoulli
            @test pred isa Bernoulli
            grid = midpoints(1.0, 10_000)
            for y in (true, false)
                @test densityof(pred, y) ≈
                      sum(p -> densityof(Bernoulli(p), y) * densityof(post, p), grid) * step(grid) rtol = 1e-5
            end
        end

        # Poisson + Gamma conjugacy
        cs = [3, 0, 4, 1]
        for d in (Poisson(), Poisson(1.7), Poisson(logλ = 0.4))
            s = suffstat(iid(d), cs)
            @test logdensityof(iid(d), s) ≈ logdensityof(d^4, cs)
            @test logdensityof(iid(d), cs) ≈ logdensityof(d^4, cs)
            @test logdensityof(iid(d), [2.0, 0.0]) ≈ logdensityof(d^2, [2, 0])
            @test logdensityof(iid(d), [2, -1]) == -Inf
            @test logdensityof(iid(d), [typemax(Int), 3]) ≈ logdensityof(d^2, [typemax(Int), 3])
        end
        s_pois = suffstat(iid(Poisson()), cs)
        @test n_obs(s_pois) == 4
        for s in (
            foldl(insert, cs; init = suffstat(iid(Poisson()))),
            merge(suffstat(iid(Poisson()), cs[1:2]), suffstat(iid(Poisson()), cs[3:4])),
            delete(insert(s_pois, 5), 5),
        )
            @test n_obs(s) == 4
            @test logdensityof(iid(Poisson(1.7)), s) ≈ logdensityof(iid(Poisson(1.7)), s_pois)
            @test (Gamma(2.0, 1.0) | s) == (Gamma(2.0, 1.0) | s_pois)
        end
        @test isempty(suffstat(iid(Poisson()), Int[]))
        @test_throws ArgumentError suffstat(iid(Poisson()), [1, -1])
        @test_throws ArgumentError delete(suffstat(iid(Poisson()), [2]), 3)
        @test logdensityof(iid(Poisson(0.0)), [0, 0]) == 0
        @test logdensityof(iid(Poisson(0.0)), [0, 1]) == -Inf
        @test ForwardDiff.derivative(λ -> logdensityof(iid(Poisson(λ)), cs), 1.7) ≈ 8 / 1.7 - 4
        for prior in (
            Gamma(),
            Gamma(k = 2.0),
            Gamma(k = 2.0, σ = 1.5),
            Gamma(k = 2.0, λ = 0.7),
            Gamma(k = 2.0, logσ = 0.3),
            Gamma(k = 2.0, logλ = 0.3),
            Gamma(μ = 2.0, ϕ = 0.5),
        )
            post = prior | s_pois
            @test post isa Gamma
            @test logratio(λ -> logdensityof(post, λ), 1.2, 3.1) ≈
                  logratio(λ -> logdensityof(prior, λ) + logdensityof(Poisson(λ)^4, cs), 1.2, 3.1)
            pred = post ▷ Poisson
            @test pred isa NegativeBinomial
            grid = midpoints(30.0, 30_000)
            for y in (0, 2, 7)
                @test densityof(pred, y) ≈
                      sum(λ -> densityof(Poisson(λ), y) * densityof(post, λ), grid) * step(grid) rtol = 1e-5
            end
        end

        # Property check: NormalSuffStat incremental insert / delete / merge
        @check max_examples = 80 db = false function normal_suffstat_invariants(
            x = Data.Floats{Float64}(; minimum = -500.0, maximum = 500.0, infs = false, nans = false),
            xs = Data.Vectors(
                Data.Floats{Float64}(; minimum = -500.0, maximum = 500.0, infs = false, nans = false);
                max_size = 40,
            ),
        )
            s_batch = suffstat(iid(Normal()), xs)
            s_inc = foldl(insert, xs; init = NormalSuffStat())
            s_ins = insert(s_batch, x)
            s_del = delete(s_ins, x)
            s_batch.n == s_inc.n == s_del.n &&
                isapprox(s_batch.x̄, s_inc.x̄; atol = 1e-9, rtol = 1e-9) &&
                isapprox(s_batch.∑Δx², s_inc.∑Δx²; atol = 1e-8, rtol = 1e-8) &&
                isapprox(s_del.x̄, s_batch.x̄; atol = 1e-8, rtol = 1e-8) &&
                isapprox(s_del.∑Δx², s_batch.∑Δx²; atol = 1e-7, rtol = 1e-7)
        end
    end

    @testset "StickBreaking, StickBreakingDiscrete, and marginalized predictives" begin
        rng = Xoshiro(77)
        for sb in (
            StickBreaking(3.5),
            StickBreaking(2.0, 0.25),
            StickBreaking(3.5, [(4.0, 2.0), (2.0, 2.0)]),
            StickBreaking(2.0, 0.25, [(3.0, 1.0), (1.0, 2.0)]),
        )
            # 1D marginal of w₁ must equal Beta(1 - d + dβ₁, α + d + dα₁)
            dα1, dβ1 = isempty(sb.dα_dβ) ? (0.0, 0.0) : sb.dα_dβ[1]
            b1 = Beta(1.0 - sb.d + dβ1, sb.α + sb.d + dα1)
            @test logdensityof(sb, [0.35]) ≈ logdensityof(b1, 0.35)

            # 2D prefix [w₁, w₂] must equal exact sequential Beta density with Jacobian -log(1 - w₁)
            dα2, dβ2 = length(sb.dα_dβ) ≥ 2 ? sb.dα_dβ[2] : (0.0, 0.0)
            b2 = Beta(1.0 - sb.d + dβ2, sb.α + 2 * sb.d + dα2)
            w1, w2 = 0.3, 0.25
            expected_2d = logdensityof(b1, w1) + logdensityof(b2, w2 / (1 - w1)) - log(1 - w1)
            @test logdensityof(sb, [w1, w2]) ≈ expected_2d
        end

        # Out-of-support safety and ForwardDiff wrt α
        sb0 = StickBreaking(2.5)
        @test logdensityof(sb0, [-0.1, 0.3]) == -Inf
        @test logdensityof(sb0, [0.6, 0.5]) == -Inf
        @test logdensityof(sb0, [0.5, 0.5]) == -Inf
        g_ad = ForwardDiff.derivative(a -> logdensityof(StickBreaking(a), [0.2, 0.3]), 2.5)
        eps_fd = 1e-6
        g_fd = (
            logdensityof(StickBreaking(2.5 + eps_fd), [0.2, 0.3]) -
            logdensityof(StickBreaking(2.5 - eps_fd), [0.2, 0.3])
        ) / (2 * eps_fd)
        @test isapprox(g_ad, g_fd; rtol = 1e-6)

        # StickSequence & StickBreakingDiscrete
        seq = rand(rng, StickBreaking(4.0))
        @test all(>(0), seq[1:50])
        @test sum(seq[1:50]) ≈ 1.0 - seq.ccdf.prefix[51]

        sbd = Categorical(seq)
        @test sbd isa StickBreakingDiscrete
        test_interface(sbd)
        @test logdensityof(sbd, 3) ≈ log(seq[3])
        @test logdensityof(sbd, 0) == -Inf
        @test logdensityof(sbd, 1.5) == -Inf
        @test smf(sbd, 4) ≈ sum(seq[1:4])
        @test invsmf(sbd, smf(sbd, 3)) == 3

        # StickBreakingSuffStat -> Gamma posterior
        g0 = Gamma(k = 2.0, λ = 0.5)
        _ = seq[25]
        sb_stat = suffstat(StickBreaking(4.0), seq)
        @test sb_stat.num_breaks ≥ 25
        g_post = g0 | sb_stat
        @test g_post.k == 2.0 + sb_stat.num_breaks
        @test g_post.λ ≈ 0.5 - sb_stat.∑logq

        # StickBreakingDiscreteSuffStat (shared sticks) vs StickBreakingPredictiveSuffStat (fresh sticks)
        obs_k = rand(rng, sbd^120)
        sbd_stat = suffstat(iid(sbd), obs_k)
        @test logdensityof(iid(sbd), sbd_stat) ≈ sum(k -> logdensityof(sbd, k), obs_k)

        bp_prior = BetaPrime(2.0, 3.0)
        @test_throws ArgumentError (bp_prior | sbd_stat)

        pred1 = StickBreaking(2.5) ▷ Categorical
        @test pred1 isa StickBreakingPredictive
        test_interface(pred1)

        # StickBreakingPredictiveSuffStat: insert / delete / merge, O(1) logdensity, & BetaPrime conjugacy
        pred_stat = suffstat(iid(pred1), obs_k)
        @test pred_stat isa StickBreakingPredictiveSuffStat
        @test n_obs(pred_stat) == length(obs_k)
        @test delete(insert(pred_stat, 5), 5) == pred_stat
        @test merge(suffstat(iid(pred1), obs_k[1:50]), suffstat(iid(pred1), obs_k[51:end])) == pred_stat
        @test logdensityof(iid(pred1), obs_k) ≈ logdensityof(pred1^length(obs_k), obs_k)
        @test logdensityof(iid(pred1), pred_stat) ≈ logdensityof(pred1^length(obs_k), obs_k)
        @test_throws ArgumentError suffstat(iid(StickBreaking(2.0, 0.25) ▷ StickBreakingDiscrete), obs_k)

        bp_post = bp_prior | pred_stat
        a1, a2 = 1.5, 4.0
        marg_p1 = iid(StickBreaking(a1) ▷ StickBreakingDiscrete)
        marg_p2 = iid(StickBreaking(a2) ▷ StickBreakingDiscrete)
        @test (logdensityof(bp_post, a1) - logdensityof(bp_post, a2)) ≈
              (logdensityof(bp_prior, a1) + logdensityof(marg_p1, obs_k)) -
              (logdensityof(bp_prior, a2) + logdensityof(marg_p2, obs_k))
        # Verify shared-stick StickBreakingIIDPredictive differs from fresh-stick iid(StickBreakingPredictive) for n ≥ 2
        @test logdensityof(StickBreaking(a1) ▷ (iid ∘ StickBreakingDiscrete), [1, 1]) ≈
              log(2 / ((a1 + 1) * (a1 + 2)))
        @test logdensityof(marg_p1, [1, 1]) ≈ -2 * log1p(a1)

        # Chain-rule consistency between sequential StickBreakingPredictive and StickBreakingIIDPredictive
        # across both small counts (iterative path) and >64 counts (logbeta path)
        for sb_init in (StickBreaking(2.2), StickBreaking(1.8, 0.3))
            chain_ℓ = 0.0
            sb_running = sb_init
            for k in obs_k
                chain_ℓ += logdensityof(sb_running ▷ StickBreakingDiscrete, k)
                sb_running = sb_running | CountVector(vcat(zeros(Int, k - 1), 1))
            end
            joint_ℓ = logdensityof(sb_init ▷ (iid ∘ StickBreakingDiscrete), obs_k)
            @test isapprox(chain_ℓ, joint_ℓ; rtol = 1e-10, atol = 1e-10)
            @test sb_running == (sb_init | sbd_stat)
        end
    end

    @testset "CountVector, Assignment, DirichletProcess, PitmanYorProcess, and MixtureProcess" begin
        cv = CountVector([2, 0, 3])
        @test isconsistent(cv)
        @test sum(cv) == 5
        @test num_nonzeros(cv) == 2
        @test cv[1:5] == [2, 0, 3, 0, 0]
        @test num_nonzeros(cv) == 2  # range indexing must not corrupt empties

        asgn = Assignment(4)
        insert!(asgn, 1, 2)
        insert!(asgn, 3, 2)
        @test isconsistent(asgn)
        @test asgn[1] == 2 && ismissing(asgn[2]) && asgn[3] == 2
        @test popat!(asgn, 1) == 2
        @test !assignedat(asgn, 1) && isconsistent(asgn)

        # EPPF exact normalization & sequential CRP chain-rule agreement
        for proc in (
            DirichletProcess(2.5),
            PitmanYorProcess(2.5, 0.3),
            PitmanYorProcess(0.0, 0.5),
            ChineseRestaurant(1.5, 0.2),
        )
            for n in 1:4
                parts = _canonical_partitions(n)
                total_prob = sum(z -> exp(logdensityof(proc, z)), parts)
                @test isapprox(total_prob, 1.0; atol = 1e-12)
            end

            # Chain rule: sequential proc | counts matches joint EPPF logdensityof(proc, z)
            z_test = [1, 2, 1, 3, 2, 1, 2]
            running_cv = CountVector()
            seq_ℓ = 0.0
            for zi in z_test
                choice = running_cv[zi] == 0 ? NewCat : OldCat(zi)
                seq_ℓ += logdensityof(proc | running_cv, choice)
                push!(running_cv, zi)
            end
            @test isapprox(seq_ℓ, logdensityof(proc, z_test); rtol = 1e-12, atol = 1e-12)

            # Non-canonical label vectors are out of support
            @test !insupportof(proc, [2, 1])
            @test logdensityof(proc, [2, 1]) == -Inf
            @test !insupportof(proc, [1, 3])
            @test logdensityof(proc, [1, 3]) == -Inf
        end

        # expected_distinct vs Monte Carlo
        rng = Xoshiro(314)
        py = PitmanYorProcess(2.0, 0.25)
        mc_distinct = mean(1:1500) do _
            tr = truncate(rand(rng, py), 30)
            num_nonzeros(tr.counts)
        end
        @test isapprox(mc_distinct, expected_distinct(py, 30); rtol = 0.06)

        # Random discrete measure form: DirichletProcess(α, G₀) and PitmanYorProcess(α, d, G₀)
        dp_meas = DirichletProcess(2.0, Normal(0.0, 5.0))
        G = rand(rng, dp_meas)
        @test G isa AtomicMeasure
        draws_G = rand(rng, G^40)
        @test length(draws_G) == 40
        @test length(unique(draws_G)) < 35  # exhibits exact DP clustering ties

        py_meas = PitmanYorProcess(1.5, 0.3, NormalInvChiSq(0.0, 1.0, 1.0, 3.0))
        G_py = rand(rng, py_meas)
        θs = rand(rng, G_py |> iid(25))
        @test length(θs) == 25 && length(unique(θs)) < 25

        # Generative MixtureProcess (with DP, PY, StickBreaking, and 2-arg DP-with-base)
        prior = NormalInvChiSq(0.0, 1.0, 1.0, 3.0)
        for mp in (
            MixtureProcess(Normal, prior, DirichletProcess(3.0)),
            MixtureProcess(iid ∘ Normal, prior, PitmanYorProcess(3.0, 0.2)),
            MixtureProcess(Normal, prior, StickBreaking(3.0, 0.2)),
            MixtureProcess(Normal, DirichletProcess(3.0, prior)),
        )
            mix = rand(rng, mp)
            @test mix isa InfiniteMixtureSample
            ys = mix[1:15]
            @test length(ys) == 15 && all(isfinite, ys)
            @test length(mix.assignments[1:15]) == 15
        end
    end
end
