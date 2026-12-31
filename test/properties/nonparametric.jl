# Exchangeable partitions, stick breaking, sufficient statistics and conjugate updates

using InfiniteArrays: ℵ₀

"All restricted growth strings (canonical set partitions) of length `n`"
partitions(n) = n == 0 ? [Int[]] : [vcat(p, k) for p in partitions(n - 1) for k in 1:(maximum(p; init = 0) + 1)]

"Relabel clusters in order of first appearance"
canonical(z) = (seen = unique(z); [findfirst(==(v), seen) for v in z])
blocks(z) = [count(==(k), z) for k in 1:maximum(z; init = 0)]

const processes = map(positive(0.05, 20.0), between(0.0, 0.9), Data.Booleans()) do α, d, dp
    dp || iszero(d) ? DirichletProcess(α) : PitmanYorProcess(α - d + 0.01, d)
end
const labels = vectors(Data.Integers(1, 6), 1, 14)

###############################################################################
covers!(:AbstractProcess, :DirichletProcess, :PitmanYorProcess)
@testset "Partition processes" begin
    check("the EPPF is a probability on partitions", processes, Data.Integers(1, 6)) do proc, n
        approx(sum(z -> densityof(proc, z), partitions(n)), 1.0)
    end
    check("the EPPF is exchangeable and depends only on block sizes", processes, labels, seed) do proc, l, s
        z = canonical(l)
        ℓ = logdensityof(proc, z)
        approx(logdensityof(proc, canonical(shuffle(Xoshiro(s), z))), ℓ; atol = 1e-9) && approx(log_eppf(proc, blocks(z)), ℓ) &&
            approx(log_eppf(proc, shuffle(Xoshiro(s), blocks(z))), ℓ; atol = 1e-9)
    end
    check("projective: summing out the last label", processes, vectors(Data.Integers(1, 6), 1, 8)) do proc, l
        z = canonical(l)
        approx(sum(k -> densityof(proc, vcat(z, k)), 1:(maximum(z) + 1)), densityof(proc, z); rtol = 1e-9, atol = 1e-14)
    end
    check("sequential cluster choices multiply to the EPPF", processes, labels) do proc, l
        counts, ℓ = CountVector(), 0.0
        z = canonical(l)
        for k in z
            choice = counts[k] == 0 ? NewCat : OldCat(k)
            insupportof(proc | counts, choice) || return false
            ℓ += logdensityof(proc | counts, choice)
            push!(counts, k)
        end
        approx(ℓ, logdensityof(proc, z); atol = 1e-9)
    end
    check("conditional choices are a probability", processes, labels) do proc, l
        z = canonical(l)
        c = proc | CountVector(blocks(z))
        approx(sum(k -> densityof(c, OldCat(k)), 1:maximum(z)) + densityof(c, NewCat), 1.0)
    end
    check("expected_distinct is the mean number of blocks", processes, Data.Integers(1, 6)) do proc, n
        approx(expected_distinct(proc, n), sum(z -> maximum(z) * densityof(proc, z), partitions(n)); rtol = 1e-7)
    end
    check("non-canonical labels have zero density; any real is safe", processes, labels, any_real) do proc, l, x
        insupportof(proc, l) == (canonical(l) == l) && safe_density(proc, l) && safe_density(proc, [1, x]) && wrong_types_are_errors(proc)
    end
    check("draws are canonical, consistent partitions", processes, seed, Data.Integers(1, 40)) do proc, s, n
        z = rand(Xoshiro(s), proc)
        v = z[1:n]
        v == rand(Xoshiro(s), proc)[1:n] && insupportof(proc, v) && isfinite(logdensityof(proc, v)) && z[1:n] == v
    end
end

covers!(:AtomicMeasure, :MixtureProcess)
@testset "Random measures and mixtures" begin
    # realizing sticks takes O(u^(-d / (1 - d))) steps, so keep the discount moderate
    check("draws from a random measure are its atoms", positive(0.1, 20.0), between(0.0, 0.4), seed) do α, d, s
        G = rand(Xoshiro(s), iszero(d) ? DirichletProcess(α, Normal()) : PitmanYorProcess(α, d, Normal()))
        x = rand(Xoshiro(s + 1), G^12)
        G isa AtomicMeasure && all(isfinite, x) && all(in(prefix(G.atoms)), x)
    end
    check("mixture samples are reproducible and share parameters within clusters", processes, seed) do proc, s
        mp = MixtureProcess(Normal, NormalInvChiSq(0.0, 1.0, 1.0, 3.0), proc)
        a, b = rand(Xoshiro(s), mp), rand(Xoshiro(s), mp)
        a[1:10] == b[1:10] && all(isfinite, a[1:10]) && canonical(a.assignments[1:10]) == a.assignments[1:10]
    end
end

@testset "CountVector and Assignment" begin
    check("CountVector matches a plain vector under pushes", vectors(Data.Integers(0, 4), 0, 8), vectors(Data.Integers(1, 10), 0, 12)) do c, ks
        cv, ref = CountVector(c), vcat(c, zeros(Int, 12))
        for k in ks
            push!(cv, k)
            ref[k] += 1
        end
        isconsistent(cv) && cv[1:length(ref)] == ref && sum(cv) == sum(ref) && num_nonzeros(cv) == count(>(0), ref)
    end
    check("Assignment keeps its counts under insert! and popat!", labels, seed) do l, s
        a = Assignment(length(l))
        order = shuffle(Xoshiro(s), eachindex(l))
        foreach(i -> insert!(a, i, l[i]), order)
        full = isconsistent(a) && collect(a) == l && getcounts(a)[1:6] == [count(==(k), l) for k in 1:6]
        half = order[1:(length(order) ÷ 2)]
        popped = [popat!(a, i) for i in half]
        full && popped == l[half] && isconsistent(a) && sum(getcounts(a)) == length(l) - length(half) && !any(i -> assignedat(a, i), half)
    end
end

@testset "Infinite sequences" begin
    check("logprod is overflow-free", vectors(positive(1e-300, 1e300), 0, 40)) do v
        approx(logprod(v), sum(log, v; init = 0.0); rtol = 1e-10)
    end
    check("draws of iid(d) have the variates of d", normals, probability, seed, Data.Integers(1, 30)) do d, p, s, n
        all((d, missing_at_random(d, p), censor(d, 0, 1), Poisson(1.0), Dists.Normal())) do m
            x = rand(Xoshiro(s), iid(m))
            v = x[1:n]
            isequal(v, x[1:n]) && all(xi -> insupportof(MB.asmeasure(m), xi), v) && isfinite(logdensityof(iid(m), v))
        end
    end
    check("integers stored as floating-point numbers", concentrations, vectors(Data.Integers(1, 2), 0, 6)) do w, k
        all((Categorical(w ./ sum(w)), Poisson(w[1]), StickBreaking(w[1]) ▷ StickBreakingDiscrete)) do d
            approx(logdensityof(iid(d), float.(k)), logdensityof(iid(d), k))
        end
    end
    check("lazy vectors index, broadcast and compose like functions", Data.Integers(-9, 9), Data.Integers(1, 30), Data.Integers(0, 10)) do c, i, n
        v = InfiniteVector(k -> k^2)
        w = v .* 2 .+ c
        idx = InfiniteVector(k -> 2k)
        length(v) == ℵ₀ && v[i:(i + n)] == [k^2 for k in i:(i + n)] && w[i:(i + n)] == [2k^2 + c for k in i:(i + n)] &&
            v[idx][i] == 4i^2 && InfiniteFill(c)[i:(i + n)] == fill(c, n + 1)
    end
end

###############################################################################
covers!(:StickBreaking, :StickBreakingDiscrete, :StickBreakingPredictive, :StickBreakingIIDPredictive)
const pseudo_counts = Data.Vectors(map(tuple, positive(0.1, 10.0), positive(0.1, 10.0)); min_size = 0, max_size = 3)
const sticks = map((α, d, c) -> StickBreaking(α, d, c), positive(0.1, 20.0), Data.Just(0.0) | between(0.0, 0.9) | positive(1e-14, 1e-2), pseudo_counts)
"Beta law of the fraction broken off at stick `k`"
break_beta(sb, k) = ((a, b) = k ≤ length(sb.dα_dβ) ? sb.dα_dβ[k] : (0.0, 0.0); Beta(1 - sb.d + b, sb.α + k * sb.d + a))

@testset "Stick breaking" begin
    check("the density is sequential Beta breaks", sticks, vectors(between(0.01, 0.99), 0, 6)) do sb, v
        w, rem, r = Float64[], 1.0, 0.0
        for (k, f) in enumerate(v)
            r += logdensityof(break_beta(sb, k), f) - log(rem)
            push!(w, f * rem)
            rem *= 1 - f
        end
        rem < 1e-6 || approx(logdensityof(sb, w), r; rtol = 1e-6, atol = 1e-6)
    end
    check("invalid sticks have zero density", sticks, any_real) do sb, x
        safe_density(sb, [0.3, x]) && !insupportof(sb, [0.6, 0.5]) && wrong_types_are_errors(sb)
    end
    check("realizations are positive sticks with mass at most one", positive(0.1, 20.0), between(0.0, 0.5), seed) do α, d, s
        w = rand(Xoshiro(s), StickBreaking(α, d))
        v = w[1:20]
        v == w[1:20] && all(≥(0), v) && sum(v) ≤ 1 + 1e-12
    end
    check("StickBreakingDiscrete: pmf, smf and invsmf agree with its sticks", positive(0.1, 20.0), seed, Data.Integers(1, 25), level) do α, s, k, q
        w = rand(Xoshiro(s), StickBreaking(α))
        d = Categorical(w)
        j = invsmf(d, q)
        i = MB.invcsmf(d, q)
        approx(densityof(d, k), w[k]) && approx(smf(d, k), sum(w[1:k])) && smf(d, j) ≥ q > smf(d, j - 1) &&
            MB.csmf(d, i) ≤ q < MB.csmf(d, i - 1) && approx(MB.csmf(d, k), 1 - sum(w[1:k]); atol = 1e-12)
    end
    check("StickBreakingDiscrete is total on arbitrary reals", positive(0.1, 20.0), seed, any_real, any_real) do α, s, x, y
        d = Categorical(rand(Xoshiro(s), StickBreaking(α)))
        safe_density(d, x) && wrong_types_are_errors(d) && insupportof(d, rand(Xoshiro(s), d)) &&
            cdf_laws(t -> smf(d, t), x, y) && (isnan(x) || isnan(y) || approx(smf(d, x, y), smf(d, y) - smf(d, x); atol = 1e-12))
    end
    check("predictive: pmf is the product of expected breaks", sticks, Data.Integers(1, 80) | Data.Integers(1, 5000)) do sb, k
        m(j) = mean(break_beta(sb, j))
        approx(logdensityof(sb ▷ StickBreakingDiscrete, k), log(m(k)) + sum(j -> log1p(-m(j)), 1:(k - 1); init = 0.0); rtol = 1e-9, atol = 1e-9)
    end
    check("predictive: the CDF adds up the density, and has exact quantiles", sticks, Data.Integers(1, 200), level) do sb, k, u
        d = sb ▷ StickBreakingDiscrete
        F, S = cumsum(densityof(d, j) for j in 1:k), MB.csmf(d, k)
        q = invsmf(d, smf(d, k) * u)
        approx(smf(d, k), last(F); rtol = 1e-9, atol = 1e-12) && approx(S, 1 - last(F); atol = 1e-9) &&
            approx(MB.logcsmf(d, k), log(S)) && MB.invcsmf(d, S) == k && q == something(findfirst(≥(smf(d, k) * u), smf.(d, 1:k)))
    end
    check("predictive: total, reproducible, heavy-tailed draws in support", sticks, any_real, seed) do sb, x, s
        d = sb ▷ StickBreakingDiscrete
        y = rand(Xoshiro(s), d)
        safe_density(d, x) && wrong_types_are_errors(d) && insupportof(d, y) && isfinite(logdensityof(d, y)) && y == rand(Xoshiro(s), d)
    end
    check("shared-stick law is the sequential product of predictives", sticks, vectors(Data.Integers(1, 12), 0, 12)) do sb, x
        ℓ, running = 0.0, sb
        for k in x
            ℓ += logdensityof(running ▷ StickBreakingDiscrete, k)
            running = running | CountVector(vcat(zeros(Int, k - 1), 1))
        end
        joint = sb ▷ (iid ∘ StickBreakingDiscrete)
        approx(logdensityof(joint, x), ℓ; atol = 1e-8) && approx(logdensityof(joint, reverse(x)), ℓ; atol = 1e-8)
    end
    check("shared-stick law is total", sticks, any_real; examples = min(EXAMPLES, 200)) do sb, x
        d = sb ▷ (iid ∘ StickBreakingDiscrete)
        abs(x) < 1e6 || !isinteger(x) || return true       # counts are stored densely up to the largest index
        safe_density(d, [1, x]) && wrong_types_are_errors(d)
    end
end

###############################################################################
@testset "Sufficient statistics" begin
    data50 = vectors(between(-50.0, 50.0), 0, 20)
    units = vectors(between(0.001, 0.999), 0, 20)
    cats = vectors(Data.Integers(1, 4), 0, 20)
    bits, counts = vectors(Data.Integers(0, 1), 0, 20), vectors(Data.Integers(0, 30), 0, 20)
    same(a::T, b::T) where {T} = all(fieldnames(T)) do f
        x, y = getfield(a, f), getfield(b, f)
        x isa CountVector ? (n = max(length(x.prefix), length(y.prefix)) + 1; x[1:n] == y[1:n]) : isapprox(x, y; rtol = 1e-7, atol = 1e-6)
    end
    simplex = map(w -> w ./ sum(w), vectors(positive(0.01, 1.0), 4))
    cases = (
        ("Normal", normals, data50, between(-50.0, 50.0)),
        ("Beta(α)", map(α -> Beta(α = α), shape), units, between(0.001, 0.999)),
        ("Beta(β)", map(β -> Beta(β = β), shape), units, between(0.001, 0.999)),
        ("Bernoulli(p)", map(Bernoulli, between(0.001, 0.999)), bits, Data.Integers(0, 1)),
        ("Bernoulli(logitp)", map(x -> Bernoulli(logitp = x), between(-9.0, 9.0)), bits, Data.Integers(0, 1)),
        ("Poisson(λ)", map(Poisson, positive(0.1, 20.0)), counts, Data.Integers(0, 30)),
        ("Poisson(logλ)", map(x -> Poisson(logλ = x), between(-3.0, 3.0)), counts, Data.Integers(0, 30)),
        ("Categorical(p)", map(Categorical, simplex), cats, Data.Integers(1, 4)),
        ("Categorical(logp)", map(p -> Categorical(logp = log.(p) .+ 3), simplex), cats, Data.Integers(1, 4)),
        ("StickBreakingPredictive", map(α -> StickBreaking(α) ▷ StickBreakingDiscrete, positive(0.1, 20.0)), cats, Data.Integers(1, 9)),
    )
    for (name, measures, data, datum) in cases
        check("$name: insert, delete and merge agree with batch", measures, data, data, datum) do d, x, y, v
            s = suffstat(iid(d), x)
            same(foldl(insert, x; init = suffstat(iid(d), x[1:0])), s) && same(delete(insert(s, v), v), s) &&
                same(merge(s, suffstat(iid(d), y)), suffstat(iid(d), vcat(x, y))) && n_obs(s) == length(x)
        end
        check("$name: the statistic is sufficient", measures, data) do d, x
            approx(logdensityof(iid(d), suffstat(iid(d), x)), sum(v -> logdensityof(d, v), x; init = 0.0); rtol = 1e-7, atol = 1e-6)
        end
    end
    check("CategoricalSuffStat: posterior predictive and marginal likelihood", cats, positive(0.1, 10.0), Data.Integers(1, 4)) do x, β, k
        d = Categorical(fill(0.25, 4))
        s, ℓ = suffstat(iid(d), x[1:0]), 0.0
        for v in x
            ℓ += logpredictive(s, v, β)
            s = insert(s, v)
        end
        approx(ℓ, log_dirichlet_multinomial(s, β)) && approx(sum(v -> exp(logpredictive(s, v, β)), 1:4), 1.0) &&
            approx(logpredictive(s, k, fill(β, 4)), logpredictive(s, k, β)) &&
            approx(log_dirichlet_multinomial(suffstat(iid(d), [k]), s, β), logpredictive(s, k, β))
    end
end

"Does `posterior ∝ prior × likelihood` hold between the parameter values `a` and `b`?"
bayes(post, prior, lik, a, b) = approx(logdensityof(post, a) - logdensityof(post, b),
    (logdensityof(prior, a) + lik(a)) - (logdensityof(prior, b) + lik(b)); rtol = 1e-6, atol = 1e-6)
loglik(d, x) = sum(v -> logdensityof(d, v), x; init = 0.0)

"Does the predictive density of `v` equal lik(θ) × p(θ) / p(θ | v), which holds for every θ?"
predicts(pred, k, p, v, θ) = approx(logdensityof(pred, v),
    logdensityof(k(θ), v) + logdensityof(p, θ) - logdensityof(p | suffstat(iid(k(θ)), [v]), θ); rtol = 1e-6, atol = 1e-6)

"Every form of a Gamma prior with shape `k`, with rate `r` if it has one"
gammas(k, r) = (Gamma(k), Gamma(k = k, λ = r), Gamma(k = k, σ = inv(r)), Gamma(k = k, logλ = log(r)), Gamma(μ = k / r, ϕ = inv(k)))

@testset "Conjugate updates satisfy Bayes' rule" begin
    pair = vectors(positive(0.1, 10.0), 2)
    check("iid is the sum of the log-densities for any element type", probability, positive(0.1, 200.0), vectors(Data.Integers(0, 200), 1, 30), Data.Integers(1, 2000),
        Data.SampledFrom((Any, Union{Missing,Int}, Real, Int16, Float16, Float32, Float64))) do p, λ, x, m, T
        all(((Bernoulli(p), x .% 2), (Poisson(λ), x))) do (d, x)
            # Repeating the data gives large sums
            xs = repeat(convert(Vector{T}, x), m)
            approx(logdensityof(iid(d), xs), sum(v -> logdensityof(d, v), xs); rtol = 1e-9) &&
                approx(logdensityof(iid(d), suffstat(iid(d), xs)), m * sum(v -> logdensityof(d, v), x); rtol = 1e-9)
        end
    end
    check("Beta prior on Bernoulli", shape, shape, vectors(Data.Integers(0, 1), 0, 12), vectors(between(0.01, 0.99), 2), Data.Integers(0, 1)) do α, β, x, (a, b), v
        all((Beta(α, β), Beta(μ = α / (α + β), ν = α + β), Beta(α = α), Beta(β = β))) do prior
            post = prior | suffstat(iid(Bernoulli()), x)
            bayes(post, prior, p -> loglik(Bernoulli(p), x), a, b) && predicts(post ▷ Bernoulli, Bernoulli, post, v, a)
        end
    end
    check("Gamma prior on Poisson", shape, scale, vectors(Data.Integers(0, 30), 0, 12), pair, Data.Integers(0, 30)) do k, r, x, (a, b), v
        all(gammas(k, r)) do prior
            post = prior | suffstat(iid(Poisson()), x)
            bayes(post, prior, λ -> loglik(Poisson(λ), x), a, b) && predicts(post ▷ Poisson, Poisson, post, v, a)
        end
    end
    check("Gamma prior on Beta(α), Beta(β)", shape, scale, vectors(between(0.01, 0.99), 0, 12), pair) do k, r, x, (a, b)
        all(gammas(k, r)) do g
            bayes(g | suffstat(iid(Beta(α = 1.0)), x), g, t -> loglik(Beta(α = t), x), a, b) &&
                bayes(g | suffstat(iid(Beta(β = 1.0)), x), g, t -> loglik(Beta(β = t), x), a, b)
        end
    end
    check("NormalInvChiSq prior on Normal(μ, σ), in one batch or two", vectors(between(-5.0, 5.0), 0, 12), vectors(between(-5.0, 5.0), 0, 12), pair, pair) do x, y, (s1, s2), (m1, m2)
        prior = NormalInvChiSq(0.5, 2.0, 1.5, 4.0)
        a, b = (μ = m1 - 2, σ = s1), (μ = m2 - 2, σ = s2)
        sx, sy = suffstat(iid(Normal()), x), suffstat(iid(Normal()), y)
        p, q = (prior | sx) | sy, prior | merge(sx, sy)
        bayes(q, prior, θ -> loglik(Normal(θ.μ, θ.σ), vcat(x, y)), a, b) &&
            all(f -> approx(getproperty(p, f), getproperty(q, f); rtol = 1e-8), (:μ, :σ², :κ, :ν))
    end
    check("Dirichlet prior on Categorical", vectors(positive(0.1, 10.0), 4), vectors(Data.Integers(1, 4), 0, 20), vectors(vectors(positive(0.05, 1.0), 4), 2)) do α, x, (u, v)
        prior = Dirichlet(α)
        post = prior | suffstat(iid(Categorical(fill(0.25, 4))), x)
        bayes(post, prior, p -> loglik(Categorical(p), x), u ./ sum(u), v ./ sum(v)) && (prior ▷ Categorical).p ≈ α ./ sum(α)
    end
    check("Gamma prior on the StickBreaking concentration", shape, scale, vectors(between(0.05, 0.6), 1, 6), pair) do k, r, v, (a, b)
        w, rem = Float64[], 1.0
        for f in v
            push!(w, f * rem)
            rem *= 1 - f
        end
        all(g -> bayes(g | suffstat(StickBreaking(1.0), w), g, α -> logdensityof(StickBreaking(α), w), a, b), gammas(k, r))
    end
    check("BetaPrime prior on the predictive concentration", shape, shape, vectors(Data.Integers(1, 12), 0, 12), pair) do p, q, x, (a, b)
        prior = BetaPrime(p, q)
        lik(α) = loglik(StickBreaking(α) ▷ StickBreakingDiscrete, x)
        bayes(prior | suffstat(iid(StickBreaking(1.0) ▷ StickBreakingDiscrete), x), prior, lik, a, b)
    end
    check("StickBreaking updates by discrete counts satisfy Bayes' rule", sticks, vectors(Data.Integers(1, 4), 0, 12), vectors(vectors(between(0.05, 0.6), 4), 2)) do sb, x, (u, v)
        tosticks(f) = [f[k] * prod(1 .- f[1:(k - 1)]) for k in 1:4]
        lik(w) = sum(k -> log(w[k]), x; init = 0.0)
        bayes(sb | CountVector([count(==(k), x) for k in 1:4]), sb, lik, tosticks(u), tosticks(v))
    end
end
