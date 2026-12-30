# Decorators, products, order statistics, pushforwards, sequential measures and convolutions

"Midpoint-rule integral of `f` over [a, b]"
integrate(f, a, b; n = 4000) = (h = (b - a) / n; h * sum(j -> f(a + (j - 0.5) * h), 1:n))

"CDF of the discrete or continuous reference `d` at `x`"
refcdf(d::Normal, x) = Dists.cdf(Dists.Normal(mean(d), std(d)), x)

###############################################################################
@testset "Mixtures" begin
    weights = vectors(positive(0.01, 1.0), 1, 5)
    check("mixture is the weighted sum of its components", weights, vectors(normals, 5), reals) do w, ds, x
        p, cs = w ./ sum(w), ds[1:length(w)]
        r = LEF.logsumexp([log(q) + logdensityof(d, x) for (q, d) in zip(p, cs)])
        all(m -> approx(logdensityof(m, x), r), (mixture(p, cs), mixture(Tuple(p), Tuple(cs)))) &&
            approx(massof(mixture(p, cs)), 1.0)
    end
    check("contaminate is a two-component mixture", normals, normals, probability, reals) do a, b, ε, x
        approx(densityof(contaminate(a, b, ε), x), (1 - ε) * densityof(a, x) + ε * densityof(b, x)) &&
            logdensityof(contaminate(b, ε)(a), x) == logdensityof(contaminate(a, b, ε), x)
    end
    check("zero_inflate adds mass at zero and sums to one", positive(0.05, 30.0), probability, Data.Integers(0, 60)) do λ, p, k
        d = zero_inflate(Poisson(λ), p)
        approx(densityof(d, k), (k == 0) * p + (1 - p) * densityof(Poisson(λ), k)) &&
            approx(sum(j -> densityof(d, j), 0:200), 1.0)
    end
    check("mixture draws and support", weights, vectors(normals, 5), seed, any_real) do w, ds, s, x
        d = mixture(w ./ sum(w), ds[1:length(w)])
        y = rand(Xoshiro(s), d)
        insupportof(d, y) && isfinite(logdensityof(d, y)) && safe_density(d, x) && rejects_wrong_types(d)
    end
end

###############################################################################
covers!(:MissingAtRandom)
@testset "MissingAtRandom" begin
    check("splits mass between missing and the base measure", normals, probability, reals) do d, p, x
        m = missing_at_random(d, p)
        approx(densityof(m, missing), p) && approx(densityof(m, x), (1 - p) * densityof(d, x)) && insupportof(m, missing)
    end
    check("draws and support", normals, probability, seed, any_real) do d, p, s, x
        m = missing_at_random(d, p)
        y = rand(Xoshiro(s), m)
        insupportof(m, y) && isfinite(logdensityof(m, y)) && safe_density(m, x) &&
            all(v -> ismissing(v) || insupportof(m, v) === false, WRONG_TYPES)
    end
    check("batched log-densities handle missing", normals, probability, vectors(reals, 0, 6), seed) do d, p, v, s
        m = missing_at_random(d, p)
        data = Union{Missing,Float64}[rand(Xoshiro(s + i), Bool) ? missing : v[i] for i in eachindex(v)]
        logdensities(m, data) ≈ Float64[logdensityof(m, x) for x in data]
    end
end

###############################################################################
covers!(:CensoredMeasure)
const interval = map((a, w) -> (a, a + w), between(-3.0, 2.0), positive(0.05, 5.0))

@testset "Truncation and censoring" begin
    check("truncated renormalizes on the interval", normals, interval, between(0.001, 0.999)) do d, (lo, hi), u
        mass = refcdf(d, hi) - refcdf(d, lo)
        mass > 1e-8 || return true
        t = truncated(d, lo, hi)
        x = lo + u * (hi - lo)
        approx(densityof(t, x), densityof(d, x) / mass; rtol = 1e-6) && densityof(t, lo - 0.1) == 0 && densityof(t, hi + 0.1) == 0
    end
    check("truncated transports and `as` are bijections", normals, interval, between(-3.0, 3.0)) do d, (lo, hi), z
        refcdf(d, hi) - refcdf(d, lo) > 1e-6 || return true
        t = truncated(d, lo, hi)
        f = transport_to(t, Normal())
        y, ladj = COV.with_logabsdet_jacobian(f, z)
        lo ≤ y ≤ hi && (!invertible(y, ladj) || approx(inverse(f)(y), z; rtol = 1e-4, atol = 1e-4)) &&
            approx(TV.inverse(as(t), TV.transform(as(t), z)), z; atol = 1e-6)
    end
    check("truncated draws and support", normals, interval, seed, any_real) do d, (lo, hi), s, x
        refcdf(d, hi) - refcdf(d, lo) > 1e-6 || return true
        t = truncated(d, lo, hi)
        y = rand(Xoshiro(s), t)
        lo ≤ y ≤ hi && insupportof(t, y) && safe_density(t, x) && (insupportof(t, x) == (isfinite(x) && lo ≤ x ≤ hi))
    end
    # `insupportof` of a MeasureBase restriction compares before checking the type
    check("truncated rejects wrong types", normals, interval; examples = 20, broken = true) do d, (lo, hi)
        rejects_wrong_types(truncated(d, lo, hi))
    end
    check("censoring moves the tails onto atoms", normals, interval, between(0.001, 0.999)) do d, (lo, hi), u
        c = censor(d, lo, hi)
        x = lo + u * (hi - lo)
        approx(exp(MB.logdensity_rel(c, Dirac(lo), lo)), refcdf(d, lo)) &&
            approx(exp(MB.logdensity_rel(c, Dirac(hi), hi)), 1 - refcdf(d, hi)) && approx(densityof(c, x), densityof(d, x))
    end
    check("smf of a censored measure", normals, interval, any_real) do d, (lo, hi), x
        isnan(x) && return true
        c = censor(d, lo, hi)
        F = x < lo ? 0.0 : x ≥ hi ? 1.0 : refcdf(d, x)
        approx(smf(c, x), F) && approx(MB.csmf(c, x), 1 - F)
    end
    check("censoring twice is censoring to the inner interval", normals, interval, positive(0.01, 3.0), reals) do d, (lo, hi), w, x
        y = clamp(x, lo, hi)
        approx(logdensityof(censor(censor(d, lo - w, hi + w), lo, hi), y), logdensityof(censor(d, lo, hi), y); atol = 1e-6)
    end
    check("a censored discrete measure sums to one", positive(0.05, 30.0), Data.Integers(0, 6), Data.Integers(1, 10)) do λ, lo, w
        c = censor(Poisson(λ), lo, lo + w)
        approx(sum(k -> densityof(c, k), lo:(lo + w)), 1.0)
    end
    check("censored draws and support", normals, interval, seed, any_real) do d, (lo, hi), s, x
        c = censor(d, lo, hi)
        y = rand(Xoshiro(s), c)
        lo ≤ y ≤ hi && insupportof(c, y) && isfinite(logdensityof(c, y)) && safe_density(c, x) && rejects_wrong_types(c)
    end
end

###############################################################################
covers!(:For, :IID)
@testset "Products" begin
    check("For is the product of its marginals", vectors(normals, 0, 6), coords) do ds, z
        n = length(ds)
        x = z[1:n]
        r = sum(i -> logdensityof(ds[i], x[i]), 1:n; init = 0.0)
        approx(logdensityof(For(i -> ds[i], 1:n), x), r) && approx(logdensityof(For(identity, ds), x), r) &&
            approx(logdensityof(For(d -> d, (d for d in ds)), x), r)
    end
    check("two-dimensional For", params(m = Data.Integers(1, 4), n = Data.Integers(1, 4)), coords) do p, z
        X = reshape(z[1:(p.m * p.n)], p.m, p.n)
        d = For(p.m, p.n) do i, j
            Normal(i - j, 0.5 + j)
        end
        approx(logdensityof(d, X), sum(logdensityof(Normal(i - j, 0.5 + j), X[i, j]) for i in 1:p.m, j in 1:p.n))
    end
    check("For draws and support", vectors(normals, 1, 6), seed, any_real) do ds, s, x
        d = For(identity, ds)
        y = rand(Xoshiro(s), d)
        z = copy(y)
        z[1] = x
        insupportof(d, y) && isfinite(logdensityof(d, y)) && safe_density(d, z) && rejects_wrong_types(d)
    end
    check("For transports coordinatewise", vectors(normals, 1, 6), coords) do ds, z
        transport_laws(For(identity, ds), Normal()^length(ds), z[1:length(ds)])
    end
    check("iid(d) accepts every length and equals the power measure", normals, vectors(reals, 0, 8)) do d, x
        n = length(x)
        approx(logdensityof(iid(d), x), sum(v -> logdensityof(d, v), x; init = 0.0)) && iid(d, n) == d^n &&
            approx(logdensityof(iid(d), x), logdensityof(d^n, x))
    end
    check("named products add log-densities", normals, positive(0.1, 5.0), reals, scale) do d, β, a, b
        approx(logdensityof(productmeasure((a = d, b = Exponential(β))), (; a, b)), logdensityof(d, a) + logdensityof(Exponential(β), b))
    end
end

###############################################################################
covers!(:Sorted, :OrderStatistic)
const ranks = map((n, t) -> (n, 1 + floor(Int, t * n)), Data.Integers(1, 30), between(0.0, 0.999))
factorial_log(n) = sum(log, 1:n; init = 0.0)

@testset "Sorted" begin
    check("density is n! times the product on ordered vectors", normals, vectors(reals, 0, 6)) do d, x
        y = sort(x)
        allunique(y) || return true
        approx(logdensityof(Sorted(d, length(y)), y), factorial_log(length(y)) + sum(v -> logdensityof(d, v), y; init = 0.0)) &&
            (issorted(x) || !insupportof(Sorted(d, length(x)), x))
    end
    check("discrete Sorted sums to one, counting ties", probability, Data.Integers(0, 6)) do p, n
        approx(sum(k -> densityof(Sorted(Bernoulli(p), n), vcat(zeros(Int, n - k), ones(Int, k))), 0:n), 1.0)
    end
    check("transport from iid Normal", normals, Data.Integers(1, 6), coords) do d, n, z
        transport_laws(Sorted(d, n), Normal()^n, 0.6 .* z[1:n]; rtol = 1e-3, atol = 1e-3)
    end
    check("draws are sorted", normals, Data.Integers(0, 8), seed) do d, n, s
        x = rand(Xoshiro(s), Sorted(d, n))
        issorted(x) && length(x) == n && insupportof(Sorted(d, n), x) && rejects_wrong_types(Sorted(d, n))
    end
end

@testset "OrderStatistic" begin
    check("of Uniform is Beta(r, n - r + 1)", ranks, level) do (n, r), x
        o, b = OrderStatistic(Uniform(0.0, 1.0), n, r), Beta(r, n - r + 1)
        approx(logdensityof(o, x), logdensityof(b, x)) && approx(smf(o, x), smf(b, x))
    end
    check("minimum of Exponential(β) is Exponential(β / n)", Data.Integers(1, 30), scale, level) do n, β, u
        x = -β / n * log1p(-u)
        approx(logdensityof(OrderStatistic(Exponential(β), n, 1), x), logdensityof(Exponential(β / n), x))
    end
    check("n = 1 is the identity", normals, reals) do d, x
        approx(logdensityof(OrderStatistic(d, 1, 1), x), logdensityof(d, x))
    end
    check("reflection swaps ranks", ranks, zscore) do (n, r), x
        approx(logdensityof(OrderStatistic(Normal(), n, r), x), logdensityof(OrderStatistic(Normal(), n, n - r + 1), -x))
    end
    check("averaging over ranks recovers the parent", Data.Integers(1, 15), normals, reals) do n, d, x
        approx(sum(r -> densityof(OrderStatistic(d, n, r), x), 1:n), n * densityof(d, x); rtol = 1e-6)
    end
    check("transport from Normal", ranks, normals, zscore) do (n, r), d, z
        o = OrderStatistic(d, n, r)
        f = transport_to(o, Normal())
        y, ladj = COV.with_logabsdet_jacobian(f, z)
        approx(inverse(f)(y), z; rtol = 1e-4, atol = 1e-4) && approx(ladj, log(abs(ForwardDiff.derivative(f, z))); rtol = 1e-4, atol = 1e-4)
    end
    binomials = map(Binomial, Data.Integers(1, 8), probability)
    check("discrete: a pmf whose average over ranks is the parent", ranks, binomials, Data.Integers(0, 8)) do (n, r), d, k
        approx(sum(j -> densityof(OrderStatistic(d, n, r), j), 0:d.n), 1.0) &&
            approx(sum(j -> densityof(OrderStatistic(d, n, j), k), 1:n), n * densityof(d, k); rtol = 1e-6)
    end
    check("discrete: invsmf is the Galois adjoint of smf", ranks, binomials, between(1e-6, 1 - 1e-6)) do (n, r), d, q
        o = OrderStatistic(d, n, r)
        k = invsmf(o, q)
        smf(o, k) ≥ q - 1e-12 && smf(o, k - 1) < q + 1e-12
    end
    check("of a censored measure: atoms plus interior is one", ranks, interval; examples = min(EXAMPLES, 200)) do (n, r), (lo, hi)
        o = OrderStatistic(censor(Normal(), lo, hi), n, r)
        atoms = exp(MB.logdensity_rel(o, Dirac(lo), lo)) + exp(MB.logdensity_rel(o, Dirac(hi), hi))
        approx(atoms + integrate(x -> exp(MB.logdensity_rel(o, MB.LebesgueBase(), x)), lo, hi), 1.0; atol = 1e-3)
    end
    parents = (Normal(0.5, 1.5), Gamma(2.0, 1.0), Beta(2.0, 3.0), Cauchy(), HalfNormal(1.0), Categorical([0.2, 0.5, 0.3]),
        Poisson(3.0), NegativeBinomial(2.0, 0.3), Geometric(0.4), BetaBinomial(5, 1.0, 2.0), DiscreteLaplace(1, 2.0))
    check("total on arbitrary reals; draws in support", ranks, Data.SampledFrom(parents), any_real, seed) do (n, r), d, x, s
        o = OrderStatistic(d, n, r)
        y = rand(Xoshiro(s), o)
        safe_density(o, x) && insupportof(o, y) && isfinite(logdensityof(o, y))
    end
end

###############################################################################
covers!(:AffinePushfwd, :SubspaceLebesgue)
signed_scale = map((s, σ) -> s ? σ : -σ, Data.Booleans(), scale)

@testset "Pushforwards" begin
    parents = Data.SampledFrom((Normal(), Cauchy(), Laplace(), Exponential(), Gamma(2.5), StudentT(3.0), Logistic()))
    check("affine: change of variables, scalar", parents, location, signed_scale, level) do d, μ, σ, u
        z = invsmf(d, u)
        y = σ * z + μ
        r = logdensityof(d, (y - μ) / σ) - log(abs(σ))
        all(a -> approx(logdensityof(a, y), r; rtol = 1e-6, atol = 1e-6),
            (affine((; μ, σ), d), affine((μ = μ, λ = inv(σ)), d)))
    end
    check("affine composes", location, signed_scale, location, signed_scale, reals) do a, b, c, e, x
        f, g = AffineTransform((μ = a, σ = b)), AffineTransform((μ = c, σ = e))
        y = f(g(x))
        approx(inverse(f)(f(x)), x; atol = 1e-9) &&
            approx(logdensityof(affine(f, affine(g, Normal())), y), logdensityof(affine((μ = a + b * c, σ = b * e), Normal()), y); rtol = 1e-6, atol = 1e-6)
    end
    check("affine: change of variables, vector", factor, coords, coords) do L, m, z
        k = size(L, 1)
        μ, x = m[1:k], z[1:k]
        d = Laplace()^k
        y = L * x + μ
        r = logdensityof(d, x) - logdet(L)
        all(a -> approx(logdensityof(a, y), r; rtol = 1e-6, atol = 1e-6), (affine((μ = μ, σ = L), d), affine((μ = μ, λ = inv(L)), d))) &&
            transport_laws(affine((μ = μ, σ = L), d), logistic_std^k, x)
    end
    check("subspace embeddings: basis-invariant relative density", factor, coords, coords) do L, m, z
        k = size(L, 1)
        E = vcat(Matrix(L), ones(1, k))                       # k-dimensional subspace of ℝ^(k+1)
        R = Matrix(LowerTriangular(L))                        # another basis of the same subspace
        a, b = affine((σ = E,), Normal()^k), affine((σ = E * R,), Normal()^k)
        y = E * z[1:k]
        r = logdensityof(Normal()^k, z[1:k]) - (logdensityof(Normal()^k, R \ z[1:k]) - logabsdet(R)[1])
        rootmeasure(a) isa SubspaceLebesgue && approx(MB.logdensity_rel(a, b, y), r; rtol = 1e-5, atol = 1e-5) &&
            !insupportof(a, y + vcat(zeros(k), 1.0))
    end
    check("tvtransform: pushfwd and pullbck undo each other", normals, reals, Data.SampledFrom((TV.asℝ₊, TV.as𝕀, TV.asℝ₋))) do d, x, t
        f = tvtransform(t)
        y, ℓ = TV.transform_and_logjac(t, x)
        invertible(y, ℓ) || return true
        approx(logdensityof(pushfwd(f, d), y), logdensityof(d, x) - ℓ; atol = 1e-5) &&
            approx(logdensityof(pullbck(f, pushfwd(f, d)), x), logdensityof(d, x); atol = 1e-5)
    end
    check("LogNormal, LogitNormal, InverseGamma and Chi are pushforwards", normals, positive(0.5, 20.0), level) do d, k, u
        z = invsmf(d, u)
        y, w = exp(z), LEF.logistic(z)
        g = invsmf(Gamma(k), u)
        approx(logdensityof(LogNormal(μ_log = d.μ, σ_log = d.σ), y), logdensityof(d, z) - z) &&
            (min(w, 1 - w) < 1e-6 || approx(logdensityof(LogitNormal(μ_logit = d.μ, σ_logit = d.σ), w), logdensityof(d, z) - log(w) - log1p(-w); atol = 1e-6)) &&
            approx(logdensityof(InverseGamma(k, 1.0), inv(g)), logdensityof(Gamma(k), g) + 2 * log(g)) &&
            approx(logdensityof(Chi(k), sqrt(g)), logdensityof(ChiSq(k), g) + log(2) + log(g) / 2)
    end
    check("normalize_and_mass separates the mass", normals, scale, reals) do d, m, x
        ν, c = normalize_and_mass(m * d)
        approx(c, m) && approx(logdensityof(ν, x), logdensityof(d, x)) && approx(massof(ν), 1.0)
    end
    check("distproxy has the same log-density", normals, shape, scale, reals, level) do d, k, σ, x, u
        g = Gamma(k, σ)
        y = invsmf(g, u)
        approx(Dists.logpdf(distproxy(d), x), logdensityof(d, x)) && approx(Dists.logpdf(distproxy(g), y), logdensityof(g, y))
    end
end

###############################################################################
covers!(:ScaleFree)
check("ScaleFree is scale invariant and total", scale, scale, any_real) do a, x, y
    # invariance of the measure dx/x: density(a x) * a == density(x)
    approx(logdensityof(ScaleFree(), a * x) + log(a), logdensityof(ScaleFree(), x)) && safe_density(ScaleFree(), y) &&
        rejects_wrong_types(ScaleFree())
end

###############################################################################
covers!(:MarkovChain, :Autoregressive, :InfiniteIID, :InfiniteGaussianProcess)
@testset "Sequential measures" begin
    ar1 = params(a = between(-1.5, 1.5), s = positive(0.1, 5.0), s0 = positive(0.1, 5.0))
    check("MarkovChain is the chain rule", ar1, vectors(reals, 1, 9)) do p, x
        step(y) = Normal(p.a * y, p.s)
        r = logdensityof(Normal(0.0, p.s0), x[1]) + sum(t -> logdensityof(step(x[t - 1]), x[t]), 2:length(x); init = 0.0)
        approx(logdensityof(markov_chain(Normal(0.0, p.s0), step, length(x)), x), r) &&
            approx(logdensityof(markov_chain(step, Normal(0.0, p.s0), length(x)), x), r)
    end
    check("a discrete MarkovChain sums to one", vectors(probability, 3), Data.Integers(1, 6)) do p, n
        d = markov_chain(Bernoulli(p[1]), y -> Bernoulli(y == 1 ? p[2] : p[3]), n)
        approx(sum(c -> densityof(d, [(c >> i) & 1 for i in 0:(n - 1)]), 0:(2^n - 1)), 1.0)
    end
    kernel(p) = c -> Normal(isempty(c) ? 0.0 : p.a * last(c) + 0.1 * sum(c), p.s)
    check("Autoregressive is the chain rule given its prefix", ar1, vectors(reals, 0, 3), vectors(reals, 0, 6)) do p, pre, x
        h = vcat(pre, x)
        r = sum(t -> logdensityof(kernel(p)(h[1:(length(pre) + t - 1)]), x[t]), 1:length(x); init = 0.0)
        approx(logdensityof(autoregressive(kernel(p), pre, length(x)), x), r)
    end
    check("interpolate_kernels mixes the kernels", ar1, ar1, between(0.0, 1.0), vectors(reals, 1, 4), reals) do p, q, λ, c, x
        r = λ * densityof(kernel(p)(c), x) + (1 - λ) * densityof(kernel(q)(c), x)
        approx(densityof(interpolate_kernels(kernel(p), kernel(q), λ)(c), x), r) &&
            approx(densityof(interpolate_kernels(kernel(p), kernel(q), _ -> λ)(c), x), r)
    end
    check("sequential draws and support", ar1, Data.Integers(1, 8), seed, any_real) do p, n, s, x
        all((markov_chain(Normal(0.0, p.s0), y -> Normal(p.a * y, p.s), n), autoregressive(kernel(p), [0.5], n))) do d
            y = rand(Xoshiro(s), d)
            z = copy(y)
            z[end] = x
            length(y) == n && insupportof(d, y) && isfinite(logdensityof(d, y)) && !insupportof(d, vcat(y, 0.0)) &&
                rejects_wrong_types(d) && (isfinite(x) ? isfinite(logdensityof(d, z)) || abs(x) > 1e100 : safe_density(d, z))
        end
    end
    check("InfiniteIID realizations are consistent; projections are powers", normals, seed, vectors(Data.Integers(1, 60), 1, 8)) do d, s, idx
        a, b = rand(Xoshiro(s), InfiniteIID(d)), rand(Xoshiro(s), InfiniteIID(d))
        va = [a[i] for i in idx]
        vb = [b[i] for i in idx]
        proj = project_finite(InfiniteIID(d), idx)
        va == vb && va == reverse([a[i] for i in reverse(idx)]) && proj.distinct_indices[proj.slot_map] == idx &&
            proj.measure == d^length(unique(idx))
    end
    rbf(ℓ, s) = (x, y) -> s^2 * exp(-abs2(x - y) / (2ℓ^2))
    gps = params(ℓ = positive(0.3, 3.0), s = positive(0.3, 3.0))
    check("GP projections are permutation- and marginalization-consistent", gps, vectors(between(-5.0, 5.0), 1, 5), coords) do p, t, z
        ts = unique(t)
        n = length(ts)
        gp = InfiniteGaussianProcess(x -> 0.5x, rbf(p.ℓ, p.s); jitter = 1e-3)
        d = project_finite(gp, ts).measure
        y = z[1:n]
        σ = reverse(1:n)
        approx(logdensityof(d, y), logdensityof(project_finite(gp, ts[σ]).measure, y[σ]); rtol = 1e-5, atol = 1e-5) &&
            isapprox(cov(d)[1:(n - 1), 1:(n - 1)], cov(project_finite(gp, ts[1:(n - 1)]).measure); atol = 1e-8)
    end
    check("GP realizations are functions", gps, vectors(between(-5.0, 5.0), 1, 6), seed) do p, t, s
        f = rand(Xoshiro(s), InfiniteGaussianProcess(zero, rbf(p.ℓ, p.s)))
        y = f.(t)
        all(isfinite, y) && y == f[t] && y == f.(t)
    end
end

###############################################################################
covers!(:Convolution)
@testset "Convolutions" begin
    counts = Data.Integers(0, 8)
    brute(a, b, k; lo = 0) = sum(j -> densityof(a, j) * densityof(b, k - j), lo:(k - lo); init = 0.0)
    check("discrete closed forms equal the brute-force sum", between(0.02, 0.95), counts, counts, vectors(positive(0.3, 8.0), 2), Data.Integers(0, 20)) do p, m, n, r, k
        pairs = ((Binomial(m, p), Binomial(n, p)), (Bernoulli(p), Bernoulli(p)), (Binomial(m, p), Bernoulli(p)),
            (NegativeBinomial(r[1], p), NegativeBinomial(r[2], p)), (Geometric(p), Geometric(p)),
            (NegativeBinomial(r[1], p), Geometric(p)))
        all(((a, b),) -> approx(densityof(convolve(a, b), k), brute(a, b, k)) && approx(densityof(convolve(b, a), k), brute(a, b, k)), pairs)
    end
    check("Skellam convolution equals the brute-force sum", vectors(positive(0.1, 5.0), 4), Data.Integers(-8, 8)) do λ, k
        a, b = Skellam(λ[1], λ[2]), Skellam(λ[3], λ[4])
        approx(densityof(convolve(a, b), k), sum(j -> densityof(a, j) * densityof(b, k - j), -60:60))
    end
    check("Gamma, Exponential and ChiSq equal the quadrature", vectors(positive(1.0, 8.0), 2), positive(0.2, 5.0), positive(0.5, 20.0); examples = min(EXAMPLES, 200)) do k, σ, t
        x = σ * t
        pairs = ((Gamma(k[1], σ), Gamma(k[2], σ)), (Exponential(σ), Exponential(σ)), (Gamma(k[1], σ), Exponential(σ)))
        all(((a, b),) -> approx(densityof(convolve(a, b), x), integrate(y -> densityof(a, y) * densityof(b, x - y), 0.0, x); rtol = 1e-3, atol = 1e-5), pairs) &&
            approx(logdensityof(convolve(ChiSq(k[1]), ChiSq(k[2])), t), logdensityof(ChiSq(k[1] + k[2]), t))
    end
    check("Normal and MvNormal add means and covariances", normals, normals, factor, coords, coords) do a, b, L, m, z
        n = size(L, 1)
        c = convolve(a, b)
        A, B = MvNormal(μ = m[1:n], σ = L), MvNormal(μ = z[1:n], σ = L')
        C = convolve(A, B)
        approx(mean(c), mean(a) + mean(b)) && approx(var(c), var(a) + var(b)) &&
            isapprox(mean(C), mean(A) + mean(B); atol = 1e-8) && isapprox(cov(C), cov(A) + cov(B); rtol = 1e-7)
    end
    check("Dirac shifts", normals, location, location, reals) do d, a, b, x
        convolve(Dirac(a), Dirac(b)) == Dirac(a + b) && approx(logdensityof(convolve(Dirac(a), d), x), logdensityof(d, x - a)) &&
            approx(logdensityof(convolve(d, Dirac(a)), x), logdensityof(d, x - a))
    end
    check("a generic Convolution draws the sum of independent draws", normals, scale, seed) do d, β, s
        c = convolve(d, Exponential(β))
        rng = Xoshiro(s)
        c isa Convolution && rand(Xoshiro(s), c) ≈ rand(rng, d) + rand(rng, Exponential(β))
    end
end
