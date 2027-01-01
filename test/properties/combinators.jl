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
        insupportof(d, y) && isfinite(logdensityof(d, y)) && safe_density(d, x) && wrong_types_are_errors(d)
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

"`w * d`, but with nothing except a density, a mass and an `smf`"
struct OnlySMF{D,M} <: MB.AbstractMeasure
    d::D
    w::Float64
    mass::M
end
OnlySMF(d, w) = OnlySMF(d, w, w)
MB.basemeasure(::OnlySMF) = MB.LebesgueBase()
MB.mspace_elsize(::OnlySMF) = ()
MB.logdensity_def(μ::OnlySMF, x) = log(μ.w) + logdensityof(μ.d, x)
MB.massof(μ::OnlySMF) = μ.mass
MB.smf(μ::OnlySMF, x) = μ.w * smf(μ.d, x)
MB.invsmf(μ::OnlySMF, p::Real) = invsmf(μ.d, p / μ.w)
MB.insupportof(μ::OnlySMF, x) = insupportof(μ.d, x)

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
    check("censoring clamps quantiles", normals, interval, level) do d, (lo, hi), p
        c, clamped = censor(d, lo, hi), x -> clamp(x, lo, hi)
        approx(invsmf(c, p), clamped(invsmf(d, p))) && approx(MB.invcsmf(c, p), clamped(MB.invcsmf(d, p))) &&
            approx(MB.invlogsmf(c, log(p)), clamped(invsmf(d, p))) && approx(MB.invlogcsmf(c, log(p)), clamped(MB.invcsmf(d, p)))
    end
    check("mass between two points of a censored measure, and its inverse", normals, interval, reals, level) do d, (lo, hi), a, u
        c = censor(d, lo, hi)
        room = 1 - smf(c, a)
        x = invsmf(c, a, u * room)
        # At an atom, the mass jumps past the target
        lo ≤ x ≤ hi && (approx(smf(c, a, x), u * room) || (x in (lo, hi) && smf(c, a, x) > u * room)) &&
            approx(smf(c, a, a + 1.0), smf(c, a + 1.0) - smf(c, a))
    end
    check("a censored discrete measure sums to one", positive(0.05, 30.0), Data.Integers(0, 6), Data.Integers(1, 10)) do λ, lo, w
        c = censor(Poisson(λ), lo, lo + w)
        approx(sum(k -> densityof(c, k), lo:(lo + w)), 1.0)
    end
    check("a censored measure needs only an smf, and any mass", normals, positive(0.1, 10.0), interval, any_real) do d, w, (lo, hi), x
        isnan(x) && return true
        c, expected = censor(OnlySMF(d, w), lo, hi), censor(w * d, lo, hi)
        # Above `hi`, the mass is a difference that can lose digits
        all(f -> approx(f(c, x), f(expected, x); rtol = 1e-6), (smf, MB.logsmf)) &&
            all(y -> approx(densityof(c, y), densityof(expected, y); rtol = 1e-6), (x, lo, hi)) &&
            approx(smf(c, hi), w) && MB.csmf(c, x) isa MB.NoSMF && MB.logcsmf(c, x) isa MB.NoSMF
    end
    check("a censored measure with an infinite mass", interval, any_real) do (lo, hi), x
        isnan(x) && return true
        c, below = censor(Lebesgue(), lo, hi), x < lo ? 0.0 : Inf
        smf(c, x) == below && MB.logsmf(c, x) == log(below) && logdensityof(c, lo) == logdensityof(c, hi) == Inf &&
            logdensityof(c, (lo + hi) / 2) == 0
    end
    check("censored draws are in the support, in any precision", Data.Just(Normal()), interval, seed, Data.SampledFrom((Float16, Float32, Float64))) do d, (lo, hi), s, T
        T(lo) < T(hi) || return true
        c, tol = censor(d, lo, hi), max(1e-7, 100 * eps(T))
        xs = [rand(Xoshiro(s + i), T, c) for i in 1:10]
        eltype(xs) == T && all(x -> insupportof(c, x) && isfinite(logdensityof(c, x)), xs) &&
            approx(densityof(c, T(lo)), refcdf(d, lo); rtol = tol, atol = tol) &&
            approx(densityof(c, T(hi)), 1 - refcdf(d, hi); rtol = tol, atol = tol)
    end
    check("censored draws and support", normals, interval, seed, any_real) do d, (lo, hi), s, x
        c = censor(d, lo, hi)
        y = rand(Xoshiro(s), c)
        lo ≤ y ≤ hi && insupportof(c, y) && isfinite(logdensityof(c, y)) && safe_density(c, x) && wrong_types_are_errors(c)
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
    check("For and iid check the length", vectors(normals, 0, 6), vectors(reals, 0, 8)) do ds, x
        # A filtered generator doesn't know its length
        all((For(identity, ds), For(identity, (d for d in ds)), For(identity, (d for d in ds if true)))) do d
            length(x) == length(ds) && return approx(logdensityof(d, x), sum(logdensityof.(ds, x); init = 0.0))
            try
                logdensityof(d, x) == -Inf
            catch e
                e isa ArgumentError
            end
        end
    end
    check("For over any iterators, zipped or side by side", vectors(normals, 0, 6), coords) do ds, z
        n = length(ds)
        x, σs = z[1:n], [0.5 + i for i in 1:n]
        r = sum(i -> logdensityof(affine((σ = σs[i],), ds[i]), x[i]), 1:n; init = 0.0)
        scaled(d, σ) = affine((; σ), d)
        products = (
            For(scaled, ds, σs),
            For(scaled, (d for d in ds), (σ for σ in σs)),
            For(scaled, (d for d in ds), σs),
            For(((d, σ),) -> scaled(d, σ), zip(ds, σs)),
            For(((i, d),) -> scaled(d, σs[i]), enumerate(ds)),
        )
        all(products) do d
            approx(logdensityof(d, x), r) && insupportof(d, x) && approx(massof(d), 1.0) && length(rand(Xoshiro(1), d)) == n
        end
    end
    check("products draw in the given precision", vectors(normals, 1, 4), seed, Data.SampledFrom((Float32, Float64))) do ds, s, T
        n = length(ds)
        products = (For(identity, ds), For(identity, (d for d in ds)), first(ds)^n, affine((μ = 1.5,), first(ds)^n))
        all(d -> eltype(rand(Xoshiro(s), T, d)) == T, products)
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
        insupportof(d, y) && isfinite(logdensityof(d, y)) && safe_density(d, z) && wrong_types_are_errors(d)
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
"Do single draws, draws in Float32 and draws of a power have the right distribution? `levels(xs)` should be uniform."
function draws_are_right(levels, d, s)
    rng = Xoshiro(s)
    return all(looks_uniform ∘ levels, ([rand(rng, d) for _ in 1:DRAWS], [rand(rng, Float32, d) for _ in 1:DRAWS], rand(rng, d^DRAWS)))
end

"""
A uniform value for each of the draws `xs`, if `F` is the CDF of their distribution and `atoms` says how likely each atom is.
The CDF jumps at an atom, so any value in the jump will do.
"""
levels(F, atoms, xs, rng) = [F(x) - (x in keys(atoms) ? rand(rng) * atoms[x] : 0.0) for x in xs]

const signed_scale = map((s, σ) -> s ? σ : -σ, Data.Booleans(), scale)

@testset "Draws" begin
    n, g = Normal(0.5, 1.5), Gamma(2.0, 1.0)
    dry(x) = x < 0 ? 0.0 : 0.3 + 0.7 * smf(g, x)
    both(x) = 0.3 * smf(n, x) + 0.7 * smf(g, x)
    clamped(x) = x < 2 ? smf(n, x) : 1.0
    ends = Dict(-1.0 => smf(n, -1.0), 2.0 => csmf(n, 2.0))
    # A measure, its CDF and its atoms
    cases = Data.SampledFrom((
        (mixture((0.3, 0.7), (n, g)), both, Dict()),
        (mixture([0.3, 0.7], [n, Normal(3.0, 0.2)]), x -> 0.3 * smf(n, x) + 0.7 * smf(Normal(3.0, 0.2), x), Dict()),
        (contaminate(n, g, 0.7), both, Dict()),
        (zero_inflate(g, 0.3), dry, Dict(0.0 => 0.3)),
        (affine((μ = 1.0, σ = 2.0), zero_inflate(g, 0.3)), y -> dry((y - 1) / 2), Dict(1.0 => 0.3)),
        (censor(n, -1.0, 2.0), clamped, ends),
        (affine((λ = 2.0,), censor(n, -1.0, 2.0)), y -> clamped(2y), Dict(-0.5 => ends[-1.0], 1.0 => ends[2.0])),
        (truncated(n, -1.0, 2.0), x -> smf(n, -1.0, x) / smf(n, -1.0, 2.0), Dict()),
        (missing_at_random(n, 0.3), x -> ismissing(x) ? 0.3 : 0.3 + 0.7 * smf(n, x), Dict(missing => 0.3)),
        (0.2 * n, x -> smf(n, x), Dict()),
        (HalfNormal(2.0), x -> 2 * smf(Normal(0.0, 2.0), x) - 1, Dict()),
        (pushfwd(exp, n), y -> smf(n, log(y)), Dict()),
        (pushfwd(inv, g), y -> csmf(g, inv(y)), Dict()),
    ))
    check("measures of numbers", cases, seed; examples = min(EXAMPLES, 26)) do (d, F, atoms), s
        draws_are_right(X -> levels(F, atoms, X, Xoshiro(s)), d, s)
    end

    # A measure, and the distribution of value `t` given all values of the draw `x`
    a, b, σ = 0.9, -0.5, 0.4
    sequences = Data.SampledFrom((
        (markov_chain(Normal(1.0, 2.0), x -> Normal(a * x, σ), 4), (x, t) -> t == 1 ? Normal(1.0, 2.0) : Normal(a * x[t - 1], σ)),
        (autoregressive(h -> Normal(a * h[end] + b * h[end - 1], σ), [2.0, -3.0], 4),
            (x, t) -> (h = [2.0; -3.0; x]; Normal(a * h[t + 1] + b * h[t], σ))),
        (For(t -> Normal(t, 1 / t), 4), (x, t) -> Normal(t, 1 / t)),
        (For((m, s) -> Normal(m, s), [1.0, -1.0], [0.1, 3.0]), (x, t) -> Normal((1.0, -1.0)[t], (0.1, 3.0)[t])),
        (For(m -> Normal(m, 1.0), (m for m in (1.0, 5.0, 2.0))), (x, t) -> Normal((1.0, 5.0, 2.0)[t], 1.0)),
        (productmeasure([n, Normal(3.0, 0.1)]), (x, t) -> (n, Normal(3.0, 0.1))[t]),
        (productmeasure((n, g)), (x, t) -> (n, g)[t]),
        (productmeasure((a = n, b = g)), (x, t) -> (a = n, b = g)[t]),
        (g^3, (x, t) -> g),
        (affine((σ = [2.0 0.0; 1.0 0.5],), Normal()^2), (x, t) -> t == 1 ? Normal(0.0, 2.0) : Normal(x[1] / 2, 0.5)),
        (affine((μ = [1.0, 2.0], λ = [0.5 0.0; -1.0 2.0]), Normal()^2), (x, t) -> t == 1 ? Normal(1.0, 2.0) : Normal(2 + (x[1] - 1) / 2, 0.5)),
    ))
    check("measures of several numbers", sequences, seed; examples = min(EXAMPLES, 22)) do (d, given), s
        all(t -> draws_are_right(X -> [smf(given(x, t), x[t]) for x in X], d, s), eachindex(testvalue(d)))
    end
    check("`rand!` gives the same draws as `rand`", location, signed_scale, seed) do μ, σ, s
        maps = ((μ = μ,), (σ = σ,), (λ = σ,), (μ = μ, σ = σ), (μ = μ, λ = σ), (σ = [σ 0.0; 1.0 2.0],), (μ = [μ, 1.0], λ = [σ 0.0; 1.0 2.0]))
        products = (map(f -> affine(f, Normal()^2), maps)..., For(m -> Normal(m, σ), [μ, 1.0]), For(m -> Normal(m, σ), (m for m in (μ, 1.0))))
        all(d -> rand!(Xoshiro(s), d, zeros(2)) == rand(Xoshiro(s), d), products)
    end
end

###############################################################################
covers!(:Sorted, :OrderStatistic)
const ranks = map((n, t) -> (n, 1 + floor(Int, t * n)), Data.Integers(1, 30), between(0.0, 0.999))
factorial_log(n) = sum(log, 1:n; init = 0.0)
# MeasureBase's transport to `Normal()` can increase or decrease, so these have both kinds
const lines = Data.SampledFrom((
    Normal(1.0, 2.0), Normal(0.0, -1.0), Logistic(), Gumbel(1.0, 2.0), affine((μ = 1.0, σ = -2.0), Gumbel()), Frechet(2.0, 3.0),
    Exponential(), affine((σ = -1.0,), Exponential()), Gamma(2.0), InverseGamma(2.0), InvChiSq(3.0), Weibull(2.0, 3.0), Beta(2.0, 3.0),
    truncated(Normal(), -1.0, 2.0), OrderStatistic(Gumbel(), 3, 1),
))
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
    check("transport from iid Normal", lines, Data.Integers(1, 6), coords) do d, n, z
        transport_laws(Sorted(d, n), Normal()^n, 0.6 .* z[1:n]; rtol = 1e-3, atol = 1e-3)
    end
    check("transports of batches", lines, Data.Integers(1, 6), seed) do d, n, s
        to, from = transport_to(StdUniform()^n, Sorted(d, n)), transport_to(Sorted(d, n), StdUniform()^n)
        X = rand(Xoshiro(s), Sorted(d, n)^4)
        U = to.(X)
        issorted(from(U[1])) && approx(to.(from.(U)), U; rtol = 1e-6) && approx(U, map(x -> to(collect(x)), X))
    end
    check("each element of a draw is an order statistic", lines, Data.Integers(1, 5), seed; examples = min(EXAMPLES, 10)) do d, n, s
        all(r -> draws_are_right(X -> [smf(OrderStatistic(d, n, r), x[r]) for x in X], Sorted(d, n), s), 1:n)
    end
    check("draws are sorted", normals, Data.Integers(0, 8), seed) do d, n, s
        x = rand(Xoshiro(s), Sorted(d, n))
        issorted(x) && length(x) == n && insupportof(Sorted(d, n), x) && wrong_types_are_errors(Sorted(d, n))
    end
end

@testset "OrderStatistic" begin
    counting = Data.SampledFrom((Poisson(3.0), Binomial(10, 0.3), Geometric(0.3), DiscreteLaplace(1, 2.0), Categorical([0.2, 0.5, 0.3])))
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
    check("draws have the right distribution", ranks, lines, seed; examples = min(EXAMPLES, 20)) do (n, r), d, s
        o = OrderStatistic(d, n, r)
        draws_are_right(X -> [smf(o, x) for x in X], o, s)
    end
    check("discrete: draws have the right distribution", ranks, counting, seed; examples = min(EXAMPLES, 10)) do (n, r), d, s
        o = OrderStatistic(d, n, r)
        draws_are_right(X -> discrete_levels(o, X, Xoshiro(s)), o, s)
    end
    check("the transport to StdUniform is the CDF", ranks, lines, level) do (n, r), d, u
        o = OrderStatistic(d, n, r)
        x = invsmf(o, u)
        approx(transport_to(StdUniform(), o, x), smf(o, x); rtol = 1e-9) && approx(transport_to(o, StdUniform(), u), x; rtol = 1e-6)
    end
    check("transport from Normal", ranks, lines, zscore) do (n, r), d, z
        o = OrderStatistic(d, n, r)
        f = transport_to(o, Normal())
        y, ladj = COV.with_logabsdet_jacobian(f, z)
        approx(inverse(f)(y), z; rtol = 1e-4, atol = 1e-4) && approx(ladj, log(abs(ForwardDiff.derivative(f, z))); rtol = 1e-4, atol = 1e-4)
    end
    check("both log tails are those of Beta, however small", ranks, Data.SampledFrom((Exponential(), Logistic())), between(-600.0, 600.0)) do (n, r), d, x
        o, B = OrderStatistic(d, n, r), Beta(r, n - r + 1)
        insupportof(d, x) || return true
        lp, lq = MB.logsmf(d, x), MB.logcsmf(d, x)
        # To first order, P(X₍ᵣ₎ ≤ x) is binomial(n, r) pʳ if p is small, and the same for the upper tail
        lower = factorial_log(n) - factorial_log(r) - factorial_log(n - r) + r * lp
        upper = factorial_log(n) - factorial_log(r - 1) - factorial_log(n - r + 1) + (n - r + 1) * lq
        (lp > -22 || approx(MB.logsmf(o, x), lower; rtol = 1e-9)) && (lq > -22 || approx(MB.logcsmf(o, x), upper; rtol = 1e-9)) &&
            (min(lp, lq) < -22 || approx(MB.logsmf(o, x), log(smf(B, exp(lp))); rtol = 1e-6))
    end
    check("log quantiles undo the log tails", ranks, normals, between(-500.0, -1e-3)) do (n, r), d, lp
        o = OrderStatistic(d, n, r)
        approx(MB.logsmf(o, MB.invlogsmf(o, lp)), lp; rtol = 1e-6) && approx(MB.logcsmf(o, MB.invlogcsmf(o, lp)), lp; rtol = 1e-6)
    end
    check("the density is the derivative of the CDF", ranks, normals, zscore) do (n, r), d, z
        o, x = OrderStatistic(d, n, r), invsmf(d, refcdf(Normal(), z))
        ∂(F) = ForwardDiff.derivative(F, x)
        f = densityof(o, x)
        approx(∂(x -> smf(o, x)), f; rtol = 1e-6) && approx(∂(x -> MB.csmf(o, x)), -f; rtol = 1e-6) &&
            approx(∂(x -> MB.logsmf(o, x)), f / smf(o, x); rtol = 1e-6)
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
    large_ranks = map((n, t) -> (n, 1 + floor(Int, t * n)), Data.Integers(1, 2000), between(0.0, 0.999))
    check("discrete: derivatives, for large samples too", large_ranks, between(0.05, 0.95), Data.Integers(0, 1)) do (n, r), p, k
        f(p) = logdensityof(OrderStatistic(Bernoulli(p), n, r), k)
        # P(X₍ᵣ₎ = 1) = P(at least n - r + 1 ones), whose derivative is the density of Beta(n - r + 1, r)
        ones = Beta(n - r + 1, r)
        P = k == 1 ? smf(ones, p) : MB.csmf(ones, p)
        P > 1e-280 || return true
        g = (k == 1 ? 1 : -1) * exp(logdensityof(ones, p) - log(P))
        y = f(ForwardDiff.Dual(p, 1.0))
        approx(f(p), log(P); rtol = 1e-6) && approx(ForwardDiff.value(y), f(p)) && approx(only(ForwardDiff.partials(y)), g; rtol = 1e-6)
    end
    discrete_tail_laws("discrete: ", map(((n, r), d) -> (OrderStatistic(d, n, r),), ranks, counting))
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
    # Atoms at arbitrary points, because `σ * z + μ` and its inverse both round
    with_atoms = map((d, (lo, hi), w) -> (d, lo, hi, w), normals, interval, probability)
    check("affine: atoms and CDF of a censored measure", with_atoms, location, signed_scale, reals) do (d, lo, hi, _), μ, σ, x
        a, F = affine((; μ, σ), censor(d, lo, hi)), z -> refcdf(d, z)
        at_lo, at_hi, y = σ * lo + μ, σ * hi + μ, σ * x + μ
        min(abs(at_lo - at_hi), abs(y - at_lo), abs(y - at_hi)) > 1e-6 || return true
        P(z) = z < lo ? 0.0 : z ≥ hi ? 1.0 : F(z)
        approx(densityof(a, at_lo), F(lo)) && approx(densityof(a, at_hi), 1 - F(hi)) &&
            approx(smf(a, y), σ > 0 ? P(x) : 1 - P(x)) &&
            approx(smf(a, at_lo), σ > 0 ? F(lo) : 1.0) && approx(smf(a, at_hi), σ > 0 ? 1.0 : 1 - F(hi))
    end
    check("affine: CDF of a counting measure sums the density", positive(0.1, 20.0), location, signed_scale, Data.Integers(0, 30)) do λ, μ, σ, k
        a = affine((; μ, σ), Poisson(λ))
        y = σ * k + μ
        F = sum(j -> densityof(Poisson(λ), j), σ > 0 ? (0:k) : (k:200))
        approx(smf(a, y), F) && approx(densityof(a, y), densityof(Poisson(λ), k)) &&
            approx(smf(a, y) - smf(a, before(y)), densityof(a, y))
    end
    check("affine: mass between two points of a censored measure, and its inverse", with_atoms, location, signed_scale, reals, Data.Integers(0, 2), level) do (d, lo, hi, _), μ, σ, z, at, u
        f, c = AffineTransform((; μ, σ)), censor(d, lo, hi)
        a, from = affine(f, c), f((lo, hi, z)[at + 1])
        t = u * (1 - smf(a, from))
        x = invsmf(a, from, t)
        ends = minmax(f(lo), f(hi))
        t < 1e-9 || (ends[1] ≤ x ≤ ends[2] && (approx(smf(a, from, x), t) || (x in ends && smf(a, from, x) > t)))
    end
    check("affine: a parent with only an smf, and any mass", normals, positive(0.1, 10.0), location, signed_scale, reals, level) do d, w, μ, σ, x, u
        expected = affine((; μ, σ), w * d)
        # A small mass above a point has lost digits, as the difference of the total mass and the one below
        same(a, f, y) = approx(f(a, y), f(expected, y); rtol = 1e-6, atol = 1e-14 * w)
        logs(a, x) = approx(exp(MB.logsmf(a, x)), smf(expected, x); rtol = 1e-6, atol = 1e-14 * w)
        a = affine((; μ, σ), OnlySMF(d, w))
        same(a, smf, x) && logs(a, x) && same(a, invsmf, u * w) || return false
        unknown = affine((; μ, σ), OnlySMF(d, w, MB.UnknownMass()))
        # A decreasing function moves the lower tail of the parent up, where the upper one isn't known without the mass
        σ > 0 && return same(unknown, smf, x) && same(unknown, invsmf, u * w) && MB.csmf(a, x) isa MB.NoSMF
        return same(a, MB.csmf, x) && same(unknown, MB.csmf, x) && same(unknown, MB.invcsmf, u * w) &&
               smf(unknown, x) isa MB.NoSMF && MB.logsmf(unknown, x) isa MB.NoSMF && invsmf(unknown, u * w) isa MB.NoSMFInverse
    end
    check("affine: Lebesgue measures", location, signed_scale, reals, positive(1e-3, 10.0)) do μ, σ, x, w
        a = affine((; μ, σ), Lebesgue())
        approx(smf(a, x, x + w), w / abs(σ)) && approx(smf(a, x + w) - smf(a, x), w / abs(σ)) &&
            approx(invsmf(a, smf(a, x)), x) && !(0 ≤ smf(a, x) < Inf && MB.csmf(a, x) isa Real && MB.csmf(a, x) < Inf)
    end
    counting = Data.SampledFrom((Poisson(3.0), Binomial(10, 0.3), Geometric(0.3), Bernoulli(0.2)))
    discrete_tail_laws("affine: ", map(counting, location, signed_scale) do d, μ, σ
        (affine((; μ, σ), d), affine((μ = μ, λ = inv(σ)), d))
    end)
    discrete_tail_laws("affine, on the integers: ", map((d, μ, σ) -> (affine((; μ, σ), d),), counting, Data.Integers(-5, 5), Data.SampledFrom((-1, 1))))
    check("affine: the quantile of a counting measure is the first point that reaches it", counting, location, signed_scale, between(1e-6, 1 - 1e-6), Data.Integers(0, 8), level) do d, μ, σ, p, j, u
        a = affine((; μ, σ), d)
        σ < 0 && d isa Union{Binomial,Bernoulli} && j > 1 && return true
        first_reaching(F, x, t) = F(x) ≥ t - 1e-9 && F(x - abs(σ)) < t + 1e-9
        from = σ * j + μ
        x = invsmf(a, from, u * (1 - smf(a, from)))
        first_reaching(x -> smf(a, x), invsmf(a, p), p) && first_reaching(x -> smf(a, x) - smf(a, from), x, u * (1 - smf(a, from)))
    end
    check("affine: a shift or scale by a number acts on each coordinate", normals, Data.Integers(1, 5), location, signed_scale, coords, seed) do d, n, μ, σ, z, s
        f, x = AffineTransform((; μ, σ)), z[1:n]
        all((((μ = μ,), 1.0, μ), ((σ = σ,), σ, 0.0), ((; μ, σ), σ, μ), ((μ = μ, λ = inv(σ)), σ, μ))) do (pars, scale, shift)
            a, one = affine(pars, d^n), affine((μ = shift, σ = scale), d)
            y = scale .* x .+ shift
            approx(logdensityof(a, y), logdensityof(one^n, y); rtol = 1e-6, atol = 1e-6) &&
                approx(rand(Xoshiro(s), a), scale .* rand(Xoshiro(s), d^n) .+ shift) && transport_laws(a, Normal()^n, 0.5 .* z[1:n])
        end
    end
    check("affine: a dual number gives the plain value, and a finite derivative", with_atoms, location, signed_scale, reals, Data.Integers(0, 10)) do (d, lo, hi, _), μ, σ, x, k
        plain(m, y) = (a = affine((; μ, σ), m); (smf(a, y), logdensityof(a, y)))
        ε = ForwardDiff.Dual(0.0, 1.0)
        c = censor(d, lo, hi)
        all(((c, lo), (c, hi), (c, x), (Poisson(3.0), k), (Poisson(3.0), x))) do (m, z)
            y = σ * z + μ
            duals = ((affine((; μ, σ), m), y + ε), (affine((μ = μ + ε, σ = σ), m), y), (affine((μ = μ, σ = σ + ε), m), y))
            all(duals) do (a, y′)
                v = (smf(a, y′), logdensityof(a, y′))
                all(approx.(ForwardDiff.value.(v), plain(m, y))) && all(u -> all(!isnan, ForwardDiff.partials(u)), v)
            end
        end
    end
    check("affine: draws are in the support", with_atoms, location, signed_scale, seed, Data.SampledFrom((Float32, Float64))) do (d, lo, hi, w), μ, σ, s, T
        all((censor(d, lo, hi), mixture((w, 1 - w), (Dirac(lo), d)), Poisson(hi - lo))) do m
            a = affine((; μ, σ), m)
            x = rand(Xoshiro(s), T, a)
            insupportof(a, x) && isfinite(logdensityof(a, x))
        end
    end
    check("the image of a prior isn't the predictive", concentrations, seed) do α, s
        μ = pushfwd(Categorical, Dirichlet(α))
        rand(Xoshiro(s), μ) isa Categorical && rand(Xoshiro(s), Dirichlet(α) ▷ Categorical) isa Integer
    end
    # An affine map can act on the result of a combinator, or on what goes into it. Each of these gets a function `A` of
    # measures, and the function `f` of their points.
    @noinline uninferred(x) = Ref{Any}(x)[]
    through = Data.SampledFrom((
        (A, f) -> mixture((0.3, 0.7), (A(Normal()), A(Exponential()))),
        (A, f) -> mixture((0.3, 0.7), (A(Normal()^2), A(Normal(1.0, 2.0)^2))),
        (A, f) -> contaminate(A(Gamma(2.0)), Dirac(f(0.0)), 0.3),
        (A, f) -> contaminate(A(Poisson(3.0)), Dirac(f(0)), 0.3),
        (A, f) -> contaminate(A(Normal()^2), Dirac(f([0.5, 1.0])), 0.3),
        (A, f) -> censor(A(Normal(0.5, 1.5)), minmax(f(-1.0), f(2.0))...),
        (A, f) -> 2.0 * censor(A(Poisson(3.0)), minmax(f(1.0), f(5.0))...),
        (A, f) -> OrderStatistic(censor(A(Normal()), minmax(f(-1.0), f(0.5))...), 3, f(1.0) > f(0.0) ? 1 : 3),
        (A, f) -> contaminate(A(Gamma(2.0)), Dirac(f(0.0)), 0.3)^3,
        (A, f) -> productmeasure((A(Normal()), A(Gamma(2.0)), A(Poisson(2.0)))),
        (A, f) -> productmeasure([A(Normal()), A(Gamma(2.0)), A(Geometric(0.3))]),
        (A, f) -> For(x -> A(Normal(x, 1.0)), [0.1, 0.2, 0.3]),
        (A, f) -> For(x -> uninferred(A(Normal(x, 1.0))), [0.1, 0.2, 0.3]),
        (A, f) -> For(x -> contaminate(A(Gamma(x)), Dirac(f(0.0)), 0.3), [1.1, 2.2, 3.3]),
        (A, f) -> For(i -> i == 1 ? A(Normal()) : A(Gamma(2.0)), 3),
        (A, f) -> markov_chain(y -> uninferred(A(Normal(inverse(f)(y), 1.0))), A(Normal()), 3),
        (A, f) -> markov_chain(y -> contaminate(A(Normal(inverse(f)(y), 1.0)), Dirac(f(0.0)), 0.3), A(Normal()), 4),
        (A, f) -> autoregressive(ys -> uninferred(A(Normal(isempty(ys) ? 0.0 : inverse(f)(last(ys)), 1.0))), Float64[], 3),
        (A, f) -> A(Dirac(2.0)),
        (A, f) -> A(MvNormal(σ = [2.0 0.3; -0.4 1.5])),
        (A, f) -> A(MvNormal(σ = [2.0 0.3; -0.4 1.5; 0.5 0.5])),
    ))
    affine_params = map((μ, σ, form) -> form == 1 ? (; σ) : form == 2 ? (; μ) : form == 3 ? (; μ, σ) : (; μ, λ = inv(σ)), location, signed_scale, Data.Integers(1, 4))
    check("affine maps go through combinators", through, affine_params, seed) do combine, par, s
        f = AffineTransform(par)
        outside, inside = affine(f, combine(identity, identity)), combine(d -> affine(f, d), f)
        y = f(rand(Xoshiro(s), combine(identity, identity)))
        ℓ = logdensityof(inside, y)
        ℓ > -Inf && approx(logdensityof(outside, y), ℓ; atol = 1e-6) && insupportof(outside, y) &&
            logdensityof(outside, rand(Xoshiro(s), outside)) > -Inf
    end
    check("affine maps of a posterior", affine_params, seed) do par, s
        f, prior = AffineTransform(par), zero_inflate(Normal(), 0.3)
        z = rand(Xoshiro(s), prior)
        ℓ = MB.logfuncdensity(x -> -abs2(x - 1))
        approx(logdensityof(affine(f, mintegrate(ℓ, prior)), f(z)), logdensityof(affine(f, prior), f(z)) - abs2(z - 1))
    end
    slope(p) = haskey(p, :λ) ? inv(p.λ) : get(p, :σ, 1.0)
    check("affine maps of affine maps", through, affine_params, affine_params, seed) do combine, p, q, s
        f, g, d = AffineTransform(p), AffineTransform(q), combine(identity, identity)
        h = AffineTransform((μ = f(g(0.0)), σ = slope(p) * slope(q)))
        nested, combined = affine(f, affine(g, d)), affine(h, d)
        z = rand(Xoshiro(s), d)
        y, w = f(g(z)), h(z)
        # An atom's two images can differ by a few ulps. At a neighboring
        # point we might get zero mass or the density of a continuous part.
        all(approx.(y, w)) || return false
        d isa Dirac && return nested == Dirac(y) && combined == Dirac(w)
        ℓ = logdensityof(nested, y)
        ℓ > -Inf && approx(ℓ, logdensityof(combined, w); atol = 1e-6) &&
            logdensityof(nested, rand(Xoshiro(s), nested)) > -Inf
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
    # Measures on vectors with three coordinates
    without_atoms = Data.SampledFrom((
        MvNormal(σ = [2.0 0.3 0.1; -0.4 1.5 0.2; 0.3 0.0 0.8]),
        2.0 * MvStudentT(ν = 3.0, σ = [2.0 0.3 0.1; -0.4 1.5 0.2; 0.3 0.0 0.8]),
        mixture((0.3, 0.7), (Normal()^3, MvNormal(σ = [2.0 0.3 0.1; -0.4 1.5 0.2; 0.3 0.0 0.8]))),
        For(x -> uninferred(Normal(x, 1.0)), [0.1, 0.2, 0.3]),
        For(i -> i == 1 ? Normal() : StudentT(3.0), 3),
        markov_chain(x -> uninferred(Normal(x, 1.0)), Normal(), 3),
        autoregressive(xs -> Normal(isempty(xs) ? 0.0 : last(xs), 1.0), Float64[], 3),
        Sorted(Normal(), 3),
    ))
    with_only_atoms = Data.SampledFrom((
        Poisson(2.0)^3, productmeasure([Poisson(2.0), Geometric(0.3), Binomial(5, 0.4)]), For(i -> Poisson(i), 3),
        markov_chain(k -> Poisson(k + 1.0), Poisson(2.0), 3), zero_inflate(Poisson(2.0), 0.3)^3,
    ))
    dense = map(u -> tril_factor(3, u) * tril_factor(3, reverse(u))', vectors(between(-0.8, 0.8), 6))
    # The same linear map, as different types of arrays and parameters
    square_maps = map((A, form) -> (
            form == 1 ? (σ = A,) : form == 2 ? (λ = inv(A),) : form == 3 ? (σ = lu(A),) : form == 4 ? (σ = LowerTriangular(A),) :
            form == 5 ? (λ = UpperTriangular(A),) : form == 6 ? (σ = Tridiagonal(A),) : (σ = Diagonal(A),)
        ), dense, Data.Integers(1, 7))
    linear(par) = haskey(par, :σ) ? Matrix(par.σ) : inv(Matrix(par.λ))
    check("affine: matrices and measures without atoms", without_atoms, square_maps, vectors(reals, 3), seed) do d, par, μ, s
        A, x = linear(par), rand(Xoshiro(s), d)
        cond(A) < 1e4 || return true
        a = affine((; μ, par...), d)
        r = logdensityof(d, x) - logabsdet(A)[1]
        y = A * x + μ
        # `Sorted` has its edge at ties
        d isa Sorted && minimum(diff(x)) < 1e-6 && return true
        approx(logdensityof(a, y), r; atol = 1e-6) && approx(logdensityof(affine(par, d), A * x), r; atol = 1e-6) &&
            approx(logdensities(a, eachcol([y y]))[2], r; atol = 1e-6)
    end
    check("affine: matrices and measures with only atoms", with_only_atoms, square_maps, vectors(reals, 3), seed) do d, par, μ, s
        A, x = linear(par), rand(Xoshiro(s), d)
        cond(A) < 1e4 || return true
        a = affine((; μ, par...), d)
        ys = rand(Xoshiro(s), a^3)
        approx(logdensityof(a, A * x + μ), logdensityof(d, x)) && insupportof(a, A * x + μ) && !insupportof(a, A * (x .+ 0.1) + μ) &&
            all(y -> logdensityof(a, y) > -Inf, ys) && all(>(-Inf), logdensities(a, ys))
    end
    check("affine: diagonal matrices and measures with atoms", vectors(signed_scale, 3), vectors(reals, 3), seed) do σ, μ, s
        d = productmeasure([zero_inflate(Normal(), 0.5), Poisson(2.0), Gamma(2.0)])
        x = rand(Xoshiro(s), d)
        y = σ .* x .+ μ
        r = logdensityof(productmeasure([affine((μ = μ[i], σ = σ[i]), marginals(d)[i]) for i in 1:3]), y)
        approx(logdensityof(affine((; μ, σ = Diagonal(σ)), d), y), r) && approx(logdensityof(affine((; μ, λ = inv(Diagonal(σ))), d), y), r) &&
            approx(logdensityof(affine((; μ,), d), x + μ), logdensityof(d, x))
    end
    @testset "affine: a line where only one coordinate has an atom has no volume" begin
        d = affine((σ = [2.0 0.3; -0.4 1.5],), zero_inflate(Normal(), 0.5)^2)
        @test logdensityof(d, [2.0, -0.4] .* 0.7 .+ [0.3, 1.5] .* 0.2) > -Inf
        @test logdensityof(d, [0.0, 0.0]) ≈ 2 * log(0.5)
        @test_throws ArgumentError logdensityof(d, [2.0, -0.4] .* 0.7)
        @test affine((σ = [2.0 0.3; -0.4 1.5],), Dirac([1.0, 2.0])) == Dirac([2.0 0.3; -0.4 1.5] * [1.0, 2.0])
        # It isn't known how a scale changes the reference measure of the simplex
        @test_throws ArgumentError logdensityof(affine((σ = 2.0,), Dirichlet([1.0, 2.0])), [0.6, 1.4])
        @test logdensityof(affine((σ = 0.0,), Normal()), 0.0) == -Inf
    end
    check("affine: tall matrices compose", dense, vectors(reals, 4), seed) do A, μ, s
        E = [1.0 0.2 0.3; 0.4 1.0 -0.2; 0.1 0.5 1.0; -0.3 0.2 0.6]
        cond(A) < 1e4 || return true
        d = Normal()^3
        once = affine((; μ, σ = E * A), d)
        y = rand(Xoshiro(s), once)
        G = [A; 0.1 0.2 0.3]                   # from the plane in four dimensions to another one
        B = [2.0 0.0 0.1 0.3; 0.2 1.0 0.0 0.0; 0.0 0.4 1.5 0.0; 0.3 0.1 0.0 1.0]
        z = rand(Xoshiro(s), d)
        approx(logdensityof(affine((; μ, σ = E), affine((σ = A,), d)), y), logdensityof(once, y); atol = 1e-6) &&
            approx(logdensityof(affine((; μ, σ = B), affine((σ = G,), d)), B * G * z + μ), logdensityof(affine((; μ, σ = B * G), d), B * G * z + μ); atol = 1e-6)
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
        wrong_types_are_errors(ScaleFree())
end

###############################################################################
covers!(:MarkovChain, :InfiniteMarkovChain, :Autoregressive, :InfiniteIID, :InfiniteGaussianProcess)
@testset "Sequential measures" begin
    ar1 = params(a = between(-1.5, 1.5), s = positive(0.1, 5.0), s0 = positive(0.1, 5.0))
    check("MarkovChain is the chain rule", ar1, vectors(reals, 1, 9)) do p, x
        step(y) = Normal(p.a * y, p.s)
        r = logdensityof(Normal(0.0, p.s0), x[1]) + sum(t -> logdensityof(step(x[t - 1]), x[t]), 2:length(x); init = 0.0)
        approx(logdensityof(markov_chain(Normal(0.0, p.s0), step, length(x)), x), r) &&
            approx(logdensityof(markov_chain(step, Normal(0.0, p.s0), length(x)), x), r)
    end
    check("a replayed prefix follows the finite Markov chain", ar1, seed, Data.Integers(1, 16)) do p, s, n
        mc = markov_chain(y -> Normal(p.a * y, p.s), Normal(0.0, p.s0))
        path = rand(Xoshiro(s), mc)
        finite = project_finite(mc, 1:n).measure
        child = Xoshiro(rand(Xoshiro(s), UInt64))
        xs = rand(child, finite)
        path[n] == last(xs) && first(path, n) == xs && path[1:n] == xs
    end
    check("a discrete MarkovChain sums to one", vectors(probability, 3), Data.Integers(1, 6)) do p, n
        d = markov_chain(Bernoulli(p[1]), y -> Bernoulli(y == 1 ? p[2] : p[3]), n)
        approx(sum(c -> densityof(d, [(c >> i) & 1 for i in 0:(n - 1)]), 0:(2^n - 1)), 1.0)
    end
    # Kernels that return different measures, masses and supports for different states
    kinds = (x -> Bernoulli(0.3), x -> Dirac(x), x -> 2 * Bernoulli(0.6), x -> Dirac(1 - x))
    switching = map((a, b) -> (kinds[a], kinds[b]), Data.Integers(1, 4), Data.Integers(1, 4))
    check("a known mass is the sum of the density", switching, probability, Data.Integers(1, 5)) do (k0, k1), p, n
        k(x) = x == 0 ? k0(x) : k1(x)
        all((markov_chain(Bernoulli(p), k, n), autoregressive(xs -> k(last(xs)), [1], n))) do d
            m = massof(d)
            m isa MB.AbstractUnknownMass || approx(MB.asnonstatic(m), sum(c -> densityof(d, [(c >> i) & 1 for i in 0:(n - 1)]), 0:(2^n - 1)))
        end
    end
    check("relative densities of steps with different reference measures", reals, vectors(reals, 1, 5), Data.Booleans()) do c, x, stay
        sticky(y) = y ≥ c ? Normal(y, 1.0) : Dirac(y)
        xs = accumulate((y, z) -> stay && y < c ? y : z, x)
        stuck = any(t -> xs[t] < c, 1:(length(xs) - 1))
        path = all(t -> xs[t] ≥ c || xs[t + 1] == xs[t], 1:(length(xs) - 1))
        # A step with an atom has no density relative to Lebesgue measure
        all((markov_chain(Normal(), sticky, length(xs)), autoregressive(h -> length(h) == 1 ? Normal() : sticky(last(h)), [0.0], length(xs)))) do d
            ℓ = MB.logdensity_rel(d, Lebesgue()^length(xs), xs)
            path ? (stuck ? ℓ == Inf : approx(ℓ, logdensityof(d, xs))) : ℓ == -Inf
        end
    end
    windows = params(a = between(-2.0, 2.0), w = positive(0.1, 5.0))
    check("transforms of trajectories follow the support", windows, Data.Integers(1, 5), vectors(between(-3.0, 3.0), 5)) do p, n, z
        near(y) = affine((μ = p.a * y, σ = p.w), Uniform())
        above(y) = affine((μ = y,), Exponential(p.w))
        all((markov_chain(Normal(), near, n), markov_chain(Uniform(), above, n), autoregressive(h -> near(sum(h)), [0.5], n))) do d
            bijection_laws(as(d), z[1:n]; d)
        end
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
                wrong_types_are_errors(d) && (isfinite(x) ? isfinite(logdensityof(d, z)) || abs(x) > 1e100 : safe_density(d, z))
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
    check("GP realizations have the variance of their projections", positive(0.1, 3.0), positive(1e-3, 3.0), seed) do s, jitter, r
        # The same random numbers give the same draw, up to its standard deviation
        z(gp) = rand(Xoshiro(r), gp)[0.0] / sqrt(only(cov(project_finite(gp, [0.0]).measure)))
        gp(s, jitter) = InfiniteGaussianProcess(zero, (x, y) -> s^2 * (x == y); jitter)
        approx(z(gp(s, jitter)), z(gp(1.0, 0.0)))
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
        a, b, c = Skellam(λ[1], λ[2]), Skellam(λ[3], λ[4]), Poisson(λ[3])
        all(((a, b), (a, c), (c, a))) do (a, b)
            d = convolve(a, b)
            d isa Skellam && approx(densityof(d, k), sum(j -> densityof(a, j) * densityof(b, k - j), -60:60))
        end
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
