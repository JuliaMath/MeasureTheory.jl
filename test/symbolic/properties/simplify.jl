# Laws of the measure algebra: simplified measures have the mass and the density they had before,
# posteriors satisfy Bayes' rule, and what is said about a measure without numbers is true.

import Distributions as Dists
using MeasureTheory: Dirichlet, Multinomial, MvNormal

const weight = Data.SampledFrom((0.5, 1.0, 2.0, 1, 3))
const small_location = between(-2.0, 2.0)
const small_scale = positive(0.3, 3.0)

"A random measure on numbers, not always a probability"
const numbers_measures = Data.recursive(
    map((μ, σ) -> tosym(Normal(; μ, σ)), small_location, small_scale) | map(β -> tosym(Exponential(; β)), small_scale) |
        map(λ -> tosym(Gamma(; k = 2.0, λ)), small_scale) | Data.Just(tosym(Lebesgue())) | map(DiracTerm, small_location);
    max_layers = 3,
) do m
    map(Scale, weight, m) | map(LogWeight, small_location, m) | map(Normalize, m) |
        map((c, m) -> LogWeight(@λ(x -> -c * x^2), m), small_scale, m)
end
const factors = vectors(numbers_measures, 1, 3)
const point = small_location | Data.SampledFrom([0.0, 0.5, 1.0])

"The mass of a measure as the package computes it, or `nothing`"
known_mass(m) = number(() -> massof(materialize(m)))
"The value of a term, or `nothing` if it isn't a number"
known(term) = number(() -> materialize(term))
number(f) = (x = outcome(f); x isa Real ? float(MeasureBase.asnonstatic(x)) : nothing)
"Two answers agree unless one of them is unknown"
compatible(a, b) = a === nothing || b === nothing || agree(a, b)
density(m, x) = outcome(() -> Float64(logdensityof(materialize(m), x)))

@testset "Simplification" begin
    check("keeps the density of a measure on numbers", numbers_measures, point; examples = 4 * EXAMPLES) do m, x
        agree(density(simplify(m), x), density(m, x))
    end
    mix_weight = Data.SampledFrom((0.0, 0.5, 1.0, 2.0))
    mix_part = map((μ, σ) -> tosym(Normal(; μ, σ)), small_location, small_scale) |
        map(β -> tosym(Exponential(; β)), small_scale) |
        Data.Just(tosym(Poisson(1.0))) |
        map(DiracTerm, Data.SampledFrom((0.0, 1.0, -1.0)))
    mix_point = Data.SampledFrom((0.0, 0, 1, 0.5, -1.0, 1.5))
    check("keeps the density of mixtures including zero weights",
          mix_weight, mix_part, mix_weight, mix_part, mix_point; examples = 4 * EXAMPLES) do w1, m1, w2, m2, x
        m = Superpose(Scale(w1, m1), Scale(w2, m2))
        d = density(m, x)
        agree(density(simplify(m), x), d) && agree(density(simplify(simplify(m)), x), d)
    end
    check("keeps the density of a product", factors, vectors(point, 3); examples = 4 * EXAMPLES) do fs, xs
        m, x = Product(fs), Tuple(xs[eachindex(fs)])
        agree(density(simplify(m), x), density(m, x))
    end
    check("keeps the mass", numbers_measures | map(Product, factors); examples = 4 * EXAMPLES) do m
        mass = known_mass(m)
        compatible(known(simplify(Mass(m))), mass) && compatible(known_mass(simplify(m)), mass) &&
            compatible(known(simplify(LogMass(m))), mass === nothing ? nothing : log(mass))
    end
    check("knows a probability measure", numbers_measures | map(Product, factors); examples = 4 * EXAMPLES) do m
        mass, answer = known_mass(m), is_probability(m)
        mass === nothing || answer === nothing || answer === (mass ≈ 1)
    end
    check("a marginal has the density of a factor, and the mass of the product", factors, point, Data.Integers(1, 3); examples = 4 * EXAMPLES) do fs, x, k
        k <= length(fs) || return true
        simplified = simplify(marginal(Product(fs), k))
        others = map(known_mass, fs[setdiff(eachindex(fs), k)])
        d = density(fs[k], x)
        (nothing in others || d isa Type) && return true
        # Zero times infinity is zero
        mass = 0.0 in others ? 0.0 : prod(others; init = 1.0)
        agree(density(simplified, x), mass == 0 ? -Inf : log(mass) + d)
    end
    check("marginals by name and by position agree", factors, point, Data.Integers(1, 3)) do fs, x, k
        k <= length(fs) || return true
        names = (:a, :b, :c)[eachindex(fs)]
        named, tuple = NamedProduct(names, fs), Product(fs)
        by_field = simplify(SymPushforward(@λ(r -> symfield(r, names[k])), named))
        d = density(simplify(marginal(tuple, k)), x)
        agree(density(simplify(marginal(named, names[k])), x), d) && agree(density(by_field, x), d)
    end
end

###############################################################################
# Conditioning

# A joint distribution, with generators for its parameters, `x`, and `y`
const JOINTS = [
    ("Beta and Binomial", (a, b, n) -> Joint(Beta(a, b), @λ(p -> Binomial(n, p))), (shape, shape, Data.Integers(1, 9)), probability, Data.Integers(0, 9)),
    ("Normal and Normal", (m, s, t) -> Joint(Normal(m, s), @λ(x -> Normal(x, t))), (small_location, small_scale, small_scale), small_location, small_location),
    ("Normal and Normal with a shift", (m, s, t) -> Joint(Normal(m, s), @λ(x -> Normal(1.5 + x, t))), (small_location, small_scale, small_scale), small_location, small_location),
    ("Normal with precisions", (m, s, t) -> Joint(Normal(μ = m, λ = s), @λ(x -> Normal(μ = x, τ = t))), (small_location, small_scale, small_scale), small_location, small_location),
    ("Normal and a scaled mean", (m, s, t) -> Joint(Normal(m, s), @λ(x -> Normal(2 * x, t))), (small_location, small_scale, small_scale), small_location, small_location),
    ("Gamma and Poisson", (k, l, _) -> Joint(Gamma(k = k, λ = l), @λ(x -> Poisson(x))), (shape, small_scale, Data.Just(1)), small_scale, Data.Integers(0, 9)),
    ("a scale that depends on the first", (m, s, t) -> Joint(Exponential(s), @λ(x -> Normal(m, x * t))), (small_location, small_scale, small_scale), small_scale, small_location),
]

@testset "Bayes' rule" begin
    for (name, make, gens, xs, ys) in JOINTS
        # The joint density of (x, y) is that of `x` in the measure conditioned on `y`, whose mass is the density of `y`
        check(name, gens..., xs, ys; examples = 4 * EXAMPLES) do a, b, c, x, y
            joint = make(a, b, c)
            posterior = simplify(condition_measure(joint, 2, y))
            evidence = known(simplify(LogMass(posterior)))
            # Given data that can't occur, the parameters of a posterior aren't valid
            density(joint, (x, y)) == -Inf && return evidence === nothing || evidence == -Inf
            agree(density(posterior, x), density(joint, (x, y))) &&
                (evidence === nothing || agree(evidence, density(simplify(marginal(joint, 2)), y)))
        end
    end
    check("independent coordinates of a record", numbers_measures, numbers_measures, point, point) do a, b, x, y
        joint = NamedProduct((; a, b))
        agree(density(simplify(condition_measure(joint, :b, y)), (; a = x)), density(joint, (a = x, b = y)))
    end
end

# For families we claim to eliminate, require an actual posterior and finite
# evidence. Compute the joint separately so that a shared mistake in the
# density and the simplifier cannot make both sides agree.
function recovers_joint(joint, x, y, expected)
    q = condition_measure(joint, 2, y)
    posterior = simplify(normalize_measure(q))
    posterior isa Dist || return false
    evidence = materialize(simplify(LogMass(q)))
    return isfinite(evidence) && agree(evidence + logdensityof(materialize(posterior), x), expected)
end

@testset "Elimination agrees with joint densities from Distributions.jl" begin
    counts = Data.Integers(0, 7)
    check("Binomial batches", shape, shape, probability, vectors(counts, 0, 8)) do a, b, p, y
        joint = Joint(Beta(a, b), @λ x -> Binomial(7, x)^length(y))
        expected = Dists.logpdf(Dists.Beta(a, b), p) + sum(v -> Dists.logpdf(Dists.Binomial(7, p), v), y; init = 0.)
        recovers_joint(joint, p, y, expected)
    end
    check("Poisson batches", shape, small_scale, small_scale, vectors(counts, 0, 8)) do k, rate, x, y
        joint = Joint(Gamma(; k, λ = rate), @λ u -> Poisson(u)^length(y))
        expected = Dists.logpdf(Dists.Gamma(k, inv(rate)), x) + sum(v -> Dists.logpdf(Dists.Poisson(x), v), y; init = 0.)
        recovers_joint(joint, x, y, expected)
    end
    check("Multinomial counts", vectors(shape, 3), vectors(small_scale, 3), vectors(counts, 3)) do a, w, y
        p = w / sum(w)
        joint = Joint(Dirichlet(a), @λ x -> Multinomial(sum(y), x))
        expected = Dists.logpdf(Dists.Dirichlet(a), p) + Dists.logpdf(Dists.Multinomial(sum(y), p), y)
        recovers_joint(joint, p, y, expected)
    end
    check("Finite mixtures", vectors(shape, 3), Data.Integers(1, 3), small_scale, location) do w, i, s, y
        p = w / sum(w)
        joint = Joint(Categorical(p), @λ j -> Normal(j, s))
        expected = Dists.logpdf(Dists.Categorical(p), i) + Dists.logpdf(Dists.Normal(i, s), y)
        recovers_joint(joint, i, y, expected)
    end
    check("Gaussian batches", location, small_scale, location, small_scale, location, vectors(location, 0, 8)) do m, s, a, t, x, y
        joint = Joint(Normal(m, s), @λ u -> Normal(a*u + 1, t)^length(y))
        expected = Dists.logpdf(Dists.Normal(m, s), x) + sum(v -> Dists.logpdf(Dists.Normal(a*x + 1, t), v), y; init = 0.)
        recovers_joint(joint, x, y, expected)
    end
    check("Affine multivariate Gaussians", seed, Data.Integers(1, 5), Data.Integers(1, 4)) do s, n, k
        rng = Xoshiro(s)
        A, B, H = randn(rng, n, n), randn(rng, k, k), randn(rng, k, n)
        P, R = A*A' + I, B*B' + I
        m, b, x, y = randn(rng, n), randn(rng, k), randn(rng, n), randn(rng, k)
        joint = Joint(MvNormal(m, cholesky(P).L), @λ u -> MvNormal(H*u + b, cholesky(R).L))
        expected = Dists.logpdf(Dists.MvNormal(m, P), x) + Dists.logpdf(Dists.MvNormal(H*x + b, R), y)
        recovers_joint(joint, x, y, expected)
    end
end

###############################################################################
# Relative densities, singularity, families

@testset "Relations" begin
    check("relative densities", numbers_measures, numbers_measures, point; examples = 4 * EXAMPLES) do m, n, x
        simplified = outcome(() -> Float64(materialize(simplify(LogDensityRel(m, n, x)))))
        plain = outcome(() -> Float64(logdensity_rel(materialize(m), materialize(n), x)))
        # The rules hold up to sets of measure zero, and where both densities are finite
        simplified isa Type || plain isa Type || !isfinite(plain) || !isfinite(simplified) || agree(simplified, plain)
    end
    check("a dominated measure has no mass where the other has none", numbers_measures, numbers_measures, point; examples = 4 * EXAMPLES) do m, n, x
        is_dominated_by(m, n) === true || return true
        a, b = density(m, x), density(n, x)
        a isa Type || b isa Type || b > -Inf || a == -Inf
    end
    maybe_zero = numbers_measures | numbers_measures | map(m -> Scale(0.0, m), numbers_measures) | Data.Just(ZeroMeasure())
    check("a measure that is dominated and singular is zero", maybe_zero, maybe_zero; examples = 4 * EXAMPLES) do m, n
        known_mass(m) === nothing && return true
        singular = is_mutually_singular(m, n)
        singular === is_mutually_singular(n, m) && is_dominated_by(m, m) === true && is_mutually_singular(m, ZeroMeasure()) === true &&
            (known_mass(m) == 0 || !(is_dominated_by(m, n) === true && singular === true)) &&
            (known_mass(m) != 0 || singular !== false)
    end
end

const S = MeasureTheory.Symbolic
kind(::Union{Lebesgue,MeasureBase.LebesgueBase}) = :lebesgue
kind(::Union{Counting,MeasureBase.CountingBase}) = :counting
@testset "What is known about $d" for d in [
    Normal(1.0, 2.0), Cauchy(0.0, 1.0), StudentT(3.0), Laplace(0.0, 1.0), MeasureTheory.Gumbel(), Uniform(0.0, 2.0), Beta(2.0, 3.0),
    BetaPrime(2.0, 3.0), Exponential(2.0), InverseGamma(2.0), Gamma(2.0, 1.0), SnedecorF(3.0, 4.0), Bernoulli(0.3), Poisson(2.0),
    Binomial(5, 0.3), NegativeBinomial(3.0, 0.4), BetaBinomial(5, 2.0, 3.0), HalfNormal(2.0), Dirac(0.3),
]
    m = tosym(d)
    simplify(Mass(m)) isa Number && @test simplify(Mass(m)) == massof(d) == 1
    root = S.root_measure(m)
    root === nothing || @test kind(materialize(root)) == kind(rootmeasure(d))
    S.is_equivalent_to_root(m) && @test all(x -> logdensityof(d, x) > -Inf, (-5.0, 0.0, 0.3, 7.0))
end
