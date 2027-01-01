module SymbolicMeasureTests

using Test
using Random: Xoshiro
using MeasureTheory, MeasureTheory.Symbolic
using MeasureBase: logdensityof
import MeasureTheory.Symbolic as S

@testset "Reference measures and supports" begin
    # The count coordinate lives on a subset of the integers.
    model = NamedProduct((x = Normal(), k = Poisson(2.0)))
    root = NamedProduct((x = LebesgueTerm(), k = CountingTerm()))
    @test reference_relation(model, root) === REL_DOMINATED
    @test reference_relation(root, model) === REL_UNKNOWN
    @test reference_relation(model, NamedProduct((k = CountingTerm(), x = LebesgueTerm()))) === REL_UNKNOWN
    @test simplify(Mass(root)) == Inf
    @test is_mutually_singular(Dirac(0.0), Normal()) === true
    @test is_dominated_by(Dirac(0.0), Normal()) === false

    grid = IndexedProduct(reshape(1:6, 2, 3), @λ i -> Normal(i, 1.0))
    @test reference_relation(grid, Power(LebesgueTerm(), (2, 3))) === REL_EQUIVALENT
    @test reference_relation(grid, Power(LebesgueTerm(), 6)) === REL_UNKNOWN
    @test reference_relation(IndexedProduct(variable(:data), grid.kernel), grid) === REL_UNKNOWN
    opaque = IndexedProduct(1:3, OpaqueMap(i -> Normal(i, 1.0)))
    @test reference_relation(opaque, Power(LebesgueTerm(), 3)) === REL_UNKNOWN

    @test is_probability(Beta(μ = 0.25, ν = 2.0)) === true
    @test is_probability(Dirichlet([1.0, 2.0])) === true
    @test is_probability(Uniform(-1.0, 1.0)) === true
    @test is_probability(Poisson(0.0)) === true
    @test is_probability(NegativeBinomial(1.0, 0.0)) === true
    for d in (
        Beta(μ = 1.0, ν = 2.0), Dirichlet([1.0, 0.0]), Dirichlet([Inf, 1.0]),
        Uniform(1.0, 0.0), Poisson(-1.0), NegativeBinomial(1.0, 1.0),
    )
        @test is_probability(d) === nothing
        @test simplify(normalize_measure(d)) isa Normalize
    end
end

@testset "An indexed reference keeps the dimensions of each factor in scope" begin
    f = @λ i -> Normal()^i
    a, b = IndexedProduct([1, 2], f), IndexedProduct([2, 1], f)
    @test length.(rand(Xoshiro(42), materialize(a))) == [1, 2]
    @test length.(rand(Xoshiro(42), materialize(b))) == [2, 1]
    r = S.root_measure(a)
    @test isempty(freevars(r))
    @test alphaequiv(r, IndexedProduct([1, 2], @λ i -> Power(LebesgueTerm(), i)))
    @test reference_relation(a, b) === REL_UNKNOWN
    @test reference_relation(a, IndexedProduct([1, 2], @λ j -> Cauchy()^j)) === REL_EQUIVALENT

    # A latent mean leaves the reference unchanged, a latent dimension does not.
    fixed = SymBind(Bernoulli(0.5), @λ x -> IndexedProduct([1, 2], @λ i -> Normal(x, 1)^i))
    moving = SymBind(Bernoulli(0.5), @λ x -> IndexedProduct([1, 2], @λ i -> Normal()^(i + x)))
    @test alphaequiv(S.root_measure(fixed), r)
    @test S.root_measure(moving) === nothing
end

@testset "Eliminating a kernel still requires the right number of inputs" begin
    pair = @λ (i, j) -> Normal()
    wrong = IndexedProduct(1:2, pair)
    @test_throws ArgumentError rand(Xoshiro(42), materialize(wrong))
    @test simplify(wrong) isa IndexedProduct
    @test S.root_measure(wrong) === nothing
    @test simplify(IndexedProduct((1:2, 3:4), pair)) == Power(Normal(), 2)
    for m in (wrong, SymBind(Normal(), pair), Joint(Normal(), pair))
        @test is_probability(m) === nothing
        @test simplify(Mass(m)) isa Mass
    end
end

@testset "Mass and normalization" begin
    product = Product(Scale(2.0, Normal()), Weight(3.0, Poisson(1.0)))
    query = normalize_and_mass(product)
    for (law, mass) in (materialize(query), materialize(simplify(query)))
        @test mass ≈ 6
        @test logdensityof(law, (0.5, 2)) ≈ logdensityof(Normal(), 0.5) + logdensityof(Poisson(1.0), 2)
    end
    @test simplify(Scale(3.0, ZeroMeasure())) == ZeroMeasure()
    @test simplify(normalize_measure(Product(ZeroMeasure(), LebesgueTerm()))) isa Normalize
    bad_shape = LogDensity(Dirichlet([1.0, 1.0]), 0.5)
    @test simplify(normalize_measure(LogWeight(bad_shape, Normal()))) isa Normalize

    # A kernel may depend on the first draw even when its total mass does not.
    for combine in (Joint, SymBind)
        m = combine(Scale(3.0, Normal()), @λ x -> Scale(2.0, Normal(x, 1.0)))
        @test simplify(Mass(m)) == 6
        @test simplify(LogMass(m)) ≈ log(6)
        dependent = combine(Normal(), @λ x -> LogWeight(x, Normal(x, 1.0)))
        @test simplify(Mass(dependent)) isa Mass
        @test isempty(freevars(simplify(LogMass(dependent))))
    end
    @test simplify(Mass(SymBind(Normal(), OpaqueMap(x -> Normal(x, 1.0))))) isa Mass
    @test simplify(Mass(Weight(x -> x^2, Normal()))) isa Mass
end

@testset "Integer weights do not wrap before normalization" begin
    w = Int64(1) << 32
    for m in (
        Power(Scale(2, Normal()), 64), Power(Weight(2, Normal()), 64),
        Product(Scale(w, Normal()), Scale(w, Normal())), Scale(w, Scale(w, Normal())),
    )
        q = Mass(m)
        @test materialize(simplify(q)) ≈ materialize(q) ≈ 2.0^64
    end
    c, n = variable(:c), variable(:n)
    q = Mass(Power(Scale(c, Normal()), n))
    @test materialize(simplify(q); c = 2, n = 64) ≈ materialize(q; c = 2, n = 64)
    @test simplify(LogMass(Power(LogWeight(Int8(64), Normal()), Int8(2)))) == 128.0
    @test simplify(LogMass(LogWeight(Int8(64), LogWeight(Int8(64), Normal())))) == 128.0
end

@testset "Empty products and zero-dimensional arrays" begin
    for m in (Power(LebesgueTerm(), (0, 2)), IndexedProduct(1:0, @λ i -> ZeroMeasure()))
        @test simplify(Mass(m)) == 1
        @test simplify(LogMass(m)) == materialize(LogMass(m)) == 0
    end
    n = variable(:n)
    logmass = simplify(LogMass(Power(ZeroMeasure(), n)))
    @test materialize(logmass; n = 0) == 0
    @test materialize(logmass; n = 2) == -Inf
    # An array of shape () contains one value.
    scalar = Power(Scale(2.0, Normal()), ())
    @test simplify(Mass(scalar)) == 2
    @test simplify(LogMass(scalar)) ≈ log(2)
end

@testset "Projections preserve order, dependence and omitted mass" begin
    named = NamedProduct((a = Normal(), b = Scale(5.0, Normal()), c = Exponential()))
    for model in (Scale(2.0, named), LogWeight(log(2.0), named))
        projected = materialize(simplify(marginal(model, (:c, :a))))
        @test logdensityof(projected, (c = 0.5, a = 1.0)) ≈
              log(10) + logdensityof(Exponential(), 0.5) + logdensityof(Normal(), 1.0)
    end
    @test simplify(marginal(named, (:a, :a))) isa Marginal
    tilted = LogWeight(@λ(r -> symfield(r, :b)), named)
    @test simplify(marginal(tilted, :a)) isa Marginal
    copy_fields = @λ r -> (a = symfield(r, :a), b = symfield(r, :b), c = symfield(r, :c))
    @test simplify(SymPushforward(copy_fields, named)) == named
    duplicate = @λ r -> (symfield(r, :a), symfield(r, :c), symfield(r, :a))
    projected = simplify(SymPushforward(duplicate, named))
    @test simplify(Mass(projected)) == 5
    a, c, again = rand(Xoshiro(7), materialize(projected))
    @test a == again && c > 0
    @test simplify(SymPushforward(@λ(x -> x[2]), Product(Scale(2.0, Normal()), Poisson(1.0)))) == Scale(2.0, Poisson(1.0))

    paired = IndexedProduct(([5, 4, 7], [3.0, 1.0, 2.0]), @λ (i, σ) -> Normal(i, σ))
    subset = materialize(simplify(marginal(paired, [3, 1])))
    @test logdensityof(subset, [2.0, 0.0]) ≈ logdensityof(Normal(7, 2.0), 2.0) + logdensityof(Normal(5, 3.0), 0.0)
    n = variable(:n)
    weighted = IndexedProduct(1:n, @λ i -> Scale(2.0, Normal(i, 1.0)))
    selected = materialize(simplify(marginal(weighted, [3, 1])); n = 5)
    @test logdensityof(selected, [2.0, 0.0]) ≈ 5 * log(2) + 2 * logdensityof(Normal(), -1.0)
    varying = IndexedProduct(1:n, @λ i -> Scale(i, Normal(i, 1.0)))
    @test simplify(marginal(varying, [3, 1])) isa Marginal
end

@testset "Named observations and Gaussian conjugacy" begin
    prior = NamedProduct((θ = Normal(),))
    observe = @λ r -> NamedProduct((y = Normal(μ = symfield(r, :θ), logσ = log(2.0)),))
    joint = Joint(prior, observe, :merge)
    predictive = materialize(simplify(marginal(joint, :y)))
    @test logdensityof(predictive, 3.0) ≈ logdensityof(Normal(0.0, sqrt(5.0)), 3.0)
    variance = Joint(Normal(σ² = 1.0), @λ x -> Normal(μ = x, σ² = 4.0))
    @test logdensityof(materialize(simplify(marginal(variance, 2))), 3.0) ≈ logdensityof(predictive, 3.0)
    post = materialize(simplify(normalize_measure(condition_measure(joint, :y, 3.0))))
    @test logdensityof(post, (θ = 0.2,)) ≈ logdensityof(Normal(μ = 0.6, σ² = 0.8), 0.2)

    readings = @λ r -> NamedProduct((y = Normal(symfield(r, :θ), 1.0), z = Normal(2 * symfield(r, :θ), 2.0)))
    pair = Joint(prior, readings, :merge)
    given = materialize(simplify(condition_measure(pair, (:y, :z), (y = 1.0, z = 2.0))))
    @test logdensityof(given, (θ = 0.2,)) ≈ logdensityof(materialize(pair), (θ = 0.2, y = 1.0, z = 2.0))
    for q in (marginal(pair, :unknown), Disintegrate(pair, (:z, :y)), condition_measure(pair, :y, 1.0))
        unresolved = simplify(q)
        @test alphaequiv(unresolved, q)
        @test_throws ArgumentError materialize(unresolved)
    end
end

@testset "Evaluation of constructors, maps and transitions" begin
    alias = Dist(Gamma, [kw(:α, 2.0), kw(:theta, 3.0)])
    @test materialize(alias) == Gamma(2.0, 3.0)
    atom = Dist(Dirac, KwArg[], Any[-3])
    @test materialize(atom) == Dirac(-3)
    @test materialize(simplify(SymPushforward(OpaqueMap(abs), DiracTerm(-3)))) == Dirac(3)
    @test materialize(SymBind(DiracTerm(-3), @λ i -> DiracTerm(i + 1))) == Dirac(-2)
    for t in (SymPushforward(OpaqueMap(abs), Normal()), SymPushforward(@λ(x -> x[1]), Power(Normal(), 2)))
        @test rand(Xoshiro(7), materialize(simplify(t))) == rand(Xoshiro(7), materialize(t))
    end
    nested = SymPushforward(@λ(x -> x^2), SymPushforward(@λ(u -> u + 1), Normal()))
    @test rand(Xoshiro(9), materialize(simplify(nested))) ≈ (rand(Xoshiro(9), Normal()) + 1)^2

    chain = Scan(Normal(), OpaqueMap((t, x) -> Normal(x + t, 1.0)), [2, 5])
    @test logdensityof(materialize(chain), [0.0, 3.0, 6.0]) ≈ sum(x -> logdensityof(Normal(), x), (0.0, 1.0, -2.0))
end

end # module
