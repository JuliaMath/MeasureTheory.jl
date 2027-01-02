module IntegralTests

using Test, ForwardDiff
using MeasureTheory, MeasureTheory.Symbolic
using MeasureTheory.SymbolicCodegen.Metatheory: SaturationParams, saturate!, in_same_class, addexpr!
import MeasureTheory.Symbolic as S
import MeasureTheory.SymbolicCodegen as SC

@testset "Integrals keep the mass of discarded draws" begin
    f = @λ(x -> x^2)
    @test simplify(Integral(f, DiracTerm(3.))) == 9
    @test materialize(Integral(sin, DiracTerm(2.))) ≈ sin(2.)
    @test materialize(Integral(f, Scale(2., DiracTerm(3.)))) == 18
    @test materialize(Integral(f, Weight(@λ(x -> x + 1), DiracTerm(2.)))) == 12
    @test materialize(Integral(f, LogWeight(@λ(x -> log(x)), DiracTerm(2.)))) ≈ 8
    @test materialize(Integral(@λ(x -> 3.), Scale(2., Normal()))) == 6
    @test materialize(Integral(@λ(x -> 3.), LebesgueTerm())) == Inf
    @test materialize(Integral(@λ(x -> 0.), LebesgueTerm())) == 0
    c = variable(:c)
    constant = Integral(@λ(x -> c), LebesgueTerm())
    @test materialize(constant; c = 0.) == 0
    @test materialize(constant; c = -0.5) == -Inf
    @test materialize(Integral(@λ(x -> log(-x)), ZeroMeasure())) == 0
    @test materialize(Integral(@λ(x -> log(-x)), Weight(0., DiracTerm(2.)))) == 0
    @test materialize(Integral(@λ(x -> log(-x)), LogWeight(-Inf, DiracTerm(2.)))) == 0
    @test materialize(Integral(@λ(x -> 1e-300), LogWeight(1000., Normal()))) ≈ exp(1000 + log(1e-300))
    @test materialize(Integral(@λ(x -> -1e300), LogWeight(-1000., Normal()))) ≈ -exp(-1000 + log(1e300))
    tiny = Integral(@λ(x -> c), LogWeight(-1000., Normal()))
    @test ForwardDiff.derivative(t -> materialize(tiny; c = t), 0.) == 0
    @test ForwardDiff.derivative(t -> materialize(tiny; c = 1e300t), 0.) ≈ exp(-1000 + log(1e300))
    @test materialize(Integral(f, Superpose(DiracTerm(1.), Scale(2., DiracTerm(3.))))) == 19
    @test materialize(Integral(f, Superpose())) == 0
    @test simplify(Integral(f, Cauchy())) isa Integral
    @test_throws ArgumentError materialize(Integral(f, Cauchy()))
    @test simplify(Integral(f, DiracTerm(2.)); theories = (:algebra,)) isa Integral
end

@testset "A conditional mean can hide two infinite tails" begin
    # Both positive and negative parts have expectation proportional to
    # E[1 + |x|]. Centering each Normal first would erase this requirement.
    k = @λ x -> Normal(0., 1. + abs(x))
    heavy = SymBind(Cauchy(), k)
    light = SymBind(Normal(), k)
    # Even a Gaussian outer draw can induce a nonintegrable scale.
    divergent = SymBind(Normal(), @λ(x -> Normal(0., exp(x^2))))
    @test_throws ArgumentError materialize(Integral(identity, divergent))
    for f in (identity, @λ(y -> y + 1))
        q = Integral(f, heavy)
        @test_throws ArgumentError materialize(q)
        for rules in ((:integral,), S.DEFAULT_THEORY_NAMES)
            @test simplify(q; theories = rules) isa Integral
        end
    end
    for rules in ((:integral,), S.DEFAULT_THEORY_NAMES)
        @test materialize(simplify(Integral(identity, light); theories = rules)) == 0
        @test materialize(simplify(Integral(@λ(y -> y + 1), light); theories = rules)) == 1
    end
    # Check the e-class too. A high cost for zero cannot make an unsound
    # equality safe in a larger calculation.
    g = SC.term_graph(Integral(identity, heavy))
    SC._saturate!(nothing, :measure, g, S.assemble_egraph_theory(), SaturationParams(timer = false))
    @test !in_same_class(g, g.root, addexpr!(g, 0.))
    @test materialize(Integral(identity, SymBind(Cauchy(), @λ(x -> Normal(2., 1.))))) == 2
    @test materialize(Integral(identity, Scale(Inf, Exponential()))) == Inf
    for m in (Scale(Inf, Normal()), LogWeight(Inf, Normal()), SymBind(LebesgueTerm(), @λ(x -> Normal())))
        @test_throws ArgumentError materialize(Integral(identity, m))
        @test materialize(Integral(abs2, m)) == Inf
        @test materialize(Integral(@λ(x -> 0.), m)) == 0
    end
    w = variable(:w)
    for weight in (Scale, LogWeight)
        q = simplify(Integral(identity, weight(w, Normal())))
        @test materialize(q; w = 2.) == 0
        @test_throws ArgumentError materialize(q; w = Inf)
    end
    # Finitely many states need not have finite weights. Check this
    # before the inner zero can make the weight look unused.
    b = SymBind(Scale(w, Bernoulli(0.5)), @λ(t -> Normal(0., IfTerm(t, 1., 2.))))
    q = simplify(Integral(identity, b))
    @test freevars(q) == Set([w])
    @test materialize(q; w = 2.) == 0
    @test_throws ArgumentError materialize(q; w = Inf)
end

@testset "Mass queries use moments and keep varying conditional weights" begin
    m = Weight(@λ(x -> x^2), Normal(2., 1.))
    @test materialize(simplify(Mass(m))) ≈ 5
    @test materialize(simplify(LogMass(m))) ≈ log(5)
    @test materialize(Mass(m)) ≈ 5
    @test materialize(LogMass(m)) ≈ log(5)
    expected = logdensityof(Normal(2., 1.), 1.) - log(5)
    @test logdensityof(materialize(normalize_measure(m)), 1.) ≈ expected
    normalized, weight = materialize(NormalizeAndMass(m))
    @test weight ≈ 5
    @test logdensityof(normalized, 1.) ≈ expected
    @test_throws ArgumentError materialize(normalize_measure(Weight(@λ(x -> x^2), DiracTerm(0.))))
    @test materialize(Integral(@λ(x -> 3.), m)) ≈ 15
    @test simplify(Mass(Weight(@λ(x -> x^2), Cauchy()))) isa Mass
    @test simplify(Mass(m); theories = (:mass_marginal,)) isa Mass
    for bind in (Joint, SymBind)
        measured = bind(Normal(2., 1.), @λ(x -> Scale(x^2, Normal(x, 1.))))
        @test materialize(simplify(Mass(measured))) ≈ 5
        @test materialize(simplify(LogMass(measured))) ≈ log(5)
        latent = bind(Bernoulli(0.25), @λ(t -> LogWeight(IfTerm(t, -1000., -1001.), Normal())))
        @test materialize(simplify(LogMass(latent))) ≈ -1000 + log(0.25 + 0.75exp(-1))
    end
end

@testset "Transport, composition, and finite summation" begin
    a = variable(:a)
    f = @λ(x -> abs2(x - a))
    map = @λ(t -> 2t - 3)
    m = SymPushforward(map, Normal(1., 0.5))
    q = simplify(Integral(f, m))
    @test !(q isa Integral)
    @test freevars(q) == Set([a])
    @test materialize(q; a = 2.) ≈ 10
    @test ForwardDiff.derivative(t -> materialize(q; a = t), 2.) ≈ 6
    k = @λ(t -> Normal(IfTerm(t, 2., -1.), 0.5))
    b = SymBind(Bernoulli(0.2), k)
    @test materialize(Integral(@λ(x -> x), b)) ≈ -0.4
    @test materialize(Integral(@λ(x -> x^2), b)) ≈ 1.85
    @test materialize(Integral(@λ(x -> 3x + 1), SymBind(Scale(4., Bernoulli(0.2)), k))) ≈ -0.8
    @test materialize(Integral(@λ(x -> x^3), Binomial(3, 0.5))) ≈ 6.75
    @test materialize(Integral(@λ(x -> 2.0^x), Categorical([1., 2., 1.]))) ≈ 4.5
    @test materialize(Integral(@λ(x -> 2.0^x), RestrictTerm(@λ(x -> symgt(x, 1)), Categorical([1., 2., 1.])))) ≈ 4
    @test materialize(Integral(@λ(x -> IfTerm(x, log(a), 2.)), Bernoulli(0.)); a = -1.) == 2
    mixed = Superpose(Scale(0.7, Normal(1., 1.)), Scale(0.3, DiracTerm(-2.)))
    @test materialize(Integral(@λ(t -> t^2), mixed)) ≈ 2.6
    # The same variable is free in the integrand and bound by the kernel.
    x, t = variable.((:x, :t))
    bound = SymBind(Bernoulli(0.25), Lambda(x, DiracTerm(IfTerm(x, 1., -1.))))
    captured = simplify(Integral(Lambda(t, x + t), bound); theories = (:integral,))
    @test freevars(captured) == Set([x])
    @test materialize(captured; x = 5.) ≈ 4.5
    # Directly witness LOTUS in the saturated class, even for a law without moments.
    p = SymPushforward(map, Cauchy())
    query = Integral(f, p)
    g = SC.term_graph(query)
    r = saturate!(g, S.assemble_egraph_theory((:integral,)), SaturationParams(timer = false, timeout = 12))
    @test r.reason === :saturated
    @test in_same_class(g, g.root, addexpr!(g, alphacanonicalize(Integral(S._compose(f, map), p.base))))
end

@testset "Affine and quadratic scalar moments" begin
    @test materialize(Integral(identity, Normal(2., 1.))) == 2
    @test materialize(Integral(abs2, Normal(2., 1.))) == 5
    @test materialize(Integral(abs2, SymBind(Normal(), @λ(b -> Normal(2b + 3, 1.))))) ≈ 14
    tilted = LogWeight(QuadraticPotential(1., 1., -0.5), Normal())
    @test materialize(Integral(identity, tilted)) ≈ 0.5 * exp(-0.25) / sqrt(2)
    for d in (Beta(2., 5.), Normal(4., 3.), Gamma(2., 3.), Poisson(0.5), Exponential(2.),
              Binomial(12, 0.3), Bernoulli(0.25), Uniform(-2., 2.))
        u, v = MeasureTheory.mean(d), MeasureTheory.var(d)
        @test materialize(Integral(@λ(x -> x), d)) ≈ u
        @test materialize(Integral(@λ(x -> 2x + 1), d)) ≈ 2u + 1
        @test materialize(Integral(@λ(x -> (3x - 2)^2), d)) ≈ 9v + (3u - 2)^2
        @test materialize(Integral(@λ(x -> x*x), d)) ≈ v + u^2
    end
    @test materialize(Integral(@λ(x -> (x - 1e15)^2), Normal(1e15, 0.25))) ≈ 0.0625
    @test materialize(Integral(@λ(x -> (1e-200*x)^2), Normal(0., 1e200))) ≈ 1.
    @test materialize(Integral(@λ(x -> (1e200*x)^2), Normal(0., 1e-200))) ≈ 1.
    observed = condition_measure(Joint(Beta(2., 3.), @λ(x -> Binomial(4, x))), 2, 1)
    @test materialize(Integral(@λ(x -> x), observed)) ≈ materialize(simplify(Mass(observed))) * (3/9)
end

end # module
