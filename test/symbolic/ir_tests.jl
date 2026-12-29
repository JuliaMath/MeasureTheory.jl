using Test
using MeasureTheory
using MeasureTheory.Symbolic
using Random
import TermInterface as TI

@testset "MeasureTheory.Symbolic standalone IR (P3.1)" begin
    # Architectural invariant: Tilde is never loaded in MeasureTheory tests
    @test !haskey(Base.loaded_modules, Base.PkgId(Base.UUID("73a6ac3c-4b34-4cca-a813-308f7589d80d"), "Tilde"))

    @testset "Variables, binders, freevars, and alpha equivalence" begin
        x1 = variable(:x)
        x2 = variable(:x)
        @test x1 != x2
        @test var_name(x1) === :x

        a = variable(:a)
        b = variable(:b)
        n = variable(:n)

        k1 = @λ p -> Binomial(n, p)
        k2 = @λ q -> Binomial(n, q)
        @test k1 != k2
        @test alphaequiv(k1, k2)
        @test alphacanonicalize(k1) == alphacanonicalize(k2)
        @test freevars(k1) == Set([n])

        joint1 = Joint(Beta(a, b), k1)
        joint2 = Joint(Beta(a, b), k2)
        @test alphaequiv(joint1, joint2)
        @test freevars(joint1) == Set([a, b, n])
    end

    @testset "Capture-avoiding substitution and beta reduction" begin
        y = variable(:y)
        # Inner binder also named `:y` must be freshened so free `y` is not captured!
        f = let z = variable(:z)
            Lambda(y, z + y) # (@λ y_bound -> z + y_bound)
        end
        z = only(freevars(f))
        subbed = substitute(f, z => (2 * y))
        @test freevars(subbed) == Set([y])
        # Applying `subbed` to concrete `10` with free `y = 3` must yield `2*3 + 10 = 16`, NOT `2*10 + 10 = 30`!
        applied = beta_reduce(subbed(10))
        @test materialize(applied, Dict(y => 3)) == 16
    end

    @testset "TermInterface v2 round-trip across symbolic constructors" begin
        a, b, n = variable(:a), variable(:b), variable(:n)
        μ_vec = variable(:μ)
        σ = variable(:σ)

        terms = SymTerm[
            tosym(Beta(a, b)),
            Joint(Beta(a, b), @λ p -> Binomial(n, p)),
            IndexedProduct(1:n, @λ i -> Normal(μ_vec[i], σ)),
            SymPushforward(@λ(x -> (x, x)), Normal(0.0, 1.0)),
            Product(Normal(0.0, 1.0), Lebesgue()),
            NamedProduct((x = Normal(), y = Exponential(1.0))),
            Scale(Inf, Normal()),
            LogWeight(@λ(x -> -0.5 * x^2), Lebesgue()),
            Marginal(Joint(Beta(a, b), @λ p -> Binomial(n, p)), 2),
            Disintegrate(Joint(Beta(a, b), @λ p -> Binomial(n, p)), 2, Counting()),
            Conditioned(Joint(Beta(a, b), @λ p -> Binomial(n, p)), 2, 4),
            Mass(Product(Normal(), Lebesgue())),
            LogDensityRel(Normal(1.0, 2.0), Normal(0.0, 2.0), 0.5),
        ]

        for t in terms
            @test TI.isexpr(t)
            @test TI.iscall(t)
            rebuilt = TI.maketerm(SymTerm, TI.operation(t), TI.arguments(t), TI.metadata(t))
            @test rebuilt == t
            @test hash(rebuilt) == hash(t)
        end
    end

    @testset "Standalone materialize into concrete MeasureBase/MeasureTheory objects" begin
        rng = Random.Xoshiro(42)

        # 1. Joint Beta-Binomial materialized without EGraph
        a, b, n = variable(:a), variable(:b), variable(:n)
        joint_sym = Joint(Beta(a, b), @λ p -> Binomial(n, p))
        joint_conc = materialize(joint_sym; a = 2.0, b = 3.0, n = 10)
        pk = rand(rng, joint_conc)
        @test 0.0 <= pk[1] <= 1.0
        @test 0 <= pk[2] <= 10
        @test logdensityof(joint_conc, (0.4, 3)) ≈
              logdensityof(Beta(2.0, 3.0), 0.4) + logdensityof(Binomial(10, 0.4), 3)

        # 2. IndexedProduct materialized to `For`
        μ_v = [1.0, -2.0, 0.5]
        σ = variable(:σ)
        ip_sym = IndexedProduct(1:3, @λ i -> Normal(μ_v[i], σ))
        ip_conc = materialize(ip_sym; σ = 1.5)
        @test logdensityof(ip_conc, [1.2, -1.8, 0.0]) ≈
              sum(j -> logdensityof(Normal(μ_v[j], 1.5), [1.2, -1.8, 0.0][j]), 1:3)

        # 3. Diagonal SymPushforward `(x -> (x, x))_* Normal()` (via `⋄` / `pushfwd`) vs `Normal() ⊗ Normal()`
        diag_sym = (@λ x -> (x, x)) ⋄ Normal()
        @test diag_sym isa SymPushforward
        diag_conc = materialize(diag_sym)
        draw_diag = rand(rng, diag_conc)
        @test draw_diag[1] == draw_diag[2]

        # 4. Improper scaled measure `Scale(Inf, Normal())` retains infinite mass
        imp_conc = materialize(Scale(Inf, Normal()))
        @test massof(imp_conc) == Inf
    end
end
