using Test
using MeasureTheory
using MeasureTheory.Symbolic
using LogExpFunctions: logistic
using Random

@testset "MeasureTheory.Symbolic E-Graph Theories & Five Vertical Slices (P3.2–P3.6)" begin
    # Architectural invariant: zero Tilde dependency
    @test !haskey(Base.loaded_modules, Base.PkgId(Base.UUID("73a6ac3c-4b34-4cca-a813-308f7589d80d"), "Tilde"))
    @test isempty(setdiff(intersect(union(names(Base), names(MeasureTheory), names(MeasureBase)), names(MeasureTheory.Symbolic)), [:Symbolic]))

    @testset "normalize_and_mass is one function for measures and symbolic terms" begin
        d = Scale(2.0, Normal())
        @test normalize_and_mass(d) == NormalizeAndMass(d)
        @test normalize_and_mass(Normal(0.0, 1.0)) == (Normal(0.0, 1.0), 1.0)
    end

    @testset "trace_call never decides a branch on a symbolic value" begin
        x, y = variable(:x), variable(:y)
        @test_throws SymbolicComparisonError trace_call(i -> i == 1 ? 2 : 3, x)
        @test_throws SymbolicComparisonError trace_call(i -> 1.0 == i ? 2 : 3, x)
        @test_throws SymbolicComparisonError trace_call(i -> i != 1 ? 2 : 3, x)
        @test_throws SymbolicComparisonError trace_call(i -> 2i + 1 == 0 ? 2 : 3, x)
        @test_throws SymbolicComparisonError trace_call((i, j) -> i == j ? 2 : 3, x, y)
        @test trace_call((i, j) -> i == j ? 2 : 3, x, x) == 2
        @test trace_call(i -> 2i + 1, x) == 2x + 1
        @test trace_call(i -> get(Dict{Any,Int}(x => 1, 1 => 2), i, 0), x) == 1
        # A traced function can call the optimizer, which compares expressions
        bind = i -> SymBind(Normal(i, 1.0), @λ z -> Normal(z, 1.0))
        @test alphaequiv(trace_call(i -> simplify(bind(i)), x), simplify(bind(x)))
        # Outside a trace, `==` compares expressions
        @test x != 1 && 1 != x && x != y && 2x + 1 == 2x + 1
    end

    @testset "Markov chains and mixtures lift to Scan and Superpose" begin
        t, x = variable(:t), variable(:x)
        linear = tosym(markov_chain(Normal(), x -> Normal(0.8x, 0.5), 3))
        @test linear isa Scan
        @test linear.index_set == 2:3
        @test alphaequiv(linear.kernel, Lambda((t, x), Normal(0.8x, 0.5)))
        @test tosym(markov_chain(Normal(), x -> Normal(0.8x, 0.5), 1)) == Power(Normal(), 1)

        # A transition that branches on the state stays opaque
        branching = i -> i == 1 ? Normal(-1.0, 0.5) : Normal(2.0, 0.5)
        kernel = tosym(markov_chain(Dirac(1), branching, 3)).kernel
        @test alphaequiv(kernel, Lambda((t, x), SymCall(branching, Any[x])))

        for m in (mixture([0.4, 0.6], [Normal(), Normal(2.0, 1.0)]), contaminate(Normal(), Normal(2.0, 1.0), 0.6))
            @test tosym(m) isa Superpose
            @test logdensityof(materialize(tosym(m)), 0.3) ≈ logdensityof(m, 0.3)
        end
    end

    @testset "Slice A: Transparent IndexedProduct, binder inspection, IID Power & finite projections" begin
        n = variable(:n)
        μ = variable(:μ)
        σ = variable(:σ)

        ip1 = IndexedProduct(1:n, @λ i -> Normal(μ[i], σ))
        ip2 = IndexedProduct(1:n, @λ j -> Normal(μ[j], σ))
        @test alphaequiv(ip1, ip2)
        @test freevars(ip1) == Set([n, μ, σ])

        # Finite coordinate projection
        proj_13 = simplify(marginal(ip1, (1, 3)))
        @test proj_13 == Product(Normal(μ[1], σ), Normal(μ[3], σ))

        # IID IndexedProduct (`i` not free in body) simplifies to `Power(Normal(0, σ), n)`
        m0 = variable(:m0)
        ip_iid = IndexedProduct(1:n, @λ i -> Normal(m0, σ))
        @test simplify(ip_iid) == Power(Normal(m0, σ), n)
    end

    @testset "Slice B: Mass-preserving projection (improper, normalized, and dependent)" begin
        # 1. Improper unused coordinate `x ~ Normal(); y ~ Lebesgue(); return x` retains infinite mass!
        imp_prod = NamedProduct((x = Normal(), y = Lebesgue()))
        ret_imp = simplify((@λ tr -> symfield(tr, :x)) ⋄ imp_prod)
        @test ret_imp == Scale(Inf, Normal())
        @test simplify(Mass(ret_imp)) == Inf
        @test massof(materialize(ret_imp)) == Inf

        # 2. Normalized unused coordinate `x ~ Normal(); y ~ Exponential(1.0); return x` -> `Normal()`
        prob_prod = NamedProduct((x = Normal(), y = Exponential(1.0)))
        ret_prob = simplify((@λ tr -> symfield(tr, :x)) ⋄ prob_prod)
        @test ret_prob == tosym(Normal())
        @test simplify(Mass(ret_prob)) == 1

        # 3. Dependent measure `θ ~ prior; x ~ Scale(exp(θ), Exponential(1.0)); return θ`
        #    induces conditional mass weight `LogWeight(@λ θ -> θ, prior)`!
        prior = Normal(0.0, 1.0)
        dep_joint = Joint(
            NamedProduct((θ = prior,)),
            @λ(tr -> NamedProduct((x = LogWeight(symfield(tr, :θ), Exponential(1.0)),))),
            :merge,
        )
        ret_dep = simplify((@λ tr -> symfield(tr, :θ)) ⋄ dep_joint)
        @test ret_dep isa LogWeight
        conc_dep = materialize(ret_dep)
        @test logdensityof(conc_dep, 1.5) ≈ logdensityof(Normal(0.0, 1.0), 1.5) + 1.5
    end

    @testset "Slice C: Sharing `(x, x)` vs independence `μ ⊗ μ` and mutual singularity" begin
        shared = (@λ x -> (x, x)) ⋄ Normal()
        indep = Product(Normal(), Normal())
        leb2 = Product(Lebesgue(), Lebesgue())

        @test simplify(shared) != simplify(indep)
        @test is_mutually_singular(shared, leb2) === true
        @test is_dominated_by(shared, leb2) === false
        @test is_dominated_by(indep, leb2) === true
        @test reference_relation(indep, leb2) === REL_EQUIVALENT

        # Relative density of independent product factors additively
        rel_expr = simplify(LogDensityRel(Product(Normal(1.0, 1.0), Normal(2.0, 1.0)), Product(Normal(0.0, 1.0), Normal(2.0, 1.0)), TupleTerm(Any[0.5, -0.3])))
        @test materialize(rel_expr) ≈ logdensity_rel(Normal(1.0, 1.0), Normal(0.0, 1.0), 0.5)
    end

    @testset "Slice D: Evidence-preserving Beta-Binomial conditioning & marginalization" begin
        a, b, n, k = variable(:a), variable(:b), variable(:n), variable(:k)
        prior = Beta(a, b)
        likelihood = @λ p -> Binomial(n, p)
        joint = Joint(prior, likelihood)

        # 1. Marginal distribution of `k`
        marg_k = simplify(marginal(joint, 2))
        @test marg_k == tosym(BetaBinomial(n, a, b))

        # 2. Disintegration / unnormalized posterior given `k`
        unnorm_post = simplify(condition_measure(joint, 2, k))
        @test unnorm_post == LogWeight(LogDensity(BetaBinomial(n, a, b), k), Beta(a + k, b + n - k))

        # 3. Normalized posterior
        norm_post = simplify(normalize_measure(unnorm_post))
        @test norm_post == tosym(Beta(a + k, b + n - k))

        # 4. Marginal likelihood (evidence)
        log_ev = simplify(LogMass(unnorm_post))
        @test log_ev == LogDensity(BetaBinomial(n, a, b), k)

        # Numerical verification against Bayes' rule at concrete parameters
        env = Dict(a => 2.5, b => 3.5, n => 12, k => 5)
        p_test = 0.42
        conc_unnorm = materialize(unnorm_post, env)
        conc_norm = materialize(norm_post, env)
        conc_logev = materialize(log_ev, env)
        @test conc_logev ≈ logdensityof(BetaBinomial(12, 2.5, 3.5), 5)
        @test logdensityof(conc_unnorm, p_test) ≈
              logdensityof(Beta(2.5, 3.5), p_test) + logdensityof(Binomial(12, p_test), 5)
        @test logdensityof(conc_unnorm, p_test) ≈ conc_logev + logdensityof(conc_norm, p_test)
    end

    @testset "Slice E: Simple Gaussian marginalization & query-directed extraction" begin
        m, s, t = variable(:m), variable(:s), variable(:t)
        joint_g = Joint(Normal(m, s), @λ x -> Normal(x, t))
        ret_y = marginal(joint_g, 2)

        # Extraction 1: Collapsed return-value sampler eliminates `x` -> `Normal(μ = m, σ = sqrt(s^2 + t^2))`
        plan_collapsed = samplingplan(ret_y; collapse = true)
        @test plan_collapsed == Dist(Normal, KwArg[kw(:μ, m), kw(:σ, sqrt(s^2 + t^2))], Any[])
        @test freevars(plan_collapsed) == Set([m, s, t])

        # Extraction 2: Generative trace-preserving sampler retains `SymBind` over `x` and `y`!
        plan_gen = samplingplan(ret_y; collapse = false)
        @test plan_gen isa SymBind
        @test plan_gen.base == tosym(Normal(m, s))

        # Numerical check at concrete values (including disintegration `x | y`)
        env_g = Dict(m => 1.5, s => 2.0, t => 3.0)
        d_col = materialize(plan_collapsed, env_g)
        @test d_col == Normal(μ = 1.5, σ = sqrt(13.0))
        y_val = 2.2
        post_x = materialize(simplify(condition_measure(joint_g, 2, y_val)), env_g)
        x_val = 0.7
        @test logdensityof(post_x, x_val) ≈
              logdensityof(Normal(1.5, 2.0), x_val) + logdensityof(Normal(x_val, 3.0), y_val)
    end

    @testset "Link canonicalizations & importance-sampling LogDensityRel cancellation" begin
        η, μ, s = variable(:η), variable(:μ), variable(:s)
        @test densityplan(Bernoulli(1 / (1 + exp(-η)))) == Dist(Bernoulli, KwArg[kw(:logitp, η)], Any[])
        @test densityplan(Normal(μ, exp(s))) == Dist(Normal, KwArg[kw(:μ, μ), kw(:logσ, s)], Any[])
        @test densityplan(Poisson(exp(η))) == Dist(Poisson, KwArg[kw(:logλ, η)], Any[])

        # Importance sampling with prior as proposal cancels prior symbolically!
        prior = Normal(0.0, 10.0)
        lik_pot = @λ θ -> -0.5 * (θ - 2.0)^2
        post = LogWeight(lik_pot, prior)
        θ_pt = variable(:θ_pt)
        is_logw = simplify(LogDensityRel(post, prior, θ_pt))
        @test is_logw == -0.5 * (θ_pt - 2.0)^2

        # NamedProduct tuple projections (shared `(tr.x, tr.x)` vs independent `(tr.x, tr.y)`)
        np1 = NamedProduct((x = Normal(),))
        np2 = NamedProduct((x = Normal(), y = Normal()))
        @test alphaequiv(simplify((@λ tr -> (symfield(tr, :x), symfield(tr, :x))) ⋄ np1), (@λ x -> (x, x)) ⋄ Normal())
        @test simplify((@λ tr -> (symfield(tr, :x), symfield(tr, :y))) ⋄ np2) == Product(Normal(), Normal())

        # Multi-site importance-sampling cancellation across `LogWeight` + `NamedProduct`
        target_np = LogWeight(
            @λ(tr -> LogDensity(Normal(symfield(tr, :α) + symfield(tr, :β), 1.0), 2.5)),
            NamedProduct((α = Lebesgue(), β = Normal(0.0, 10.0))),
        )
        prop_np = NamedProduct((α = Lebesgue(), β = Normal(2.0, 0.8)))
        tr_pt = variable(:tr_pt)
        rel_np = simplify(LogDensityRel(target_np, prop_np, tr_pt))
        # Improper `α ~ Lebesgue()` cancels symbolically; only likelihood + `β` relative density remain!
        @test rel_np ==
              LogDensity(Normal(symfield(tr_pt, :α) + symfield(tr_pt, :β), 1.0), 2.5) +
              LogDensityRel(Normal(0.0, 10.0), Normal(2.0, 0.8), symfield(tr_pt, :β))
    end
end
