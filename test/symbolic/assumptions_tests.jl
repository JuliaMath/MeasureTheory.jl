module AssumptionTests

using Test
using LinearAlgebra
using MeasureTheory, MeasureTheory.Symbolic, MeasureBase
using MeasureTheory.LogExpFunctions: logistic, log1pexp
using MeasureTheory.SymbolicCodegen.Metatheory: SaturationParams, addexpr!, get_constant, in_same_class, v_children, v_head, v_isexpr
import MeasureTheory.Symbolic as S
import MeasureTheory.SymbolicCodegen as SC

function saturated_graph(t, rules; phase = :measure)
    g = SC.term_graph(t)
    report = SC._saturate!(nothing, phase, g, rules, SaturationParams(timeout = 16, timer = false))
    @test report.reason === :saturated
    return g
end
in_class(g, expected) = in_same_class(g, g.root, addexpr!(g, alphacanonicalize(tosym(expected))))

function safe_outcome(f)
    try
        return f()
    catch e
        e isa Union{InterruptException,OutOfMemoryError,StackOverflowError} && rethrow()
        return typeof(e)
    end
end

function node_term(g, n)
    head = get_constant(g, v_head(n))
    v_isexpr(n) || return head
    return SC.construct_term(head, Any[g[id].data.term for id in v_children(n)])
end

@testset "Objective equivalence modes and rule contract completeness" begin
    @test objective_equivalence(GenerativeTraceObjective()) === EQUIV_TRACE
    @test objective_equivalence(SimplicityObjective()) === EQUIV_ROOTED_DENSITY
    @test objective_equivalence(DensityObjective()) === EQUIV_ROOTED_DENSITY
    @test objective_equivalence(CollapsedSamplingObjective()) === EQUIV_MEASURE

    scalar_names = Set(c.name for c in SC.SCALAR_RULE_CONTRACTS)
    measure_names = Set(c.name for c in S.MEASURE_RULE_CONTRACTS)
    @test length(scalar_names) == length(SC.SCALAR_RULE_CONTRACTS)
    @test length(measure_names) == length(S.MEASURE_RULE_CONTRACTS)

    for c in SC.SCALAR_RULE_CONTRACTS
        @test c.equivalence === :scalar_float_or_nan
        @test !isempty(c.assumptions)
        @test !isempty(c.justification)
    end
    for c in S.MEASURE_RULE_CONTRACTS
        @test c.equivalence in (:trace, :rooted_density, :measure)
        @test !isempty(c.assumptions)
        @test !isempty(c.justification)
    end

    # Every theory name in DEFAULT_THEORY_NAMES (plus :conjugacy) must have contracts.
    measure_theories = Set(c.theory for c in S.MEASURE_RULE_CONTRACTS)
    for name in (DEFAULT_THEORY_NAMES..., :conjugacy)
        @test name in measure_theories
    end

    # Every dynamic _offer tag in source code must appear in the corresponding contract table.
    src_root = joinpath(pkgdir(MeasureTheory), "src")
    scalar_offers = Set{Symbol}()
    for file in readdir(joinpath(src_root, "codegen"); join = true)
        endswith(file, ".jl") || continue
        text = read(file, String)
        for m in eachmatch(r"apply\(:([a-z_]+),", text)
            push!(scalar_offers, Symbol(m.captures[1]))
        end
    end
    @test scalar_offers ⊆ scalar_names

    measure_offers = Set{Symbol}()
    for file in readdir(joinpath(src_root, "symbolic"); join = true)
        endswith(file, ".jl") || continue
        text = read(file, String)
        for m in eachmatch(r"_offer\(:([a-z_]+),", text)
            push!(measure_offers, Symbol(m.captures[1]))
        end
    end
    @test !isempty(measure_offers)
    @test measure_offers ⊆ measure_names
end

@testset "Scalar assumption predicates" begin
    x, y, u, v = variable.((:x, :y, :u, :v))

    # is_discardable
    @test SC.is_discardable(3.0)
    @test SC.is_discardable(x)
    @test SC.is_discardable(@λ(t -> log(t)))
    @test SC.is_discardable(2.0 * x)
    @test SC.is_discardable(TupleTerm(Any[x, 2.0 * y]))
    @test SC.is_discardable(NamedTupleTerm((:a, :b), Any[x, 3]))
    @test !SC.is_discardable(x + y)
    @test !SC.is_discardable(x * y)
    @test !SC.is_discardable(x[1])
    @test !SC.is_discardable(log(x))
    @test !SC.is_discardable(TupleTerm(Any[x, x[1]]))

    # is_eager_in
    @test SC.is_eager_in(x, x)
    @test !SC.is_eager_in(y, x)
    @test SC.is_eager_in(x + 1, x)
    @test SC.is_eager_in(IfTerm(symgt(x, 0), y, 1.0), x)
    @test !SC.is_eager_in(IfTerm(symgt(y, 0), x, 1.0), x)
    @test !SC.is_eager_in(IfTerm(symgt(y, 0), 1.0, x), x)
    @test !SC.is_eager_in(@λ(t -> t + x), x)
    @test SC.is_eager_in(LetTerm([u => x + 1, x => 2.0], x), x)
    @test !SC.is_eager_in(LetTerm([x => 2.0], x + 1), x)

    # only_valid_projections
    tup = TupleTerm(Any[x + 1, y + 2])
    rec = NamedTupleTerm((:a, :b), Any[x + 1, y + 2])
    @test SC.only_valid_projections(v[1] + v[2], v, tup)
    @test !SC.only_valid_projections(v[3], v, tup)
    @test !SC.only_valid_projections(v[true], v, tup)
    @test !SC.only_valid_projections(v + v[1], v, tup)
    @test SC.only_valid_projections(symfield(v, :a) + symfield(v, :b), v, rec)
    @test !SC.only_valid_projections(symfield(v, :c), v, rec)
    @test !SC.only_valid_projections(v, v, rec)

    # is_uniform_table_body
    i = variable(:i)
    @test SC.is_uniform_table_body(i)
    @test SC.is_uniform_table_body(abs2(2 * i - 1))
    @test !SC.is_uniform_table_body(x[i])
    @test !SC.is_uniform_table_body(1 / i)
    @test !SC.is_uniform_table_body(log(i))

    # is_regroup_safe_call
    @test SC.is_regroup_safe_call(+, Any[x, y], false)
    @test SC.is_regroup_safe_call(*, Any[x, y], true)
    @test SC.is_regroup_safe_call(^, Any[x, 2], false)
    @test !SC.is_regroup_safe_call(^, Any[x, -1], false)
    @test !SC.is_regroup_safe_call(^, Any[x, 0.5], false)
    @test !SC.is_regroup_safe_call(abs, Any[x], false)
    @test !SC.is_regroup_safe_call(<, Any[x, 0.0], false)
    @test SC.is_regroup_safe_call(log1pexp, Any[x], false)
    @test !SC.is_regroup_safe_call(log1pexp, Any[x], true)

    # is_known_nonnegative_finite & is_known_positive_finite
    @test SC.is_known_nonnegative_finite(0.0)
    @test SC.is_known_nonnegative_finite(3)
    @test !SC.is_known_nonnegative_finite(-0.1)
    @test !SC.is_known_nonnegative_finite(Inf)
    @test !SC.is_known_nonnegative_finite(NaN)
    @test !SC.is_known_nonnegative_finite(x)
    @test !SC.is_known_positive_finite(0.0)
    @test SC.is_known_positive_finite(0.5)
    @test !SC.is_known_positive_finite(Inf)
    @test !SC.is_known_positive_finite(x)
end

@testset "Measure assumption predicates" begin
    x, y, w, c = variable.((:x, :y, :w, :c))

    # preserves_zero_measure_root & is_redundant_zero_component
    @test S.preserves_zero_measure_root(ZeroMeasure())
    @test S.preserves_zero_measure_root(tosym(Normal()))
    @test S.preserves_zero_measure_root(tosym(Exponential()))
    @test S.preserves_zero_measure_root(LebesgueTerm())
    @test !S.preserves_zero_measure_root(DiracTerm(0.0))
    @test !S.preserves_zero_measure_root(tosym(Poisson(1.0)))
    @test !S.preserves_zero_measure_root(CountingTerm())
    @test !S.preserves_zero_measure_root(Product(Normal(), Normal()))
    @test !S.preserves_zero_measure_root(tosym(MvNormal(zeros(2), 1.0)))

    z_dirac = LogWeight(-Inf, DiracTerm(0.0))
    z_poiss = LogWeight(-Inf, Poisson(1.0))
    z_bern = LogWeight(-Inf, Bernoulli(0.5))
    @test S.is_redundant_zero_component(ZeroMeasure(), Any[ZeroMeasure(), tosym(Normal())], 1)
    @test !S.is_redundant_zero_component(ZeroMeasure(), Any[ZeroMeasure(), DiracTerm(0.0)], 1)
    @test !S.is_redundant_zero_component(z_dirac, Any[z_dirac, tosym(Normal())], 1)
    @test !S.is_redundant_zero_component(z_poiss, Any[z_poiss, tosym(Normal())], 1)
    @test S.is_redundant_zero_component(z_bern, Any[z_bern, tosym(Poisson(1.0))], 1)
    @test !S.is_redundant_zero_component(ZeroMeasure(), Any[ZeroMeasure(), ZeroMeasure()], 1)
    @test S.is_redundant_zero_component(ZeroMeasure(), Any[ZeroMeasure(), ZeroMeasure()], 2)

    # may_have_zero_weight
    @test S.may_have_zero_weight(ZeroMeasure())
    @test S.may_have_zero_weight(Scale(0.0, DiracTerm(0.0)))
    @test S.may_have_zero_weight(Scale(w, DiracTerm(0.0)))
    @test S.may_have_zero_weight(Weight(0.0, DiracTerm(0.0)))
    @test S.may_have_zero_weight(LogWeight(-Inf, DiracTerm(0.0)))
    @test S.may_have_zero_weight(LogWeight(w, DiracTerm(0.0)))
    @test !S.may_have_zero_weight(tosym(Normal()))
    @test !S.may_have_zero_weight(Scale(0.5, DiracTerm(0.0)))
    @test !S.may_have_zero_weight(LogWeight(-1000.0, DiracTerm(0.0)))
    @test !S.may_have_zero_weight(Weight(@λ(t -> t^2), Normal()))
    @test S.may_have_zero_weight(Weight(@λ(t -> t^2), Scale(w, Normal())))

    # has_common_root, invariant_root, has_fixed_reference
    @test S.has_common_root(Any[tosym(Normal()), tosym(Exponential())])
    @test !S.has_common_root(Any[DiracTerm(0.0), tosym(Normal())])
    @test S.invariant_root(tosym(Normal(x, 1.0)), x) == LebesgueTerm()
    @test S.invariant_root(DiracTerm(x), x) === nothing
    @test S.invariant_root(Power(Normal(), x), x) === nothing
    @test S.has_fixed_reference(Superpose(Scale(0.5, Normal(x, 1.0)), Scale(0.5, DiracTerm(2.0))), x)
    @test !S.has_fixed_reference(Superpose(Scale(0.5, Normal(2.0, 1.0)), Scale(0.5, DiracTerm(x))), x)
    @test !S.has_fixed_reference(IfTerm(x, Normal(), Poisson(2.0)), x)

    # is_sigma_finite & can_exchange_binds
    @test S.is_sigma_finite(tosym(Normal()))
    @test S.is_sigma_finite(LebesgueTerm())
    @test S.is_sigma_finite(CountingTerm())
    @test !S.is_sigma_finite(Scale(Inf, Normal()))
    @test !S.is_sigma_finite(LogWeight(w, Normal()))
    @test !S.is_sigma_finite(Weight(@λ(t -> exp(-t^2)), Normal()))
    h_dep = Lambda(y, Normal(x + y, 1.0))
    h_const = Lambda(y, Normal(x, 1.0))
    @test S.can_exchange_binds(tosym(Normal()), x, tosym(Cauchy()), h_dep)
    @test !S.can_exchange_binds(Scale(Inf, Normal()), x, tosym(Cauchy()), h_dep)
    @test !S.can_exchange_binds(LogWeight(w, Normal()), x, tosym(Cauchy()), h_dep)
    @test !S.can_exchange_binds(tosym(Normal()), x, tosym(Normal(x, 1.0)), h_dep)
    @test !S.can_exchange_binds(tosym(Normal()), x, tosym(Cauchy()), h_const)

    # finite support, one sign, moments, linear growth, iterated integration
    @test S.has_finite_support(tosym(Bernoulli(0.5)))
    @test S.has_finite_support(tosym(Binomial(4, 0.5)))
    @test !S.has_finite_support(tosym(Poisson(2.0)))
    @test S.has_one_sign(@λ(t -> t), tosym(Exponential()))
    @test S.has_one_sign(@λ(t -> abs2(t)), tosym(Normal()))
    @test !S.has_one_sign(@λ(t -> t), tosym(Normal()))
    @test S.has_scalar_moments(tosym(Normal()))
    @test !S.has_scalar_moments(tosym(Cauchy()))
    @test S.has_linear_growth(1.0 + abs(x), x)
    @test !S.has_linear_growth(exp(x^2), x)
    @test S.can_iterate_integral(@λ(t -> t), tosym(Normal()), @λ(z -> Normal(0.0, 1.0 + abs(z))))
    @test !S.can_iterate_integral(@λ(t -> t), tosym(Cauchy()), @λ(z -> Normal(0.0, 1.0 + abs(z))))
    @test !S.can_iterate_integral(@λ(t -> t), tosym(Normal()), @λ(z -> Normal(0.0, exp(z^2))))
    @test !S.can_iterate_integral(@λ(t -> t), LebesgueTerm(), @λ(z -> Normal()))

    # normalization & potential tilting & Gaussian factors
    @test S.is_normalizable(Scale(2.0, Normal()))
    @test !S.is_normalizable(LebesgueTerm())
    @test !S.is_normalizable(ZeroMeasure())
    @test S.can_drop_logweight_in_normalize(0.5)
    @test !S.can_drop_logweight_in_normalize(-Inf)
    @test !S.can_drop_logweight_in_normalize(Inf)
    @test !S.can_drop_logweight_in_normalize(@λ(t -> -t^2))
    @test !S.can_drop_logweight_in_normalize(LogDensity(Binomial(3, w), 4))

    @test S.can_tilt_from_lambda(Normal, (μ = 0.0, σ = 1.0), QuadraticPotential(2.0, c, 0.0))
    @test !S.can_tilt_from_lambda(Normal, (μ = 0.0, σ = 1.0), QuadraticPotential(-2.0 * c, 0.0, 0.0))
    @test !S.can_tilt_from_lambda(Normal, (μ = 0.0, σ = 1.0), QuadraticPotential(Inf, 0.0, 0.0))
    @test S.can_tilt_from_lambda(Beta, (α = 2.5, β = 3.1), LogMonomialPotential(-0.75, 0.2, 0.0))
    @test !S.can_tilt_from_lambda(Beta, (α = 2.0, β = 2.0), LogMonomialPotential(c, 0.0, 0.0))
    @test S.can_tilt_from_lambda(Gamma, (k = 2.0, logλ = 0.0), LogLinearPotential(2.0, 3.0, 0.0))
    @test !S.can_tilt_from_lambda(Gamma, (k = 2.0, logλ = 0.0), LogLinearPotential(0.0, -c, 0.0))

    L = [1.0 0.0; 0.3 0.8]
    @test S.has_full_rank_gaussian_factors((σ = L,), (σ = 1.0,), x)
    @test !S.has_full_rank_gaussian_factors((σ = zeros(2, 2),), (σ = 1.0,), x)
    @test !S.has_full_rank_gaussian_factors((σ = L,), (σ = ones(2, 2),), x)
    @test !S.has_full_rank_gaussian_factors((σ = L,), (σ = zeros(3, 2),), x)
    @test !S.has_full_rank_gaussian_factors((σ = L,), (σ = exp(x),), x)
end

@testset "Invalid equivalences are excluded from the e-graph before extraction" begin
    a, n, x, η, w, p, c = variable.((:a, :n, :x, :η, :w, :p, :c))

    # Scalar strictness and protected sum contexts
    senv = StageEnv(model_args = [n], conditioned = [x], eval_vars = [a])
    g_dead = saturated_graph(LetTerm([variable(:u) => x[1]], 0.0), SC.assemble_codegen_theory(senv); phase = :scalar)
    @test !in_class(g_dead, 0.0)

    g_tab = saturated_graph(Tabulate(1:3, @λ(i -> 1 / x[i]))[1], SC.BINDER_THEORY; phase = :scalar)
    @test !in_class(g_tab, 1 / x[1])

    protected_sum = 1 / Sum(1:n, @λ(i -> a * x[i]))
    g_sum = saturated_graph(SC._protect_sums(protected_sum), SC.assemble_codegen_theory(senv); phase = :scalar)
    @test !in_class(g_sum, SC._protect_sums(1 / (a * Sum(1:n, @λ(i -> x[i])))))

    # EQUIV_TRACE isolation: only binder and deterministic pushforward rewrites are admitted
    trace_rules = S.assemble_egraph_theory(; equivalence = EQUIV_TRACE)
    @test !in_class(saturated_graph(tosym(Bernoulli(p = logistic(η))), trace_rules), Bernoulli(logitp = η))
    @test !in_class(saturated_graph(IndexedProduct(1:3, @λ(i -> Normal())), trace_rules), Power(Normal(), 3))
    @test !in_class(saturated_graph(SymBind(Normal(), @λ(t -> Cauchy())), trace_rules), Cauchy())
    chain = SymBind(Normal(), @λ(z -> SymBind(Cauchy(), @λ(t -> Normal(z + t, 1.0)))))
    exchanged = SymBind(Cauchy(), @λ(t -> SymBind(Normal(), @λ(z -> Normal(z + t, 1.0)))))
    @test !in_class(saturated_graph(chain, trace_rules), exchanged)
    @test !in_class(saturated_graph(SymBind(Normal(), @λ(t -> Normal(t, 1.0))), trace_rules), Normal(0.0, sqrt(2.0)))
    composed = SymPushforward(@λ(t -> t + 1), SymPushforward(@λ(u -> 2u), Normal()))
    @test in_class(saturated_graph(composed, trace_rules), SymPushforward(@λ(u -> 2u + 1), Normal()))

    # Measure-level Fubini, Tonelli, reference and normalization rejections in the full e-graph
    full_rules = S.assemble_egraph_theory()
    for bad_outer in (Scale(Inf, Normal()), LogWeight(w, Normal()))
        t = SymBind(bad_outer, @λ(z -> SymBind(Cauchy(), @λ(u -> Normal(z + u, 1.0)))))
        alt = SymBind(Cauchy(), @λ(u -> SymBind(bad_outer, @λ(z -> Normal(z + u, 1.0)))))
        @test !in_class(saturated_graph(t, full_rules), alt)
    end
    dep = SymBind(Normal(), @λ(z -> SymBind(Normal(z, 1.0), @λ(u -> Normal(z + u, 1.0)))))
    dep_swapped = SymBind(Normal(x, 1.0), @λ(u -> SymBind(Normal(), @λ(z -> Normal(z + u, 1.0)))))
    @test !in_class(saturated_graph(dep, full_rules), dep_swapped)

    heavy = Integral(identity, SymBind(Cauchy(), @λ(z -> Normal(0.0, 1.0 + abs(z)))))
    @test !in_class(saturated_graph(heavy, full_rules), 0.0)

    moving_joint = Joint(Binomial(4, 0.5), @λ(k -> Superpose(Scale(0.5, Normal(2, 1)), Scale(0.5, DiracTerm(k)))))
    moving_cond = condition_measure(moving_joint, 2, 2)
    invalid_weighted = LogWeight(@λ(k -> LogDensity(Superpose(Scale(0.5, Normal(2, 1)), Scale(0.5, DiracTerm(k))), 2)), Binomial(4, 0.5))
    @test !in_class(saturated_graph(moving_cond, full_rules), invalid_weighted)

    impossible = Normalize(LogWeight(LogDensity(Binomial(3, p), 4), Beta(2.0, 2.0)))
    @test !in_class(saturated_graph(impossible, full_rules), Beta(6.0, 1.0))
end

@testset "Regression: zero weights preserve non-Lebesgue roots and variate spaces" begin
    y = variable(:y)
    full_rules = S.assemble_egraph_theory()

    m_atom = Superpose(Scale(0.0, DiracTerm(0.0)), Normal())
    @test !in_class(saturated_graph(m_atom, full_rules), Normal())
    @test !in_class(saturated_graph(LogDensity(m_atom, 0.0), full_rules), LogDensity(Normal(), 0.0))
    for x in (0.0, 0.5)
        expected = logdensityof(materialize(m_atom), x)
        @test logdensityof(materialize(simplify(m_atom)), x) == expected
        @test logdensityof(materialize(simplify(simplify(m_atom))), x) == expected
        for optimize in (true, false)
            run = bind_stages!(StagedRunner(compile_measure_logdensity(m_atom, y; optimize)))
            @test run(; y = x) == expected
        end
    end
    @test logdensityof(materialize(simplify(m_atom)), 0.0) == -Inf

    m_count = Superpose(Scale(0.0, Poisson(1.0)), Normal())
    @test !in_class(saturated_graph(m_count, full_rules), Normal())
    for x in (0, 0.0, 0.5, -1)
        @test logdensityof(materialize(simplify(m_count)), x) == logdensityof(materialize(m_count), x)
    end
    @test logdensityof(materialize(simplify(m_count)), 0) == -Inf

    m_prod = Scale(0.0, Product(Normal(), Normal()))
    @test !in_class(saturated_graph(m_prod, full_rules), ZeroMeasure())
    @test logdensityof(materialize(simplify(m_prod)), (0.5, 0.5)) == -Inf
    @test_throws ArgumentError logdensityof(materialize(simplify(m_prod)), 0.5)

    # Matching roots still simplify cleanly.
    @test simplify(Superpose(Scale(0.0, Bernoulli(0.5)), Poisson(1.0))) == tosym(Poisson(1.0))
    @test simplify(Superpose(Scale(0.0, Exponential()), Normal())) == tosym(Normal())

    # Idempotence on a zero-weight fixed-atom posterior.
    k = variable(:k)
    w = IfTerm(k, 0.7, 0.0)
    l = Superpose(Scale(1.0 - w, Normal(2.0, 1.0)), Scale(w, DiracTerm(2)))
    post = simplify(normalize_measure(condition_measure(Joint(Bernoulli(0.3), Lambda(k, l)), 2, 2)))
    post2 = simplify(post)
    @test alphaequiv(post, post2)
    @test exp(logdensityof(materialize(post), true)) ≈ 1.0
    @test exp(logdensityof(materialize(post2), true)) ≈ 1.0
end

@testset "Regression: unconstrained Lambda tilts do not assume coefficient signs" begin
    c = variable(:c)
    full_rules = S.assemble_egraph_theory()

    m_norm = LogWeight(@λ(x -> c * x^2), Normal(0.0, 1.0))
    @test simplify(m_norm) isa LogWeight
    @test logdensityof(materialize(simplify(m_norm); c = 0.25), 1.0) ≈
          logdensityof(materialize(m_norm; c = 0.25), 1.0)
    # Check e-graph does not eagerly produce a Dist(Normal, ...) tilt for unconstrained c.
    g_norm = saturated_graph(m_norm, full_rules)
    @test !any(n -> v_isexpr(n) && get_constant(g_norm, v_head(n)) === LogWeight &&
                    g_norm[v_children(n)[1]].data.term isa GetField, g_norm[g_norm.root].nodes)

    m_overflow = LogWeight(@λ(x -> -(c^2) * x^2), Normal(0.0, 1.0))
    @test logdensityof(materialize(simplify(m_overflow); c = 1e200), 1.0) == -Inf

    m_beta = LogWeight(@λ(p -> c * log(p)), Beta(2.0, 2.0))
    @test logdensityof(materialize(simplify(m_beta); c = -3.0), 0.5) ≈
          logdensityof(materialize(m_beta; c = -3.0), 0.5)

    m_gamma = LogWeight(@λ(x -> c * x), Gamma(k = 2.0, logλ = 0.0))
    @test logdensityof(materialize(simplify(m_gamma); c = 0.5), 1.0) ≈
          logdensityof(materialize(m_gamma; c = 0.5), 1.0)
end

@testset "Regression: 0 * Inf preserves zero mass and -Inf log-density" begin
    w = variable(:w)
    m = SymBind(Scale(w, LebesgueTerm()), @λ(x -> Normal()))
    s = simplify(m)
    @test logdensityof(materialize(s; w = 0.0), 0.5) == -Inf
    @test massof(materialize(s; w = 0.0)) == 0.0
    @test materialize(simplify(Mass(m)); w = 0.0) == 0.0
    @test materialize(simplify(LogMass(m)); w = 0.0) == -Inf
    @test massof(materialize(s; w = 2.0)) == Inf
    @test logdensityof(materialize(s; w = 2.0), 0.5) == Inf
    @test materialize(simplify(Mass(m)); w = 2.0) == Inf
    @test materialize(simplify(LogMass(m)); w = 2.0) == Inf
end

@testset "E-class rooted-density frontier agrees across all materializable candidates" begin
    cases = (
        (Superpose(Scale(0.0, DiracTerm(0.0)), Normal()), (0.0, 0.5, (0.5, 0.5))),
        (Superpose(Scale(0.0, Poisson(1.0)), Normal()), (0, 0.0, 0.5, -1)),
        (Superpose(Scale(0.0, Bernoulli(0.5)), Poisson(1.0)), (0, 1, -1, 0.5)),
        (Superpose(Scale(0.4, Normal()), Scale(0.6, Exponential())), (-0.5, 0.0, 0.5)),
        (Scale(0.0, Product(Normal(), Normal())), ((0.5, 0.5), 0.5)),
        (Scale(2.0, Normal(1.0, 0.5)), (-1.0, 0.0, 1.5)),
        (LogWeight(LogMonomialPotential(2.0, 3.0, 0.5), Beta(2.0, 3.0)), (0.2, 0.7, -0.1)),
        (LogWeight(QuadraticPotential(1.5, 0.4, -0.2), Normal(0.5, 1.2)), (-1.0, 0.5, 2.0)),
    )
    full_rules = S.assemble_egraph_theory()
    for (term, points) in cases
        g = saturated_graph(term, full_rules)
        ref_measure = materialize(term)
        ref_mass = safe_outcome(() -> float(MeasureBase.asnonstatic(massof(ref_measure))))
        ref_scores = [safe_outcome(() -> Float64(logdensityof(ref_measure, pt))) for pt in points]
        checked = 0
        for n in g[g.root].nodes
            cand = node_term(g, n)
            m = safe_outcome(() -> materialize(cand))
            m isa AbstractMeasure || continue
            checked += 1
            cand_mass = safe_outcome(() -> float(MeasureBase.asnonstatic(massof(m))))
            if ref_mass isa Real && cand_mass isa Real
                @test isequal(cand_mass, ref_mass) || isapprox(cand_mass, ref_mass; rtol = 1e-11, atol = 1e-11)
            end
            for (pt, expected) in zip(points, ref_scores)
                actual = safe_outcome(() -> Float64(logdensityof(m, pt)))
                if expected isa Real && actual isa Real
                    @test isequal(actual, expected) || isapprox(actual, expected; rtol = 1e-11, atol = 1e-11)
                else
                    @test actual === expected
                end
            end
        end
        @test checked >= 1
    end
end

end # module
