# Semantic equivalence levels, shared rewrite preconditions, and rule contracts for measures.
#
# Each predicate below certifies a precondition conservatively: `true` means the compiler has
# established the condition; `false` (or `nothing`) means the rewrite must decline.

"""
    objective_equivalence(objective::AbstractObjective) -> SemanticEquivalence

The [`SemanticEquivalence`](@ref) relation required by `objective`:
- [`GenerativeTraceObjective`](@ref): `EQUIV_TRACE`
- [`SimplicityObjective`](@ref) and [`DensityObjective`](@ref): `EQUIV_ROOTED_DENSITY`
- [`CollapsedSamplingObjective`](@ref): `EQUIV_MEASURE`
"""
objective_equivalence(::GenerativeTraceObjective) = EQUIV_TRACE
objective_equivalence(::Union{SimplicityObjective,DensityObjective}) = EQUIV_ROOTED_DENSITY
objective_equivalence(::CollapsedSamplingObjective) = EQUIV_MEASURE

"""
    MEASURE_RULE_CONTRACTS

Soundness contracts for every measure e-graph rule in `Symbolic`, pairing each rule or
[`explain`](@ref) proposal tag with its theory group, strongest preserved equivalence
(`:trace`, `:rooted_density`, or `:measure`), required assumptions, and justification.
"""
const MEASURE_RULE_CONTRACTS = (
    # Trace-preserving rules (admitted under EQUIV_TRACE as well as weaker modes)
    RuleContract(
        :binder, :bind, :trace,
        (:reserved_freevars, :discardable_or_eager, :only_valid_projections),
        "Shared hygienic beta-reduction, let shrinking and record projection preserve exact draw values and RNG consumption.",
    ),
    RuleContract(
        :pushforward_identity, :pushforward_product, :trace,
        (:unary_identity_map,),
        "Pushing a measure forward along the identity map produces the same measure, root and draws.",
    ),
    RuleContract(
        :pushforward_dirac, :pushforward_product, :trace,
        (:deterministic_atom,),
        "Pushing a point mass forward along f yields the point mass at f(x) without consuming RNG draws.",
    ),
    RuleContract(
        :pushforward_compose, :pushforward_product, :trace,
        (:unary_maps, :reserved_freevars),
        "Composing two unary transparent maps in a pushforward preserves both the image law and the underlying draw.",
    ),
    # Rooted-density-preserving rules (admitted under EQUIV_ROOTED_DENSITY and EQUIV_MEASURE)
    RuleContract(
        :algebra, :algebra, :rooted_density,
        (:real_scalar_arithmetic,),
        "Rewriting double negation and sigmoid ratios to logistic preserves the real-valued parameter formula.",
    ),
    RuleContract(
        :link_reparam, :statistical, :rooted_density,
        (:valid_family_parameters,),
        "Canonical link parameterizations describe the same distribution on the same root measure with better tail stability.",
    ),
    RuleContract(
        :combine_weights, :cone_weight, :rooted_density,
        (:reserved_freevars, :matching_potential_family),
        "Nested log-weights add pointwise in log space without altering the underlying base measure or its root.",
    ),
    RuleContract(
        :posterior, :cone_weight, :rooted_density,
        (:valid_family_parameters, :valid_tilted_parameters),
        "Conjugate or structured log-potential tilts factor into constant log-evidence and a normalized family on the same root.",
    ),
    RuleContract(
        :predictive, :cone_weight, :rooted_density,
        (:valid_family_parameters, :finite_power_dims, :independent_observation),
        "The log-density of an i.i.d. power likelihood integrated against a conjugate prior equals the tilted measure's log-evidence.",
    ),
    RuleContract(
        :nested_density, :cone_weight, :rooted_density,
        (:elimination_needed, :checked_variate_shape),
        "Expanding composite LogDensity queries exposes nested marginals to saturation while retaining variate shape checks.",
    ),
    RuleContract(
        :let_query, :mass_marginal, :rooted_density,
        (:can_drop_logweight_in_normalize,),
        "Pushing Normalize, Mass and LogMass inside a sequential let preserves scope and checks closed evidence for finiteness.",
    ),
    RuleContract(
        :product_projection, :pushforward_product, :rooted_density,
        (:unary_projection, :preserves_omitted_mass),
        "Projecting a product or joint onto a subset of coordinates retains the total mass of omitted factors.",
    ),
    RuleContract(
        :bind_dirac, :bind, :rooted_density,
        (:deterministic_atom,),
        "Binding a point mass DiracTerm(x) into kernel k evaluates k(x) directly.",
    ),
    RuleContract(
        :bind_scale, :bind, :rooted_density,
        (:zero_times_infinity_is_zero,),
        "Positive scalar factors commute out of SymBind and SymPushforward while preserving 0 * Inf = 0.",
    ),
    RuleContract(
        :bind_deterministic, :bind, :rooted_density,
        (:unary_kernel,),
        "Binding into a deterministic Dirac kernel equals the corresponding pushforward (or the base measure for identity).",
    ),
    RuleContract(
        :unused_draw, :bind, :rooted_density,
        (:constant_kernel, :preserves_omitted_mass),
        "Dropping an unused outer draw in SymBind multiplies the inner measure by the outer measure's total mass.",
    ),
    RuleContract(
        :tuple_joint, :bind, :rooted_density,
        (:unary_kernel,),
        "A tuple Joint with a constant kernel is a Product; with a Dirac base it is a deterministic pairing pushforward.",
    ),
    RuleContract(
        :bind_map, :bind, :rooted_density,
        (:unary_maps, :reserved_freevars),
        "Composing a pushforward before a bind composes the map into the kernel.",
    ),
    RuleContract(
        :map_bind, :bind, :rooted_density,
        (:unary_maps, :reserved_freevars),
        "Pushing a bind forward pushes each conditional kernel output forward under a fresh binder.",
    ),
    RuleContract(
        :bind_reassociate, :bind, :rooted_density,
        (:unary_kernel, :non_constant_continuation, :reserved_freevars),
        "Giry monad associativity reassociates nested SymBinds when continuations are non-constant so saturation terminates.",
    ),
    RuleContract(
        :exchange, :bind, :rooted_density,
        (:independent_draw, :sigma_finite, :non_constant_continuation, :reserved_freevars),
        "Fubini-Tonelli commutes independent outer draws in nested SymBinds when both measures are proven sigma-finite.",
    ),
    RuleContract(
        :conjugacy, :conjugacy, :rooted_density,
        (:valid_family_parameters, :full_rank_gaussian_factors, :affine_mean),
        "Integrating a conjugate prior-likelihood pair yields the analytic marginal distribution on the likelihood's root.",
    ),
    RuleContract(
        :mixture_superpose, :mixture, :rooted_density,
        (:redundant_zero_component,),
        "Simplifying Superpose drops zero-mass components only when a surviving component covers the same root and variate space.",
    ),
    RuleContract(
        :mixture_distribute, :mixture, :rooted_density,
        (:unary_kernel,),
        "Pushforward and bind are linear in both arguments over finite superpositions of measures.",
    ),
    RuleContract(
        :mixture_factor_weight, :mixture, :rooted_density,
        (:scalar_logweight,),
        "Constant (non-functional) log-weights factor out of SymBind and SymPushforward.",
    ),
    RuleContract(
        :superpose, :mixture, :rooted_density,
        (:common_root,),
        "LogDensity of a Superpose adds component densities via logaddexp only when all components share a common root measure.",
    ),
    RuleContract(
        :finite_sum, :mixture, :rooted_density,
        (:finite_support, :invariant_root),
        "Marginalizing a finite latent state sums conditional log-densities only when the conditional root does not vary with the state.",
    ),
    RuleContract(
        :finite_posterior, :mixture, :rooted_density,
        (:finite_support, :fixed_reference),
        "Tilting a Bernoulli or Categorical prior produces its exact log-evidence and normalized discrete posterior.",
    ),
    RuleContract(
        :finite_mass, :mixture, :rooted_density,
        (:finite_support, :unary_kernel),
        "Total mass of a functionally weighted finite-support measure sums weighted state probabilities in log space.",
    ),
    RuleContract(
        :integral_dirac, :integral, :rooted_density,
        (:deterministic_atom,),
        "Integrating f against DiracTerm(x) evaluates f(x).",
    ),
    RuleContract(
        :integral_pushforward, :integral, :rooted_density,
        (:reserved_freevars,),
        "Change of variables rewrites Integral(f, SymPushforward(g, m)) as Integral(f ∘ g, m).",
    ),
    RuleContract(
        :iterated_integral, :integral, :rooted_density,
        (:can_iterate_integral,),
        "Iterating Integral(f, SymBind(m, k)) requires one sign (Tonelli), finite normalizable support, or a proven L1 bound (Fubini).",
    ),
    RuleContract(
        :integral_superpose, :integral, :rooted_density,
        (:linearity_of_integration,),
        "Integration distributes linearly over finite superpositions of measures.",
    ),
    RuleContract(
        :integral_weight, :integral, :rooted_density,
        (:one_sign_for_infinite_weight, :zero_weight_annihilates),
        "Factoring a constant weight out of an integral guards infinite weights unless the integrand has known sign.",
    ),
    RuleContract(
        :scalar_moment, :integral, :rooted_density,
        (:valid_family_parameters, :scalar_moments_exist, :affine_or_quadratic),
        "Analytic first and second moments apply only to families whose moments exist at all valid parameters.",
    ),
    RuleContract(
        :mass_integral, :integral, :rooted_density,
        (:unary_kernel,),
        "Total mass of a weighted measure or dependent bind/joint equals the integral of its weight or conditional mass.",
    ),
    RuleContract(
        :indexed_power, :indexed_product, :rooted_density,
        (:constant_kernel, :matching_index_arity_and_shape),
        "Collapsing an IndexedProduct to a Power requires a constant kernel of matching arity over arrays of equal finite shape.",
    ),
    RuleContract(
        :relative_density, :reference_rel, :rooted_density,
        (:nonzero_scalar_weights, :alpha_or_matching_structure),
        "Relative log-densities peel off explicit weights and factor coordinate-wise when neither measure may vanish and both share structure.",
    ),
)

###############################################################################
# Reference-measure and root-preservation assumptions

"""
    has_common_root(parts) -> Bool

Whether every component in `parts` has a known standard [`root_measure`](@ref) and all
components share the exact same root. Required before adding component densities in a
[`Superpose`](@ref).
"""
has_common_root(parts) = _common_root(parts) !== nothing

"""
    invariant_root(m, x::Variable) -> Union{SymTerm,Nothing}

The [`root_measure`](@ref) of `m` if it is known and does not depend on the latent variable
`x`, or `nothing` otherwise. Used both when summing out a finite latent state and when
checking whether a conditional likelihood keeps a fixed reference.
"""
function invariant_root(m, x::Variable)
    r = root_measure(m)
    return r === nothing || x in freevars(r) ? nothing : r
end
const _invariant_root = invariant_root

"""
    has_fixed_reference(m, x::Variable) -> Bool

Whether `LogDensity(m, y)` compares densities against the same observation reference measure
for every value of the latent variable `x`. Required for automatic conditioning
(`reference = :auto`) via Bayes' rule.
"""
has_fixed_reference(m, x::Variable) = !(x in freevars(m)) || invariant_root(m, x) !== nothing
has_fixed_reference(m::Union{HalfTerm,Scale,Weight,LogWeight,RestrictTerm}, x::Variable) =
    has_fixed_reference(m.base, x)
has_fixed_reference(m::Normalize, x::Variable) = has_fixed_reference(m.measure, x)
has_fixed_reference(m::Superpose, x::Variable) = all(p -> has_fixed_reference(p, x), m.components)
has_fixed_reference(m::Union{Product,NamedProduct}, x::Variable) = all(p -> has_fixed_reference(p, x), m.factors)
const _fixed_reference = has_fixed_reference

"""
    preserves_zero_measure_root(m) -> Bool

Whether replacing a zero-weighted `m` with [`ZeroMeasure`](@ref) preserves both its variate
space (`ℝ`) and its implicit reference measure (`LebesgueTerm()`).
"""
preserves_zero_measure_root(m) = m isa ZeroMeasure || root_measure(m) == LebesgueTerm()

"""
    is_redundant_zero_component(component, parts, index::Int) -> Bool

Whether `parts[index]` has zero mass and dropping it from `Superpose(parts)` preserves both
the variate space and the implicit reference measure (`rootmeasure`).
"""
function is_redundant_zero_component(component, parts, index::Int)
    _is_zero(component) || return false
    r = root_measure(component)
    for (j, other) in enumerate(parts)
        j == index && continue
        # Keep one representative when every matching component has zero mass.
        (!_is_zero(other) || j < index) || continue
        (isequal(component, other) || r !== nothing && root_measure(other) == r) && return true
    end
    return false
end

"""
    may_have_zero_weight(m) -> Bool

Whether `m` has (or may take at runtime) a zero scalar multiplier, which removes the
support of its base measure. Functional weights materialize as density measures and
inherit the base's support. Required to be `false` on both measures before simplifying
`LogDensityRel` by cancelling identical terms or factoring out scalar log-weights.
"""
may_have_zero_weight(_) = false
may_have_zero_weight(::ZeroMeasure) = true
function may_have_zero_weight(m::Union{Scale,Weight,LogWeight})
    w = first(TI.arguments(m))
    if !is_function(w)
        w isa Real && w > (m isa LogWeight ? -Inf : 0) || return true
    end
    return may_have_zero_weight(m.base)
end
const _may_have_zero_weight = may_have_zero_weight

###############################################################################
# Normalization and sigma-finiteness assumptions

"""
    is_normalizable(m) -> Bool

Whether `m` has a statically certified finite log-mass (so `0 < mass(m) < Inf`).
"""
is_normalizable(m) = (ℓ = total_mass(Logarithmic(), m); ℓ isa Real && isfinite(ℓ))
const _is_normalizable = is_normalizable

"""
    can_drop_logweight_in_normalize(ℓ) -> Bool

Whether `Normalize(LogWeight(ℓ, base))` may drop the log-weight `ℓ` and normalize `base`
directly. Requires `ℓ` to be non-functional and not a known impossible observation or
non-finite constant.
"""
can_drop_logweight_in_normalize(ℓ) = !is_function(ℓ)
can_drop_logweight_in_normalize(ℓ::Real) = isfinite(ℓ)
function can_drop_logweight_in_normalize(ℓ::GetField)
    t = ℓ.obj
    ℓ.field === :evidence && t isa SymCall || return true
    if t.op === _normal_batch
        stats = last(t.args)
        isempty(freevars(stats)) && !_finite_if_known(symfield(stats, :rms)) && return false
    end
    return _finite_if_known(ℓ)
end
function can_drop_logweight_in_normalize(ℓ::SymCall)
    if ℓ.op in (_binomial_evidence, _poisson_evidence)
        return _finite_if_known(symfield(last(ℓ.args), :c)) && _finite_if_known(ℓ)
    end
    ℓ.op in (_beta_evidence, _gamma_evidence) || return true
    # The data alone can establish impossibility even for an unknown prior.
    c = last(ℓ.args)
    return _finite_if_known(c) && _finite_if_known(ℓ)
end
function can_drop_logweight_in_normalize(ℓ::Union{LogDensity,LogDensityRel})
    d = ℓ isa LogDensity ? ℓ.measure : ℓ.target
    d isa ZeroMeasure && return false
    if d isa Dist && d.ctor in (BetaBinomial, Binomial, NegativeBinomial, Bernoulli) && ℓ.point isa Real
        p = parameters(d)
        # The prior parameters can be unknown even when the data are impossible.
        isinteger(ℓ.point) && ℓ.point >= 0 || return false
        n = d.ctor === Bernoulli ? 1 : get(p, :n, nothing)
        n isa Real && ℓ.point > n && return false
    elseif d isa Dist && d.ctor === DirichletMultinomial && ℓ.point isa AbstractVector
        p = parameters(d)
        categories = get(p, :α, get(p, :logα, get(p, :μ, nothing)))
        categories isa AbstractVector && length(categories) != length(ℓ.point) && return false
        if p.n isa Real
            MeasureTheory._counts_add_up(p.n, ℓ.point) || return false
        else
            all(MeasureTheory._isnonneg_int, ℓ.point) || return false
        end
    end
    return _finite_if_known(ℓ)
end
can_drop_logweight_in_normalize(ℓ::Reduction) =
    !(ℓ.monoid isa SymbolicCodegen.LogSumExpMonoid) || _finite_if_known(ℓ)
can_drop_logweight_in_normalize(ℓ::LetTerm) = _finite_if_known(ℓ)
const _can_normalize = can_drop_logweight_in_normalize

"""
    is_sigma_finite(m) -> Bool

Whether `m` is statically certified to be σ-finite (either finite mass, or standard
`Lebesgue(ℝ)` / `Counting(ℤ)`). Unknown mass and infinite scales return `false`.
"""
function is_sigma_finite(m)
    ℓ = total_mass(Logarithmic(), m)
    return ℓ isa Real && ℓ < Inf
end
is_sigma_finite(m::LebesgueTerm) = m.domain isa MeasureBase.RealValues
is_sigma_finite(m::CountingTerm) = m.domain isa MeasureBase.IntegerValues
const _sigma_finite = is_sigma_finite

"""
    can_exchange_binds(m, x::Variable, n, h) -> Bool

Whether `SymBind(m, Lambda(x, SymBind(n, h)))` may commute the two draws by Fubini-Tonelli:
`h` is unary and non-constant, `n` does not depend on `x`, `x` occurs free in `h`, and both
`m` and `n` are certified [`is_sigma_finite`](@ref).
"""
function can_exchange_binds(m, x::Variable, n, h)
    _unary(h) || return false
    x in freevars(n) && return false
    x in freevars(h) && !_constant(h) || return false
    return is_sigma_finite(m) && is_sigma_finite(n)
end

###############################################################################
# Finite support, integration, potential tilt and Gaussian factor assumptions

"""
    has_finite_support(m) -> Bool

Whether `m` has a known finite discrete support domain enumerable in one loop.
"""
has_finite_support(m) = _support(m) !== nothing

"""
    has_one_sign(f, m) -> Bool

Whether integrand `f` is certified to have a single sign almost everywhere under `m`, so
Tonelli's theorem and infinite-weight scaling cannot cancel two infinite tails.
"""
function has_one_sign(f, m)
    m isa DiracTerm && return true
    _unary(f) || return false
    if _identity(f) && m isa Dist && m.ctor in (Beta, Gamma, Poisson, Bernoulli, Binomial, Exponential)
        return are_valid(m)
    end
    t = f.body
    return _constant(f) || _square_argument(t) !== nothing || t isa SymCall && t.op in (abs, sqrt, exp)
end
const _one_sign = has_one_sign

"""
    has_scalar_moments(m) -> Bool

Whether `m` is a valid parametric family whose first and second scalar moments are finite
for all valid parameter values.
"""
has_scalar_moments(m) = m isa Dist && are_valid(m) &&
    m.ctor in (Normal, Beta, Gamma, Poisson, Bernoulli, Binomial, Uniform, Exponential)
const _has_scalar_moments = has_scalar_moments

"""
    has_linear_growth(t, x::Variable) -> Bool

Whether `t` is bounded by `a + b * abs(x)` with `a` and `b` independent of `x`.
"""
function has_linear_growth(t, x::Variable)
    x in freevars(t) || return true
    t isa SymCall && t.op in (abs, +, -) && return all(u -> has_linear_growth(u, x), t.args)
    return _affine_mean(t, x) !== nothing
end
const _linear_growth = has_linear_growth

"""
    can_iterate_integral(f, m, k) -> Bool

Whether `Integral(f, SymBind(m, k))` may be iterated as `Integral(x -> Integral(f, k(x)), m)`
by Tonelli's theorem (one sign or `DiracTerm`), finite normalizable summation, or a certified
joint `L¹` bound (Fubini).
"""
function can_iterate_integral(f, m, k)
    (m isa DiracTerm || has_one_sign(f, k.body)) && return true
    (has_finite_support(m) || _constant(k)) && return is_normalizable(m)
    d = k.body
    d isa Dist && are_valid(d) && _unary(f) || return false
    has_linear_growth(f.body, only(f.vars)) || return false
    d.ctor in (Beta, Bernoulli) && return is_normalizable(m)
    # E|μ + σZ| ≤ |μ| + σ for standard Normal Z.
    d.ctor === Normal && has_scalar_moments(m) || return false
    p, x = parameters(d), only(k.vars)
    σ = _normal_sd(p)
    return σ !== nothing && has_linear_growth(get(p, :μ, 0.), x) && has_linear_growth(σ, x)
end
const _can_iterate = can_iterate_integral

function _valid_tilted_shape(shape, delta)
    s = _increment(shape, delta)
    return s isa Real ? MeasureTheory._ispos_real(s) : MeasureTheory._isnonneg_real(delta)
end

"""
    can_tilt_from_lambda(ctor, prior::NamedTuple, potential::AbstractLogPotential) -> Bool

Whether a log-potential recognized syntactically from an unconstrained `Lambda` has certified
valid posterior/tilt parameters for all finite values of its free variables.
"""
can_tilt_from_lambda(_, _, _) = false
can_tilt_from_lambda(::Type{Beta}, prior::NamedTuple{(:α, :β)}, p::LogMonomialPotential) =
    _valid_tilted_shape(prior.α, p.a) && _valid_tilted_shape(prior.β, p.b)
function can_tilt_from_lambda(::Type{Gamma}, prior::NamedTuple, p::LogLinearPotential)
    pars = _gamma_params(prior)
    return pars !== nothing && _valid_tilted_shape(first(pars), p.a) && MeasureTheory._isnonneg_real(p.b)
end
can_tilt_from_lambda(::Type{Normal}, ::NamedTuple, p::QuadraticPotential) =
    MeasureTheory._isnonneg_real(p.J)

"""
    has_full_rank_gaussian_factors(prior_scatter, noise_scatter, x::Variable) -> Bool

Whether both Gaussian scatter parameter tuples represent square full-rank factors and the
observation noise does not depend on the latent variable `x`.
"""
has_full_rank_gaussian_factors(prior_scatter, noise_scatter, x::Variable) =
    !(x in freevars(tosym(noise_scatter))) && _full_scatter(noise_scatter) && _full_scatter(prior_scatter)
