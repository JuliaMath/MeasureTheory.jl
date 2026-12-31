# Query-directed optimization, equality saturation (`Metatheory` v3 `EGraph{SymTerm}`),
# and cost-guided extraction for `MeasureTheory.Symbolic`.

abstract type AbstractObjective end

struct SimplicityObjective <: AbstractObjective end
struct CollapsedSamplingObjective <: AbstractObjective end
struct GenerativeTraceObjective <: AbstractObjective end
struct DensityObjective <: AbstractObjective end

function _simplicity_cost(n::VecExpr, @nospecialize(op), costs)::Float64
    v_isexpr(n) || return 1.0
    s = isempty(costs) ? 0.0 : sum(costs)
    op === kw && return s
    op === TupleTerm && return 0.5 + s
    # Transcendental & inverse-link operations cost more than canonical kw forms
    if op === exp || op === log || op === logistic
        return 12.0 + s
    elseif op === inv || op === (/)
        return 4.0 + s
    elseif op === sqrt
        return 3.0 + s
    elseif op === SymBind || op === Joint || op === Marginal || op === Disintegrate || op === Conditioned
        # Strongly prefer closed-form / collapsed marginals and posteriors
        return 40.0 + s
    elseif op === IndexedProduct
        # Prefer `Power(d, n)` over `IndexedProduct(1:n, _ -> d)` when `i`-invariant
        return 15.0 + s
    elseif op === Power
        return 2.0 + s
    end
    return 1.0 + s
end

function _generative_cost(n::VecExpr, @nospecialize(op), costs)::Float64
    v_isexpr(n) || return 1.0
    s = isempty(costs) ? 0.0 : sum(costs)
    op === kw && return s
    if op === SymBind || op === Joint
        # Strictly positive cost that prefers keeping explicit generative stages
        # over variance-convolved `sqrt(s^2 + t^2)` collapsed forms
        return 0.5 + 0.25 * s
    elseif op === sqrt || op === (^)
        return 10.0 + s
    elseif op === exp || op === log || op === logistic
        return 12.0 + s
    end
    return 2.0 + s
end

_objective_cost_fn(::Union{SimplicityObjective,CollapsedSamplingObjective,DensityObjective}) = _simplicity_cost
_objective_cost_fn(::GenerativeTraceObjective) = _generative_cost

###############################################################################
# Binder-aware structural pre/post normalization

function _structural_step(t, active_theories)
    t = beta_reduce(t)
    t = _walk_structural(t, active_theories)
    t = _fold_constants(t)
    return t
end

function _walk_structural(t, active_theories)
    if t isa Lambda
        return Lambda(t.vars, _walk_structural(t.body, active_theories))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        new_args = Any[_walk_structural(a, active_theories) for a in TI.arguments(t)]
        t = _build_symterm(op, new_args)
    else
        return t
    end

    has_mass = :mass_marginal in active_theories
    has_stat = :statistical in active_theories
    has_idx = :indexed_product in active_theories
    has_pf = :pushforward_product in active_theories
    has_cone = :cone_weight in active_theories
    has_ref = :reference_rel in active_theories

    # 1. `SymPushforward` identity, composition, and coordinate projection -> `Marginal`
    if has_pf && t isa SymPushforward
        proj = _match_projection_lambda(t.map)
        if proj === 0
            return t.base
        elseif proj isa Int && (t.base isa Product || t.base isa Joint)
            return _walk_structural(Marginal(t.base, proj), active_theories)
        elseif proj isa Symbol && (t.base isa NamedProduct || t.base isa Joint)
            return _walk_structural(Marginal(t.base, proj), active_theories)
        elseif t.base isa SymPushforward && t.map isa Lambda && length(t.map.vars) == 1 &&
               t.base.map isa Lambda && length(t.base.map.vars) == 1
            x_var = t.base.map.vars[1]
            composed_body = beta_reduce(Apply(t.map, t.base.map.body))
            return SymPushforward(Lambda(x_var, composed_body), t.base.base)
        elseif t.base isa NamedProduct && t.map isa Lambda && length(t.map.vars) == 1
            tr_v = t.map.vars[1]
            np = t.base
            body = t.map.body
            if body isa NamedTupleTerm && body.names == np.names &&
               all(i -> body.vals[i] isa GetField && (body.vals[i]::GetField).obj === tr_v && (body.vals[i]::GetField).field === np.names[i], eachindex(np.names))
                return np
            elseif body isa TupleTerm && !isempty(body.elems) &&
                   all(e -> e isa GetField && (e::GetField).obj === tr_v && (e::GetField).field in np.names, body.elems)
                proj_fields = Symbol[(e::GetField).field for e in body.elems]
                used_set = Set{Symbol}(proj_fields)
                unused_mass = Any[_walk_structural(Mass(np.factors[i]), active_theories) for i in eachindex(np.names) if !(np.names[i] in used_set)]
                factor = isempty(unused_mass) ? 1 : foldl((a, b) -> _fold_constants(a * b), unused_mass)
                if allunique(proj_fields)
                    prod_m = Product(Any[np.factors[findfirst(==(f), np.names)::Int] for f in proj_fields])
                    return _walk_structural(Scale(factor, prod_m), active_theories)
                elseif length(used_set) < length(np.names)
                    kept_idxs = Int[i for i in eachindex(np.names) if np.names[i] in used_set]
                    sub_np = NamedProduct(Tuple(np.names[i] for i in kept_idxs), Any[np.factors[i] for i in kept_idxs])
                    return _walk_structural(Scale(factor, SymPushforward(t.map, sub_np)), active_theories)
                end
            end
            if length(np.names) == 1
                k_only = np.names[1]
                x_var = variable(k_only)
                scalar_body = _replace_field_access(body, tr_v, k_only, x_var)
                if !(tr_v in freevars(scalar_body))
                    return _walk_structural(SymPushforward(Lambda(x_var, scalar_body), np.factors[1]), active_theories)
                end
            end
        end
    end

    # 2. `Mass` and `LogMass` on known probability measures, scalar `LogWeight`/`Scale`, & `NamedProduct`
    if has_mass && t isa Mass
        is_probability(t.measure) === true && return 1
        if t.measure isa LebesgueTerm && (t.measure.domain === MeasureBase.ℝ || t.measure.domain isa MeasureBase.RealValues)
            return Inf
        elseif t.measure isa CountingTerm && (t.measure.domain === MeasureBase.ℤ || t.measure.domain isa MeasureBase.IntegerValues)
            return Inf
        elseif t.measure isa ZeroMeasure
            return 0
        elseif t.measure isa LogWeight && !(t.measure.logpotential isa Lambda)
            return _fold_constants(exp(t.measure.logpotential) * _walk_structural(Mass(t.measure.base), active_theories))
        elseif t.measure isa Scale
            return _fold_constants(t.measure.factor * _walk_structural(Mass(t.measure.base), active_theories))
        elseif t.measure isa NamedProduct
            isempty(t.measure.factors) && return 1
            acc = _walk_structural(Mass(t.measure.factors[1]), active_theories)
            for f in @view t.measure.factors[2:end]
                acc = _fold_constants(acc * _walk_structural(Mass(f), active_theories))
            end
            return acc
        elseif t.measure isa Product && length(t.measure.factors) > 2
            acc = _walk_structural(Mass(t.measure.factors[1]), active_theories)
            for f in @view t.measure.factors[2:end]
                acc = _fold_constants(acc * _walk_structural(Mass(f), active_theories))
            end
            return acc
        elseif t.measure isa Joint && t.measure.kernel isa Lambda && length(t.measure.kernel.vars) == 1
            xv = t.measure.kernel.vars[1]
            km = _walk_structural(Mass(t.measure.kernel.body), active_theories)
            if !(xv in freevars(km))
                return _fold_constants(km * _walk_structural(Mass(t.measure.base), active_theories))
            end
        end
    elseif has_mass && t isa LogMass
        is_probability(t.measure) === true && return 0.0
        if t.measure isa LogWeight && !(t.measure.logpotential isa Lambda)
            return _fold_constants(t.measure.logpotential + _walk_structural(LogMass(t.measure.base), active_theories))
        elseif t.measure isa Scale
            return _fold_constants(log(t.measure.factor) + _walk_structural(LogMass(t.measure.base), active_theories))
        elseif t.measure isa NamedProduct
            isempty(t.measure.factors) && return 0.0
            acc = _walk_structural(LogMass(t.measure.factors[1]), active_theories)
            for f in @view t.measure.factors[2:end]
                acc = _fold_constants(acc + _walk_structural(LogMass(f), active_theories))
            end
            return acc
        elseif t.measure isa Joint && t.measure.kernel isa Lambda && length(t.measure.kernel.vars) == 1
            xv = t.measure.kernel.vars[1]
            klm = _walk_structural(LogMass(t.measure.kernel.body), active_theories)
            if !(xv in freevars(klm))
                return _fold_constants(klm + _walk_structural(LogMass(t.measure.base), active_theories))
            end
        end
    end

    # 3. `LogWeight` with constant `Lambda` potential `(@λ x -> c)` -> scalar `LogWeight` / `Scale`
    if has_cone && t isa LogWeight
        if t.logpotential isa Lambda && length(t.logpotential.vars) == 1
            xv = t.logpotential.vars[1]
            body = t.logpotential.body
            if !(xv in freevars(body))
                if body isa Real && iszero(body)
                    return t.base
                elseif body isa Real && isinf(body) && body > 0
                    return Scale(Inf, t.base)
                end
                return LogWeight(body, t.base)
            end
        elseif t.logpotential isa Real
            iszero(t.logpotential) && return t.base
            (isinf(t.logpotential) && t.logpotential > 0) && return Scale(Inf, t.base)
        end
    elseif has_cone && t isa Scale
        (t.factor isa Real && t.factor == 1) && return t.base
        (t.factor isa Real && iszero(t.factor)) && return ZeroMeasure()
    end

    # 4. Mass-preserving `Marginal` on `Product`, `NamedProduct`, `Joint`, `IndexedProduct`
    if has_mass && t isa Marginal
        m = t.measure
        c = t.coords
        if m isa Product && c isa Integer && 1 <= c <= length(m.factors)
            kept = m.factors[c]
            other_mass = Any[_walk_structural(Mass(m.factors[i]), active_theories) for i in eachindex(m.factors) if i != c]
            factor = isempty(other_mass) ? 1 : foldl((a, b) -> _fold_constants(a * b), other_mass)
            return _walk_structural(Scale(factor, kept), active_theories)
        elseif m isa NamedProduct && c isa Symbol
            idx = findfirst(==(c), m.names)
            if idx !== nothing
                kept = m.factors[idx]
                other_mass = Any[_walk_structural(Mass(m.factors[i]), active_theories) for i in eachindex(m.factors) if i != idx]
                factor = isempty(other_mass) ? 1 : foldl((a, b) -> _fold_constants(a * b), other_mass)
                return _walk_structural(Scale(factor, kept), active_theories)
            end
        elseif m isa NamedProduct && c isa Tuple{Vararg{Symbol}}
            idxs = Int[findfirst(==(s), m.names) for s in c if s in m.names]
            if length(idxs) == length(c)
                kept_np = NamedProduct(c, Any[m.factors[i] for i in idxs])
                other_mass = Any[_walk_structural(Mass(m.factors[i]), active_theories) for i in eachindex(m.factors) if !(i in idxs)]
                factor = isempty(other_mass) ? 1 : foldl((a, b) -> _fold_constants(a * b), other_mass)
                return _walk_structural(Scale(factor, kept_np), active_theories)
            end
        elseif m isa Joint && m.kernel isa Lambda && length(m.kernel.vars) == 1
            kv = m.kernel.vars[1]
            if m.combinator === :tuple && c == 1
                klm = _walk_structural(LogMass(m.kernel.body), active_theories)
                return _walk_structural(LogWeight(Lambda(kv, klm), m.base), active_theories)
            elseif m.combinator === :tuple && c == 2
                return SymBind(m.base, m.kernel)
            elseif m.combinator === :merge && c isa Symbol
                # Check if `c` comes from `m.base` (primary) or `m.kernel.body` (secondary)
                if m.base isa NamedProduct && c in m.base.names
                    klm = _walk_structural(LogMass(m.kernel.body), active_theories)
                    weighted_base = _walk_structural(LogWeight(Lambda(kv, klm), m.base), active_theories)
                    if length(m.base.names) == 1 && m.base.names[1] === c
                        # Unwrap single field `(θ = prior,)` -> scalar `prior` with `kv` mapped from scalar `θ`
                        θ_var = variable(c)
                        klm_scalar = _replace_field_access(klm, kv, c, θ_var)
                        if !(kv in freevars(klm_scalar))
                            return _walk_structural(LogWeight(Lambda(θ_var, klm_scalar), m.base.factors[1]), active_theories)
                        end
                    end
                    return weighted_base isa NamedProduct ? _walk_structural(Marginal(weighted_base, c), active_theories) : weighted_base
                else
                    two = _match_two_stage_joint(m)
                    if two !== nothing
                        x_var, prior_d, lik_d, _, y_name = two
                        if c === y_name
                            return SymBind(prior_d, Lambda(x_var, lik_d))
                        end
                    end
                end
            end
        end
    end

    # 5. `IndexedProduct` finite projection (Slice A)
    if has_idx && t isa Marginal && t.measure isa IndexedProduct
        ip = t.measure
        c = t.coords
        if c isa Integer
            return beta_reduce(Apply(ip.kernel, c))
        elseif c isa Tuple
            return Product(Any[beta_reduce(Apply(ip.kernel, idx)) for idx in c])
        elseif c isa AbstractVector
            return IndexedProduct(c, ip.kernel)
        end
    end

    # 6. `Disintegrate` & `Conditioned` (Slices D & E + independent `NamedProduct`)
    if (has_stat || has_mass) && t isa Disintegrate && t.measure isa Joint
        dis = _disintegrate_joint_secondary(t.measure, t.target, t.reference)
        dis !== nothing && return _walk_structural(dis, active_theories)
    elseif (has_stat || has_mass) && t isa Conditioned
        if t.measure isa Joint
            dis = _disintegrate_joint_secondary(t.measure, t.target, t.reference)
            if dis !== nothing
                applied = beta_reduce(Apply(dis, t.obs))
                return _walk_structural(applied, active_theories)
            end
        elseif t.measure isa NamedProduct && t.target isa Symbol
            np = t.measure
            idx = findfirst(==(t.target), np.names)
            if idx !== nothing
                rem_names = Tuple(np.names[i] for i in eachindex(np.names) if i != idx)
                rem_factors = Any[np.factors[i] for i in eachindex(np.factors) if i != idx]
                ev = LogDensity(np.factors[idx], t.obs)
                return _walk_structural(LogWeight(ev, NamedProduct(rem_names, rem_factors)), active_theories)
            end
        end
    end

    # 7. `Normalize` and `NormalizeAndMass`
    if t isa Normalize
        if t.measure isa LogWeight && !(t.measure.logpotential isa Lambda)
            return _walk_structural(Normalize(t.measure.base), active_theories)
        elseif t.measure isa Scale && !(t.measure.factor isa Real && (iszero(t.measure.factor) || isinf(t.measure.factor)))
            return _walk_structural(Normalize(t.measure.base), active_theories)
        elseif is_probability(t.measure) === true
            return t.measure
        end
    elseif t isa NormalizeAndMass
        norm_m = _walk_structural(Normalize(t.measure), active_theories)
        mass_m = _walk_structural(Mass(t.measure), active_theories)
        return TupleTerm(Any[norm_m, mass_m])
    end

    # 8. `LogDensityRel` reflexivity, `LogWeight` chain rule, `NamedProduct` & `:merge` `Joint` cancellation
    if has_ref && t isa LogDensityRel
        alphaequiv(t.target, t.base) && return 0.0
        if t.target isa LogWeight
            lp = t.target.logpotential
            w_term = lp isa Lambda ? beta_reduce(Apply(lp, t.point)) : lp
            rest = _walk_structural(LogDensityRel(t.target.base, t.base, t.point), active_theories)
            return _fold_constants(w_term + rest)
        elseif t.base isa LogWeight
            lp = t.base.logpotential
            w_term = lp isa Lambda ? beta_reduce(Apply(lp, t.point)) : lp
            rest = _walk_structural(LogDensityRel(t.target, t.base.base, t.point), active_theories)
            return _fold_constants(rest - w_term)
        elseif t.target isa NamedProduct && t.base isa NamedProduct && t.target.names == t.base.names
            acc = 0.0
            for (k, f1, f2) in zip(t.target.names, t.target.factors, t.base.factors)
                alphaequiv(f1, f2) && continue
                term_k = _walk_structural(LogDensityRel(f1, f2, GetField(t.point, k)), active_theories)
                acc = _fold_constants(acc + term_k)
            end
            return acc
        elseif t.target isa Joint && t.base isa Joint &&
               t.target.combinator === :merge && t.base.combinator === :merge &&
               t.target.kernel isa Lambda && length(t.target.kernel.vars) == 1 &&
               t.base.kernel isa Lambda && length(t.base.kernel.vars) == 1
            d_base = _walk_structural(LogDensityRel(t.target.base, t.base.base, t.point), active_theories)
            k1 = beta_reduce(Apply(t.target.kernel, t.point))
            k2 = beta_reduce(Apply(t.base.kernel, t.point))
            d_kern = _walk_structural(LogDensityRel(k1, k2, t.point), active_theories)
            return _fold_constants(d_base + d_kern)
        elseif t.target isa Joint && t.base isa Joint &&
               t.target.combinator === :tuple && t.base.combinator === :tuple &&
               t.target.kernel isa Lambda && length(t.target.kernel.vars) == 1 &&
               t.base.kernel isa Lambda && length(t.base.kernel.vars) == 1
            p1 = GetIndex(t.point, Any[1])
            p2 = GetIndex(t.point, Any[2])
            d_base = _walk_structural(LogDensityRel(t.target.base, t.base.base, p1), active_theories)
            k1 = beta_reduce(Apply(t.target.kernel, p1))
            k2 = beta_reduce(Apply(t.base.kernel, p1))
            d_kern = _walk_structural(LogDensityRel(k1, k2, p2), active_theories)
            return _fold_constants(d_base + d_kern)
        end
    end

    return t
end

###############################################################################
# Guarded binder-aware e-graph equivalence injection (keeps multiple representations!)

function _inject_binder_equivalences!(g::EGraph{SymTerm}, t, active_theories)
    if t isa SymTerm && TI.isexpr(t)
        for a in TI.arguments(t)
            _inject_binder_equivalences!(g, a, active_theories)
        end
    end

    # Slice A: `IndexedProduct(I, @λ i -> d)` == `Power(d, length(I))` when `i ∉ freevars(d)`
    if (:indexed_product in active_theories) && t isa IndexedProduct &&
       t.kernel isa Lambda && length(t.kernel.vars) == 1
        iv = t.kernel.vars[1]
        body = t.kernel.body
        if !(iv in freevars(body))
            id_ip = addexpr!(g, t)
            id_pow = addexpr!(g, Power(body, _index_set_length(t.index_set)))
            union!(g, id_ip, id_pow)
        end
    end

    # Slices D & E: `SymBind` coexists in the SAME e-class with its closed-form marginal!
    if (:statistical in active_theories) && t isa SymBind &&
       t.kernel isa Lambda && length(t.kernel.vars) == 1
        xv = t.kernel.vars[1]
        prior_d = t.base
        lik_d = t.kernel.body

        # Slice D: Beta(a, b) >>= (p -> Binomial(n, p))  <==>  BetaBinomial(n, a, b)
        bp = _extract_beta_params(prior_d)
        bnp = _extract_binomial_params(lik_d)
        if bp !== nothing && bnp !== nothing && bnp[2] === xv && !(xv in freevars(bnp[1]))
            id_sb = addexpr!(g, t)
            id_bb = addexpr!(g, tosym(MeasureTheory.BetaBinomial(bnp[1], bp[1], bp[2])))
            union!(g, id_sb, id_bb)
        end

        # Slice E: Normal(m, s) >>= (x -> Normal(x, t))  <==>  Normal(m, sqrt(s^2 + t^2))
        np1 = _extract_normal_mean_var(prior_d)
        np2 = _extract_normal_mean_var(lik_d)
        if np1 !== nothing && np2 !== nothing
            m0, s2 = np1
            μ_y, t2 = np2
            if !(xv in freevars(t2))
                if μ_y === xv
                    tot_var = _fold_constants(s2 + t2)
                    collapsed = Dist(MeasureTheory.Normal, KwArg[kw(:μ, m0), kw(:σ, sqrt(tot_var))], Any[])
                    id_sb = addexpr!(g, t)
                    id_col = addexpr!(g, collapsed)
                    union!(g, id_sb, id_col)
                elseif μ_y isa SymCall && μ_y.op === (+) && length(μ_y.args) == 2
                    # Shift `x + c` or `c + x`
                    a1, a2 = μ_y.args[1], μ_y.args[2]
                    if a1 === xv && !(xv in freevars(a2))
                        tot_var = _fold_constants(s2 + t2)
                        collapsed = Dist(MeasureTheory.Normal, KwArg[kw(:μ, _fold_constants(m0 + a2)), kw(:σ, sqrt(tot_var))], Any[])
                        union!(g, addexpr!(g, t), addexpr!(g, collapsed))
                    elseif a2 === xv && !(xv in freevars(a1))
                        tot_var = _fold_constants(s2 + t2)
                        collapsed = Dist(MeasureTheory.Normal, KwArg[kw(:μ, _fold_constants(a1 + m0)), kw(:σ, sqrt(tot_var))], Any[])
                        union!(g, addexpr!(g, t), addexpr!(g, collapsed))
                    end
                end
            end
        end
    end
    return nothing
end

###############################################################################
# Public Optimization & Query Planning API

"""
    optimize(
        query;
        theories = DEFAULT_THEORY_NAMES,
        objective::AbstractObjective = SimplicityObjective(),
        budget::SaturationParams = SaturationParams(timeout = 8, eclasslimit = 1500, enodelimit = 6000, timer = false),
    )

Optimize a `MeasureTheory.Symbolic` expression or query using modular `Metatheory` v3
equality saturation and query-directed cost extraction.
"""
function optimize(
    raw_query;
    theories = DEFAULT_THEORY_NAMES,
    objective::AbstractObjective = SimplicityObjective(),
    budget::SaturationParams = SaturationParams(
        timeout = 8,
        eclasslimit = 1500,
        enodelimit = 6000,
        timer = false,
    ),
)
    is_tracing() && return untraced(() -> optimize(raw_query; theories, objective, budget))
    t0 = tosym(raw_query)
    # Fixed-point structural normalization (bounded to 4 passes)
    t = t0
    for _ in 1:4
        t_next = _structural_step(t, theories)
        t_next == t && break
        t = t_next
    end

    if !(t isa SymTerm && TI.isexpr(t))
        return t
    end

    g = EGraph{SymTerm}(t)
    _inject_binder_equivalences!(g, t, theories)
    Metatheory.rebuild!(g)

    rules = assemble_egraph_theory(theories)
    if !isempty(rules)
        saturate!(g, rules, budget)
    end

    extracted = extract!(g, _objective_cost_fn(objective))
    # Final constant/beta cleanup ONLY when not deliberately preserving `SymBind` generative form
    if objective isa GenerativeTraceObjective
        return _fold_constants(beta_reduce(extracted))
    end
    out = extracted
    for _ in 1:3
        out_next = _structural_step(out, theories)
        out_next == out && break
        out = out_next
    end
    return out
end

"""
    simplify(term; theories = DEFAULT_THEORY_NAMES)

Simplify a symbolic measure, map, potential, or query under [`SimplicityObjective`](@ref).
"""
simplify(term; theories = DEFAULT_THEORY_NAMES) =
    optimize(term; theories, objective = SimplicityObjective())

"""
    samplingplan(term; collapse::Bool = true, theories = DEFAULT_THEORY_NAMES)

Extract a sampling representation for `term`. When `collapse = true` (default),
prefers collapsed closed-form marginals (`CollapsedSamplingObjective`); when
`collapse = false`, preserves explicit latent generative stages (`GenerativeTraceObjective`).
"""
samplingplan(term; collapse::Bool = true, theories = DEFAULT_THEORY_NAMES) =
    optimize(
        term;
        theories,
        objective = collapse ? CollapsedSamplingObjective() : GenerativeTraceObjective(),
    )

"""
    densityplan(term; theories = DEFAULT_THEORY_NAMES)

Extract a density/log-density representation for `term` preferring numerically stable
canonical link/log-scale parameterizations and shared-reference cancellations.
"""
densityplan(term; theories = DEFAULT_THEORY_NAMES) =
    optimize(term; theories, objective = DensityObjective())

"""
    explain(term; theories = DEFAULT_THEORY_NAMES)

Return a diagnostic summary `(input, canonical, simplified, sort, freevars, is_probability)`
explaining how `MeasureTheory.Symbolic` analyzes and simplifies `term`.
"""
function explain(raw_term; theories = DEFAULT_THEORY_NAMES)
    inp = tosym(raw_term)
    can = alphacanonicalize(inp)
    simp = simplify(inp; theories)
    return (
        input = inp,
        canonical = can,
        simplified = simp,
        sort = sortof(simp),
        freevars = freevars(simp),
        is_probability = is_probability(simp),
    )
end
