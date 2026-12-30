# Post-Metatheory local compiler pipeline:
# 1. Global e-graph optimization with stage-separated & stabilized candidate injection
# 2. Multi-stage partitioning (`STAGE_MODEL_ARGS`, `STAGE_CONDITION`, `STAGE_EVAL`)
#    with explicit support-guard preservation (never hoists partial ops past guards!)
# 3. Single-pass product-monoid & support-guarded loop fusion (`fuse_stage_reductions`)
# 4. Scoped DAG Common Subexpression Elimination & Loop-Invariant Code Motion (`scoped_cse_and_licm`)
# 5. Post-extraction local hardware / cache schedule pass (`local_schedule`)
# 6. Executable `StagedPlan`, cache-invalidating `StagedRunner`, `BoundStagedCallable`,
#    and native Julia `Expr` code generation (`emit_julia_expr`, `emit_staged_function_expr`).

#Scalar algebra theory (`SCALAR_ALGEBRA_THEORY`) and modular codegen theories
# (`LINEAR_OP_THEORY`, `REDUCTION_THEORY`, `FUBINI_THEORY`, `SEPARATION_THEORY`,
# `CONTRACTION_THEORY`, `STABILIZATION_THEORY`, `GROUPING_THEORY`) are defined in `theories.jl`.

###############################################################################
# Pass 1: Extract top-level support guard `IfTerm(cond, val_expr, -Inf)` safely
# so data reductions inside `val_expr` are always guarded by `cond`!

function _split_top_support_guard(t)
    if t isa IfTerm && t.else_branch isa Real && isinf(t.else_branch) && t.else_branch < 0
        inner_guards, inner_val = _split_top_support_guard(t.then_branch)
        return (Any[t.cond, inner_guards...], inner_val)
    end
    # Also collect additive `IfTerm(cond, val, -Inf) + other` since `(-Inf) + finite == -Inf`
    adds = _flatten_add(t)
    if length(adds) > 1
        guards = Any[]
        clean_adds = Tuple{Int,Any}[]
        found = false
        for (sgn, sub) in adds
            if sgn == 1 && sub isa IfTerm && sub.else_branch isa Real && isinf(sub.else_branch) && sub.else_branch < 0
                gs, iv = _split_top_support_guard(sub)
                append!(guards, gs)
                push!(clean_adds, (1, iv))
                found = true
            else
                push!(clean_adds, (sgn, sub))
            end
        end
        if found
            return (guards, _rebuild_add(clean_adds))
        end
    end
    return (Any[], t)
end

function _combine_bool_preds(preds::Vector{Any})
    isempty(preds) && return true
    filt = Any[p for p in preds if p !== true]
    isempty(filt) && return true
    any(p -> p === false, filt) && return false
    return foldl(symand, filt)
end

function _flatten_and_preds(p)::Vector{Any}
    out = Any[]
    function walk(e)
        if e isa SymCall && e.op === (&) && length(e.args) == 2
            walk(e.args[1])
            walk(e.args[2])
        elseif e !== true
            push!(out, e)
        end
    end
    walk(p)
    return out
end

###############################################################################
# Pass 2: E-Graph Global Optimization (`optimize_scalar`)

"""
    optimize_scalar(
        expr,
        senv::StageEnv = StageEnv();
        workload::Workload = Workload(),
        stabilize::Bool = true,
        group_covariates::Bool = false,
        budget::SaturationParams = SaturationParams(timeout = 6, eclasslimit = 1200, enodelimit = 5000, timer = false),
    )

Run global `Metatheory` v3 equality saturation combined with targeted stage separation,
numerical stabilization candidates, and grounded Pareto `Workload` extraction.
"""
function optimize_scalar(
    raw_expr,
    senv::StageEnv = StageEnv();
    workload::Workload = Workload(),
    stabilize::Bool = true,
    group_covariates::Bool = false,
    budget::SaturationParams = SaturationParams(
        timeout = 12,
        eclasslimit = 2000,
        enodelimit = 8000,
        timer = false,
    ),
)
    t0 = fold_scalar_constants(beta_reduce(tosym(raw_expr)))
    guards, core = _split_top_support_guard(t0)

    res_core = if !(core isa SymTerm && TI.isexpr(core))
        core
    else
        g = EGraph{SymTerm}(core)
        root_id = g.root
        theory = assemble_codegen_theory(
            senv;
            workload,
            stabilize,
            group_covariates,
            data_stage = STAGE_CONDITION,
        )
        saturate!(g, theory, budget)
        Metatheory.rebuild!(g)
        ana = analyze_egraph_stages(g, senv, workload)
        fold_scalar_constants(beta_reduce(extract_workload_optimal(ana, workload, root_id)))
    end

    isempty(guards) && return res_core
    guard_rules = RewriteRule[SCALAR_ALGEBRA_THEORY...; REDUCTION_THEORY...]
    simp_guards = Any[]
    for gd in guards
        if gd isa SymTerm && TI.isexpr(gd)
            gg = EGraph{SymTerm}(gd)
            gr_id = gg.root
            saturate!(gg, guard_rules, budget)
            Metatheory.rebuild!(gg)
            gana = analyze_egraph_stages(gg, senv, workload)
            push!(simp_guards, fold_scalar_constants(beta_reduce(extract_workload_optimal(gana, workload, gr_id))))
        else
            push!(simp_guards, gd)
        end
    end
    g_pred = _combine_bool_preds(simp_guards)
    g_pred === true && return res_core
    return IfTerm(g_pred, res_core, -Inf)
end

###############################################################################
# Pass 3: Residual `STAGE_EVAL` Loop Fusion + Scoped CSE & LICM

# Fuse `Sum(dom, f) + Sum(dom, g) -> Sum(dom, i -> f(i) + g(i))` for same-domain residual sums
function fuse_residual_sums(raw_t)
    t = tosym(raw_t)
    if t isa Lambda
        return Lambda(t.vars, fuse_residual_sums(t.body))
    elseif t isa LetTerm
        return LetTerm(t.vars, Any[fuse_residual_sums(r) for r in t.rhss], fuse_residual_sums(t.body))
    elseif t isa SymTerm && TI.isexpr(t)
        t = construct_term(TI.operation(t), Any[fuse_residual_sums(a) for a in TI.arguments(t)])
    else
        return t
    end

    if t isa SymCall && (t.op === (+) || t.op === (-))
        adds = _flatten_add(t)
        if length(adds) >= 2
            by_dom = Pair{Any,Vector{Tuple{Int,Lambda}}}[]
            others = Tuple{Int,Any}[]
            for (sgn, item) in adds
                if item isa Reduction && item.monoid isa SumMonoid &&
                   item.map isa Lambda && length(item.map.vars) == 1
                    pos = findfirst(kv -> kv.first == item.domain, by_dom)
                    if pos === nothing
                        push!(by_dom, item.domain => Tuple{Int,Lambda}[(sgn, item.map)])
                    else
                        push!(by_dom[pos].second, (sgn, item.map))
                    end
                else
                    push!(others, (sgn, item))
                end
            end
            if any(kv -> length(kv.second) >= 2, by_dom)
                rebuilt = copy(others)
                for (dom, lams) in by_dom
                    if length(lams) == 1
                        s1, l1 = lams[1]
                        push!(rebuilt, (s1, Sum(dom, l1)))
                    else
                        iv = variable(var_name(lams[1][2].vars[1]))
                        bparts = Tuple{Int,Any}[
                            (sk, substitute(lk.body, lk.vars[1] => iv))
                            for (sk, lk) in lams
                        ]
                        push!(rebuilt, (1, Sum(dom, Lambda(iv, _rebuild_add(bparts)))))
                    end
                end
                return _rebuild_add(rebuilt)
            end
        end
    end
    return t
end

function _is_nontrivial_cse_candidate(t)::Bool
    t isa SymTerm && TI.isexpr(t) || return false
    (t isa Lambda || t isa LetTerm || t isa TupleTerm || t isa NamedTupleTerm) && return false
    return true
end

# Collect invariant subexpressions inside `body` (never crossing `IfTerm` branches whose condition depends on `bound_vars`!)
function _collect_licm_candidates!(out::Vector{Any}, t, bound_vars::Set{Variable})
    t isa SymTerm && TI.isexpr(t) || return nothing
    fvs = freevars(t)
    if isempty(intersect(fvs, bound_vars))
        if _is_nontrivial_cse_candidate(t) && !isempty(fvs) && !any(e -> e == t, out)
            push!(out, t)
        end
        return nothing
    end
    if t isa IfTerm
        _collect_licm_candidates!(out, t.cond, bound_vars)
        # Only hoist from branches if the condition itself is loop-invariant!
        if isempty(intersect(freevars(t.cond), bound_vars))
            _collect_licm_candidates!(out, t.then_branch, bound_vars)
            _collect_licm_candidates!(out, t.else_branch, bound_vars)
        end
        return nothing
    elseif t isa Lambda
        inner_b = union(bound_vars, Set{Variable}(t.vars))
        _collect_licm_candidates!(out, t.body, inner_b)
        return nothing
    elseif t isa LetTerm
        cur_b = copy(bound_vars)
        for (v, r) in zip(t.vars, t.rhss)
            _collect_licm_candidates!(out, r, cur_b)
            push!(cur_b, v)
        end
        _collect_licm_candidates!(out, t.body, cur_b)
        return nothing
    end
    for a in TI.arguments(t)
        _collect_licm_candidates!(out, a, bound_vars)
    end
    return nothing
end

# Count occurrences of subexpressions within the current lexical scope (not descending into `Lambda`s or `IfTerm` branches)
function _count_scope_subterms!(counts::Dict{Any,Int}, order::Vector{Any}, t)
    _is_nontrivial_cse_candidate(t) || return nothing
    if t isa IfTerm
        _count_scope_subterms!(counts, order, t.cond)
        return nothing
    end
    for a in TI.arguments(t)
        if !(a isa Lambda || a isa LetTerm)
            _count_scope_subterms!(counts, order, a)
        end
    end
    c = get(counts, t, 0) + 1
    counts[t] = c
    c == 2 && push!(order, t)
    return nothing
end

function _apply_scope_cse(t)
    counts = Dict{Any,Int}()
    order = Any[]
    _count_scope_subterms!(counts, order, t)
    isempty(order) && return t

    vars = Variable[]
    rhss = Any[]
    cur = t
    for i in eachindex(order)
        cand = order[i]
        # Verify `cand` still occurs >= 2 times after earlier inner replacements
        chk = Dict{Any,Int}()
        ord2 = Any[]
        _count_scope_subterms!(chk, ord2, cur)
        get(chk, cand, 0) >= 2 || continue
        cv = variable(Symbol(:_cse, i))
        push!(vars, cv)
        push!(rhss, cand)
        cur = _replace_within_scope(cur, cand, cv)
        for j in (i + 1):length(order)
            order[j] = _replace_within_scope(order[j], cand, cv)
        end
    end
    isempty(vars) && return t
    return LetTerm(vars, rhss, cur)
end

function _replace_within_scope(t, target, replacement::Variable)
    t == target && return replacement
    if t isa Lambda || t isa LetTerm
        return t
    elseif t isa IfTerm
        return IfTerm(_replace_within_scope(t.cond, target, replacement), t.then_branch, t.else_branch)
    elseif t isa SymTerm && TI.isexpr(t)
        return construct_term(TI.operation(t), Any[_replace_within_scope(a, target, replacement) for a in TI.arguments(t)])
    end
    return t
end

"""
    scoped_cse_and_licm(term)

Perform Loop-Invariant Code Motion (hoisting loop-invariant subexpressions out of
`Reduction` / `GroupedSum` lambdas into enclosing `LetTerm` bindings) and scope-local
Common Subexpression Elimination (`LetTerm` deduplication).
"""
function scoped_cse_and_licm(raw_t)
    t = tosym(raw_t)
    hoisted = _licm_walk(t)
    return _cse_walk(hoisted)
end

function _licm_walk(t)
    if t isa Reduction && t.map isa Lambda && !isempty(t.map.vars)
        dom = _licm_walk(t.domain)
        inner_body = _licm_walk(t.map.body)
        bset = Set{Variable}(t.map.vars)
        invs = Any[]
        _collect_licm_candidates!(invs, inner_body, bset)
        if !isempty(invs)
            vars = Variable[]
            rhss = Any[]
            new_body = inner_body
            for (k, sub) in enumerate(invs)
                lv = variable(Symbol(:_licm, k))
                push!(vars, lv)
                push!(rhss, sub)
                new_body = _replace_exact_subterms(new_body, Pair{Any,Any}[sub => lv])
            end
            return LetTerm(vars, rhss, Reduction(t.monoid, dom, Lambda(t.map.vars, new_body)))
        end
        return Reduction(t.monoid, dom, Lambda(t.map.vars, inner_body))
    elseif t isa GroupedSum && t.key_kernel isa Lambda && !isempty(t.key_kernel.vars)
        tbl = _licm_walk(t.table)
        inner_body = _licm_walk(t.key_kernel.body)
        bset = Set{Variable}(t.key_kernel.vars)
        invs = Any[]
        _collect_licm_candidates!(invs, inner_body, bset)
        if !isempty(invs)
            vars = Variable[]
            rhss = Any[]
            new_body = inner_body
            for (k, sub) in enumerate(invs)
                lv = variable(Symbol(:_licm, k))
                push!(vars, lv)
                push!(rhss, sub)
                new_body = _replace_exact_subterms(new_body, Pair{Any,Any}[sub => lv])
            end
            return LetTerm(vars, rhss, GroupedSum(tbl, Lambda(t.key_kernel.vars, new_body)))
        end
        return GroupedSum(tbl, Lambda(t.key_kernel.vars, inner_body))
    elseif t isa Lambda
        return Lambda(t.vars, _licm_walk(t.body))
    elseif t isa LetTerm
        return LetTerm(t.vars, Any[_licm_walk(r) for r in t.rhss], _licm_walk(t.body))
    elseif t isa SymTerm && TI.isexpr(t)
        return construct_term(TI.operation(t), Any[_licm_walk(a) for a in TI.arguments(t)])
    end
    return t
end

function _cse_walk(t)
    if t isa Lambda
        return Lambda(t.vars, _apply_scope_cse(_cse_walk(t.body)))
    elseif t isa LetTerm
        return LetTerm(t.vars, Any[_cse_walk(r) for r in t.rhss], _apply_scope_cse(_cse_walk(t.body)))
    elseif t isa SymTerm && TI.isexpr(t)
        mapped = construct_term(TI.operation(t), Any[_cse_walk(a) for a in TI.arguments(t)])
        return mapped
    end
    return t
end

###############################################################################
# Pass 4: Multi-Stage Hoisting & Single-Pass Product / Guarded Reduction Fusion

function _is_worth_stage_hoisting(t, target_stage::Stage, senv::StageEnv)::Bool
    t isa SymTerm && TI.isexpr(t) || return false
    (t isa TupleTerm || t isa NamedTupleTerm) && return false
    st = expr_stage(t, senv)
    return st == target_stage
end

# Extract maximal subtrees at exact `target_stage` (replacing each with a fresh summary `Variable`),
# assuming all subtrees strictly `< target_stage` have already been hoisted to summary `Variable`s
# registered at `target_stage` or lower in `work_senv`!
function _hoist_stage_subtrees!(
    bindings::Vector{Pair{Variable,Any}},
    seen::Dict{Any,Variable},
    t,
    target_stage::Stage,
    work_senv::StageEnv,
    prefix::Symbol,
)
    t isa SymTerm && TI.isexpr(t) || return t
    st = expr_stage(t, work_senv)
    # A `Lambda` is not a summary: hoisting one precomputes nothing and hides its body from
    # code generation.
    if st == target_stage && !(t isa TupleTerm || t isa NamedTupleTerm || t isa Lambda)
        if haskey(seen, t)
            return seen[t]
        end
        sv = variable(Symbol(prefix, length(bindings) + 1))
        work_senv.stages[sv] = target_stage
        seen[t] = sv
        push!(bindings, sv => t)
        return sv
    elseif st < target_stage
        return t
    end

    if t isa Lambda
        # Temporarily mark lambda vars as `STAGE_LOOP(1)` so loop bodies don't look like stage-1!
        saved = Dict{Variable,Union{Stage,Nothing}}()
        for bv in t.vars
            saved[bv] = get(work_senv.stages, bv, nothing)
            work_senv.stages[bv] = STAGE_LOOP(1)
        end
        nb = _hoist_stage_subtrees!(bindings, seen, t.body, target_stage, work_senv, prefix)
        for (bv, old_s) in saved
            old_s === nothing ? delete!(work_senv.stages, bv) : (work_senv.stages[bv] = old_s)
        end
        return Lambda(t.vars, nb)
    elseif t isa LetTerm
        new_rhss = Vector{Any}(undef, length(t.rhss))
        saved = Dict{Variable,Union{Stage,Nothing}}()
        for i in eachindex(t.vars)
            new_rhss[i] = _hoist_stage_subtrees!(bindings, seen, t.rhss[i], target_stage, work_senv, prefix)
            bv = t.vars[i]
            saved[bv] = get(work_senv.stages, bv, nothing)
            work_senv.stages[bv] = expr_stage(new_rhss[i], work_senv)
        end
        nb = _hoist_stage_subtrees!(bindings, seen, t.body, target_stage, work_senv, prefix)
        for (bv, old_s) in saved
            old_s === nothing ? delete!(work_senv.stages, bv) : (work_senv.stages[bv] = old_s)
        end
        return LetTerm(t.vars, new_rhss, nb)
    elseif t isa IfTerm
        # Only hoist unconditionally from `cond`; only hoist from branches if `cond` is already `STAGE_COMPILE`
        nc = _hoist_stage_subtrees!(bindings, seen, t.cond, target_stage, work_senv, prefix)
        if expr_stage(nc, work_senv) == STAGE_COMPILE
            nt = _hoist_stage_subtrees!(bindings, seen, t.then_branch, target_stage, work_senv, prefix)
            ne = _hoist_stage_subtrees!(bindings, seen, t.else_branch, target_stage, work_senv, prefix)
            return IfTerm(nc, nt, ne)
        end
        return IfTerm(nc, t.then_branch, t.else_branch)
    end

    op = TI.operation(t)
    new_args = Any[_hoist_stage_subtrees!(bindings, seen, a, target_stage, work_senv, prefix) for a in TI.arguments(t)]
    return construct_term(op, new_args)
end

# `_hoist_stage_subtrees!` never hoists out of a conditional branch, but a subterm already
# hoisted from elsewhere is computed unconditionally, so branches should reuse it. Without
# this, `1:n` in a branch and its hoisted `_ma1` in the condition look like different
# domains, and the same reduction over them is computed twice.
function _reuse_hoisted(t, seen::Dict{Any,Variable})
    (isempty(seen) || !(t isa SymTerm && TI.isexpr(t))) && return t
    haskey(seen, t) && return seen[t]
    t isa Lambda && return Lambda(t.vars, _reuse_hoisted(t.body, seen))
    return construct_term(TI.operation(t), Any[_reuse_hoisted(a, seen) for a in TI.arguments(t)])
end

# Collect unconditional nested `Reduction` / `ScatterWelfordBuild` / `GroupBuild` nodes
# (never descending into `IfTerm` branches or `Lambda` bodies!) so each stage evaluates
# shared summaries like `WelfordSummary` / `WelfordCovSummary` ONCE and `fuse_stage_bindings`
# can fuse them into a single loop pass!
function _collect_unconditional_reductions!(out::Vector{Any}, t)
    t isa SymTerm && TI.isexpr(t) || return nothing
    if t isa Reduction || t isa ScatterWelfordBuild || t isa GroupBuild || t isa Tabulate
        any(e -> e == t, out) || push!(out, t)
        return nothing
    elseif t isa Lambda
        return nothing
    elseif t isa IfTerm
        _collect_unconditional_reductions!(out, t.cond)
        return nothing
    end
    for a in TI.arguments(t)
        _collect_unconditional_reductions!(out, a)
    end
    return nothing
end

function _lift_stage_reductions(bindings::Vector{Pair{Variable,Any}}, prefix::Symbol)::Vector{Pair{Variable,Any}}
    nested = Any[]
    for (_, rhs) in bindings
        if !(rhs isa Reduction || rhs isa ScatterWelfordBuild || rhs isa GroupBuild || rhs isa Tabulate)
            _collect_unconditional_reductions!(nested, rhs)
        end
    end
    isempty(nested) && return bindings

    lifted = Pair{Variable,Any}[]
    rep_pairs = Pair{Any,Any}[]
    # Reuse any existing top-level binding that already computes an identical reduction
    for sub in nested
        existing = findfirst(kv -> kv.second == sub, bindings)
        if existing !== nothing
            push!(rep_pairs, sub => bindings[existing].first)
        else
            rv = variable(Symbol(prefix, :_red, length(lifted) + 1))
            push!(lifted, rv => sub)
            push!(rep_pairs, sub => rv)
        end
    end

    updated = Pair{Variable,Any}[]
    append!(updated, lifted)
    for (v, rhs) in bindings
        if rhs isa Reduction || rhs isa ScatterWelfordBuild || rhs isa GroupBuild || rhs isa Tabulate
            # Only strictly inside: `rhs` may itself be one of the shared reductions.
            args = Any[_replace_exact_subterms(a, rep_pairs) for a in TI.arguments(rhs)]
            push!(updated, v => construct_term(TI.operation(rhs), args))
        else
            push!(updated, v => _replace_exact_subterms(rhs, rep_pairs))
        end
    end
    return updated
end

# Reorder so that each binding follows the ones it reads, otherwise keeping the given order.
function _dependency_order(bindings::Vector{Pair{Variable,Any}})
    index = Dict{Variable,Int}(v => k for (k, (v, _)) in enumerate(bindings))
    out = Pair{Variable,Any}[]
    visited = falses(length(bindings))
    function visit(k)
        visited[k] && return
        visited[k] = true
        deps = Int[index[v] for v in freevars(bindings[k].second) if haskey(index, v)]
        foreach(visit, sort!(deps))
        push!(out, bindings[k])
        return
    end
    foreach(visit, eachindex(bindings))
    return out
end

"""
    fuse_stage_bindings(
        bindings::Vector{Pair{Variable,Any}},
        stage_guards::Vector{Any},
        prefix::Symbol,
    ) -> Tuple{Vector{Pair{Variable,Any}}, Union{Variable,Nothing}}

Fuse multiple reductions `(v_1 => Reduction(m_1, dom, λ_1), …, v_K => Reduction(m_K, dom, λ_K))`
and any matching `AllTrue(dom, guard_λ)` support predicate on the same `dom` into a
**single-pass** `ProductMonoid` or `GuardedReduction`!
"""
function fuse_stage_bindings(
    raw_bindings::Vector{Pair{Variable,Any}},
    stage_guards::Vector{Any},
    prefix::Symbol,
)
    bindings = _dependency_order(_lift_stage_reductions(raw_bindings, prefix))
    # Partition `stage_guards` into `AllTrue(dom, λ)` loop guards vs scalar guards
    dom_guards = Dict{Any,Vector{Lambda}}()
    scalar_guards = Any[]
    for g in stage_guards
        for gp in _flatten_and_preds(g)
            if gp isa Reduction && gp.monoid isa AllTrueMonoid && gp.map isa Lambda && length(gp.map.vars) == 1
                push!(get!(Vector{Lambda}, dom_guards, gp.domain), gp.map)
            else
                push!(scalar_guards, gp)
            end
        end
    end

    # Group fusible `Reduction` bindings by `domain` (only those that don't depend on earlier bindings in the same stage!)
    bound_in_stage = Set{Variable}(p.first for p in bindings)
    red_indices_by_dom = Pair{Any,Vector{Int}}[]
    for (idx, (_, rhs)) in enumerate(bindings)
        if rhs isa Reduction && !(rhs.monoid isa Union{ProductMonoid,GuardedProductMonoid}) &&
           rhs.map isa Lambda && length(rhs.map.vars) == 1 &&
           isempty(intersect(freevars(rhs), bound_in_stage))
            pos = findfirst(kv -> kv.first == rhs.domain, red_indices_by_dom)
            if pos === nothing
                push!(red_indices_by_dom, rhs.domain => Int[idx])
            else
                push!(red_indices_by_dom[pos].second, idx)
            end
        end
    end

    out_bindings = Pair{Variable,Any}[]
    guard_vars = Variable[]

    # 1. Emit scalar stage guards first (e.g. `_axes_compatible(dom, x)`)
    sg_var = nothing
    if !isempty(scalar_guards)
        sg_var = variable(Symbol(prefix, :_guard_scalar))
        push!(out_bindings, sg_var => _combine_bool_preds(scalar_guards))
        push!(guard_vars, sg_var)
    end

    handled_binding_idxs = Set{Int}()
    handled_guard_doms = Set{Any}()

    # 2. Emit fused single-pass `GuardedReduction` or `ProductMonoid` for each domain group
    #    (guarded by `sg_var` so e.g. axis-length mismatch skips the loop instead of throwing `BoundsError`!)
    for (dom, idxs) in red_indices_by_dom
        has_dom_guard = haskey(dom_guards, dom)
        if has_dom_guard
            push!(handled_guard_doms, dom)
            g_lams = dom_guards[dom]
            iv_g = variable(:i)
            g_body = _combine_bool_preds(Any[substitute(gl.body, gl.vars[1] => iv_g) for gl in g_lams])

            iv_b = variable(:i)
            ms = Tuple( (bindings[k].second::Reduction).monoid for k in idxs )
            b_elems = Any[
                substitute(((bindings[k].second::Reduction).map::Lambda).body, ((bindings[k].second::Reduction).map::Lambda).vars[1] => iv_b)
                for k in idxs
            ]
            gr_term = GuardedReduction(ms, dom, Lambda(iv_g, g_body), Lambda(iv_b, TupleTerm(b_elems)))
            empty_gr = (false, map(monoid_empty, ms)...)
            fused_var = variable(Symbol(prefix, :_fused_guarded))
            push!(
                out_bindings,
                fused_var => (sg_var === nothing ? gr_term : IfTerm(sg_var, gr_term, empty_gr)),
            )
            ok_var = variable(Symbol(prefix, :_ok))
            push!(out_bindings, ok_var => GetIndex(fused_var, Any[1]))
            push!(guard_vars, ok_var)
            for (offset, k) in enumerate(idxs)
                push!(handled_binding_idxs, k)
                push!(out_bindings, bindings[k].first => GetIndex(fused_var, Any[offset + 1]))
            end
        elseif length(idxs) >= 2
            iv_b = variable(:i)
            ms = Tuple( (bindings[k].second::Reduction).monoid for k in idxs )
            b_elems = Any[
                substitute(((bindings[k].second::Reduction).map::Lambda).body, ((bindings[k].second::Reduction).map::Lambda).vars[1] => iv_b)
                for k in idxs
            ]
            pr_term = Reduction(ProductMonoid(ms), dom, Lambda(iv_b, TupleTerm(b_elems)))
            empty_pr = map(m -> monoid_finalize(m, monoid_empty(m)), ms)
            fused_var = variable(Symbol(prefix, :_fused_prod))
            push!(
                out_bindings,
                fused_var => (sg_var === nothing ? pr_term : IfTerm(sg_var, pr_term, empty_pr)),
            )
            for (offset, k) in enumerate(idxs)
                push!(handled_binding_idxs, k)
                push!(out_bindings, bindings[k].first => GetIndex(fused_var, Any[offset]))
            end
        end
    end

    # 3. Emit any remaining domain guards that had no data reductions on their domain
    for (dom, g_lams) in dom_guards
        dom in handled_guard_doms && continue
        iv_g = variable(:i)
        g_body = _combine_bool_preds(Any[substitute(gl.body, gl.vars[1] => iv_g) for gl in g_lams])
        at_term = AllTrue(dom, Lambda(iv_g, g_body))
        gv = variable(Symbol(prefix, :_guard_dom))
        push!(out_bindings, gv => (sg_var === nothing ? at_term : IfTerm(sg_var, at_term, false)))
        push!(guard_vars, gv)
    end

    # 4. Emit remaining non-fused bindings in topological order (guarded by `support_var` if present!)
    combined_guard_var = if isempty(guard_vars)
        nothing
    elseif length(guard_vars) == 1
        guard_vars[1]
    else
        cg = variable(Symbol(prefix, :_all_ok))
        push!(out_bindings, cg => _combine_bool_preds(Any[v for v in guard_vars]))
        cg
    end

    for (idx, (v, rhs)) in enumerate(bindings)
        idx in handled_binding_idxs && continue
        safe_rhs = combined_guard_var === nothing ? rhs : IfTerm(combined_guard_var, rhs, 0.0)
        push!(out_bindings, v => safe_rhs)
    end

    return (out_bindings, combined_guard_var)
end

###############################################################################
# Pass 5: Local Schedule Annotation Hook (`local_schedule`) & `StagedPlan`

struct LoopScheduleInfo
    stage::Stage
    kind::Symbol       # `:static_unroll`, `:chunked_simd_512`, `:fused_product`, `:guarded_fused`, `:grouped_unique`, `:scatter_group`, `:standard_loop`
    monoid_summary::String
    domain::Any
end

function _collect_schedule_info!(out::Vector{LoopScheduleInfo}, t, st::Stage; unroll_threshold::Int = 16)
    if t isa Reduction
        kind = if t.domain isa AbstractRange && length(t.domain) <= unroll_threshold
            :static_unroll
        elseif t.monoid isa SumLogMonoid
            :chunked_simd_512
        elseif t.monoid isa ProductMonoid
            :fused_product
        else
            :standard_loop
        end
        push!(out, LoopScheduleInfo(st, kind, string(typeof(t.monoid)), t.domain))
    elseif t isa GuardedReduction
        push!(out, LoopScheduleInfo(st, :guarded_fused, string(t.monoids), t.domain))
    elseif t isa GroupedSum
        push!(out, LoopScheduleInfo(st, :grouped_unique, "GroupedSum", t.table))
    elseif t isa ScatterWelfordBuild
        push!(out, LoopScheduleInfo(st, :scatter_group, "ScatterWelfordBuild", t.domain))
    elseif t isa Tabulate
        push!(out, LoopScheduleInfo(st, :tabulate, "Tabulate", Tuple(t.domains)))
    elseif t isa SymTerm && TI.isexpr(t)
        for a in TI.arguments(t)
            _collect_schedule_info!(out, a, st; unroll_threshold)
        end
    end
    return nothing
end

"""
    UnsupportedEmission(node_type)

Thrown when a term contains a node that has no Julia `Expr` form.
"""
struct UnsupportedEmission <: Exception
    node_type::Type
end
Base.showerror(io::IO, e::UnsupportedEmission) =
    print(io, "Cannot emit Julia Expr for symbolic node ", e.node_type)

"""
    StageKernel

A stage's bindings compiled to one Julia function `f(inputs...) -> outputs`, so that
preparing data runs as native loops.
"""
struct StageKernel
    inputs::Vector{Variable}
    outputs::Vector{Variable}
    f::Any
end

# Compiled on first use and shared by every runner of the plan. `nothing` means not compiled
# yet; a stage that cannot be emitted holds its `UnsupportedEmission` and is interpreted.
mutable struct StageKernels
    model_args::Union{Nothing,StageKernel,UnsupportedEmission}
    condition::Union{Nothing,StageKernel,UnsupportedEmission}
end
StageKernels() = StageKernels(nothing, nothing)

"""
    StagedPlan

Multi-stage compiled representation separating:
- `model_args_bindings`: precomputed once at `STAGE_MODEL_ARGS` (e.g. `qr(X)`, `X'X`, `∑ t_i`)
- `condition_bindings`: precomputed once at `STAGE_CONDITION` (e.g. `Q'y`, `Welford(y)`, `SumLog(x)`)
- `model_args_ok_var` / `condition_ok_var`: short-circuiting stage-1 support flags
- `eval_expr`: zero-redundancy `STAGE_EVAL` DAG (`LetTerm`-CSE'd and LICM'd)
- `schedules`: post-extraction local loop schedule diagnostics
"""
struct StagedPlan
    original_expr::Any
    senv::StageEnv
    workload::Workload
    optimized::Bool
    model_args_bindings::Vector{Pair{Variable,Any}}
    model_args_ok_var::Union{Variable,Nothing}
    condition_bindings::Vector{Pair{Variable,Any}}
    condition_ok_var::Union{Variable,Nothing}
    eval_guards::Vector{Any}
    eval_expr::Any
    schedules::Vector{LoopScheduleInfo}
    kernels::StageKernels
end
StagedPlan(fields::Vararg{Any,11}) = StagedPlan(fields..., StageKernels())

function Base.show(io::IO, p::StagedPlan)
    n_ev_loops = count(s -> s.stage == STAGE_EVAL, p.schedules)
    print(
        io,
        "StagedPlan(optimized = ", p.optimized,
        ", model_args_summaries = ", length(p.model_args_bindings),
        ", condition_summaries = ", length(p.condition_bindings),
        ", eval_loops = ", n_ev_loops, ")",
    )
end

"""
    local_schedule(plan::StagedPlan; unroll_threshold::Int = 16) -> StagedPlan

Post-Metatheory local hardware/cache schedule pass inspecting loops across stages
(marking static unrolling `< unroll_threshold`, 512-chunk SIMD `SumLogMonoid`,
single-pass fused product reductions, and grouped covariate tables).
"""
function local_schedule(plan::StagedPlan; unroll_threshold::Int = 16)::StagedPlan
    scheds = LoopScheduleInfo[]
    for (_, rhs) in plan.model_args_bindings
        _collect_schedule_info!(scheds, rhs, STAGE_MODEL_ARGS; unroll_threshold)
    end
    for (_, rhs) in plan.condition_bindings
        _collect_schedule_info!(scheds, rhs, STAGE_CONDITION; unroll_threshold)
    end
    _collect_schedule_info!(scheds, plan.eval_expr, STAGE_EVAL; unroll_threshold)
    return StagedPlan(
        plan.original_expr,
        plan.senv,
        plan.workload,
        plan.optimized,
        plan.model_args_bindings,
        plan.model_args_ok_var,
        plan.condition_bindings,
        plan.condition_ok_var,
        plan.eval_guards,
        plan.eval_expr,
        scheds,
    )
end

"""
    compile_staged(
        expr,
        senv::StageEnv = StageEnv();
        workload::Workload = Workload(),
        optimize::Bool = true,
        stabilize::Bool = true,
        group_covariates::Bool = false,
        unroll_threshold::Int = 16,
    ) -> StagedPlan

Compile a symbolic scalar/reduction expression into a multi-stage [`StagedPlan`](@ref).
Setting `optimize = false` bypasses variable separation, stabilization, stage hoisting,
and loop fusion to provide an exact unoptimized reference plan.
"""
function compile_staged(
    raw_expr,
    senv::StageEnv = StageEnv();
    workload::Workload = Workload(),
    optimize::Bool = true,
    stabilize::Bool = true,
    group_covariates::Bool = false,
    unroll_threshold::Int = 16,
)::StagedPlan
    t0 = tosym(raw_expr)
    if !optimize
        p_raw = StagedPlan(
            t0, senv, workload, false,
            Pair{Variable,Any}[], nothing,
            Pair{Variable,Any}[], nothing,
            Any[], t0, LoopScheduleInfo[],
        )
        return local_schedule(p_raw; unroll_threshold)
    end

    opt = optimize_scalar(t0, senv; workload, stabilize, group_covariates)
    guards, core = _split_top_support_guard(opt)

    work_senv = StageEnv(copy(senv.stages), senv.default_stage, copy(senv.dims))

    # Partition top-level support guards by stage
    ma_guards = Any[]
    cond_guards = Any[]
    ev_guards = Any[]
    for g in guards
        for gp in _flatten_and_preds(g)
            gst = expr_stage(gp, work_senv)
            if gst <= STAGE_MODEL_ARGS
                push!(ma_guards, gp)
            elseif gst <= STAGE_CONDITION
                push!(cond_guards, gp)
            else
                push!(ev_guards, gp)
            end
        end
    end

    # Stage 1A: Hoist `STAGE_MODEL_ARGS` summaries (sharing `seen_ma` across `core`, `cond_guards`, and `ev_guards`
    # so shared domains like `1:n` unify to the same `_ma*` variable for single-pass `GuardedReduction` fusion!)
    raw_ma_bindings = Pair{Variable,Any}[]
    seen_ma = Dict{Any,Variable}()
    core1 = _hoist_stage_subtrees!(raw_ma_bindings, seen_ma, core, STAGE_MODEL_ARGS, work_senv, :_ma)
    cond_guards = Any[_hoist_stage_subtrees!(raw_ma_bindings, seen_ma, gp, STAGE_MODEL_ARGS, work_senv, :_ma) for gp in cond_guards]
    ev_guards = Any[_hoist_stage_subtrees!(raw_ma_bindings, seen_ma, gp, STAGE_MODEL_ARGS, work_senv, :_ma) for gp in ev_guards]
    core1 = _reuse_hoisted(core1, seen_ma)
    cond_guards = Any[_reuse_hoisted(gp, seen_ma) for gp in cond_guards]
    ev_guards = Any[_reuse_hoisted(gp, seen_ma) for gp in ev_guards]
    ma_bindings, ma_ok = fuse_stage_bindings(raw_ma_bindings, ma_guards, :_ma)

    # Stage 1B: Hoist `STAGE_CONDITION` summaries (may reference `_ma*` variables!)
    raw_cond_bindings = Pair{Variable,Any}[]
    seen_cond = Dict{Any,Variable}()
    core2 = _hoist_stage_subtrees!(raw_cond_bindings, seen_cond, core1, STAGE_CONDITION, work_senv, :_cond)
    ev_guards = Any[_hoist_stage_subtrees!(raw_cond_bindings, seen_cond, gp, STAGE_CONDITION, work_senv, :_cond) for gp in ev_guards]
    core2 = _reuse_hoisted(core2, seen_cond)
    ev_guards = Any[_reuse_hoisted(gp, seen_cond) for gp in ev_guards]
    cond_bindings, cond_ok = fuse_stage_bindings(raw_cond_bindings, cond_guards, :_cond)

    # Stage 2: Fuse any remaining residual `STAGE_EVAL` loops & run scoped CSE + LICM
    core3 = fuse_residual_sums(core2)
    core4 = scoped_cse_and_licm(_apply_scope_cse(core3))

    plan = StagedPlan(
        t0, senv, workload, true,
        ma_bindings, ma_ok,
        cond_bindings, cond_ok,
        ev_guards, core4, LoopScheduleInfo[],
    )
    return local_schedule(plan; unroll_threshold)
end

###############################################################################
# Mutable-Array-Safe Staged Execution (`StagedRunner`, `BoundStagedCallable`)

# Content fingerprints decide whether a cached summary may be reused, so they must cover
# *every* element: `Base.hash(::AbstractArray)` only samples large arrays, and `hash` of a
# struct holding an array only sees the array's identity. A value whose contents we cannot
# fully inspect has no fingerprint (`nothing`), and any stage reading it is recomputed.

# A bijection of `x` for fixed `h` (and of `h` for fixed `x`), so editing one element of an
# array always changes the lane it feeds.
@inline _mix64(h::UInt64, x::UInt64) = bitrotate((h ⊻ x) * 0x9e3779b97f4a7c15, 29)

_fingerprint(v::Union{Number,AbstractString,Symbol,Type}, h::UInt) = hash(v, hash(typeof(v), h))
_fingerprint(v, h::UInt) = isbits(v) ? hash(objectid(v), h) : nothing

function _fingerprint(v::Union{Tuple,NamedTuple}, h::UInt)
    h = hash(typeof(v), h)
    for x in v
        hx = _fingerprint(x, h)
        hx === nothing && return nothing
        h = hx
    end
    return h
end

# `objectid` stays in the array fingerprints because a cached summary may alias its input.
function _fingerprint(v::AbstractArray, h::UInt)
    h = hash(objectid(v), hash(size(v), h))
    isbits(v) && return h
    for x in v
        hx = _fingerprint(x, h)
        hx === nothing && return nothing
        h = hx
    end
    return h
end

# Four independent lanes keep fingerprinting cheap next to one pass of a fused summary.
function _fingerprint(v::DenseArray{<:Union{Float64,Int64,UInt64}}, h::UInt)
    h64 = hash(objectid(v), hash(size(v), h)) % UInt64
    a, b, c, d = h64, ~h64, bitrotate(h64, 16), bitrotate(h64, 32)
    n = length(v)
    n4 = n - n % 4
    @inbounds for i in 1:4:n4
        a = _mix64(a, reinterpret(UInt64, v[i]))
        b = _mix64(b, reinterpret(UInt64, v[i + 1]))
        c = _mix64(c, reinterpret(UInt64, v[i + 2]))
        d = _mix64(d, reinterpret(UInt64, v[i + 3]))
    end
    @inbounds for i in (n4 + 1):n
        a = _mix64(a, reinterpret(UInt64, v[i]))
    end
    return hash(_mix64(_mix64(_mix64(a, b), c), d), h)
end

function _stage_fingerprint(vars::Vector{Variable}, env::Dict{Variable,Any})::Union{UInt,Nothing}
    h = 0x5374674650 % UInt
    for v in vars
        haskey(env, v) || continue
        hv = _fingerprint(env[v], hash(var_id(v), h))
        hv === nothing && return nothing
        h = hv
    end
    return h
end

@inline _scalar_zero_of(x::Number) = zero(float(x))
@inline _scalar_zero_of(::AbstractArray{T}) where {T<:Number} = zero(float(T))
@inline _scalar_zero_of(x::Tuple) = isempty(x) ? 0.0 : _scalar_zero_of(first(x))
@inline _scalar_zero_of(x::NamedTuple) = isempty(x) ? 0.0 : _scalar_zero_of(first(values(x)))
@inline _scalar_zero_of(_) = 0.0

function _zero_like_eval_env(eval_vars::Vector{Variable}, env::Dict{Variable,Any})
    acc = 0.0
    for v in eval_vars
        haskey(env, v) || continue
        acc = acc + _scalar_zero_of(env[v])
    end
    return acc
end

"""
    BoundStagedCallable

Zero-overhead conditioned evaluator holding frozen stage-1 (`STAGE_MODEL_ARGS` +
`STAGE_CONDITION`) precomputed summaries. Evaluating `bound(eval_env)` or `bound(; θ = ...)`
executes **only** `plan.eval_expr` (`O(1)` when fully separated!), preserving full
`ForwardDiff.Dual` primal and derivative propagation.
"""
struct BoundStagedCallable
    plan::StagedPlan
    frozen_env::Dict{Variable,Any}
    stage1_support_ok::Bool
    eval_vars::Vector{Variable}
    eval_by_name::Dict{Symbol,Variable}
end

function (b::BoundStagedCallable)(
    eval_inputs::AbstractDict{Variable,<:Any} = Dict{Variable,Any}();
    kwargs...,
)
    run_env = copy(b.frozen_env)
    for (k, v) in eval_inputs
        run_env[k] = v
    end
    for (k, v) in kwargs
        haskey(b.eval_by_name, k) || throw(ArgumentError("Unknown dynamic variable `:$k` in BoundStagedCallable"))
        run_env[b.eval_by_name[k]] = v
    end
    if !b.plan.optimized
        return _eval_core(b.plan.eval_expr, run_env)
    end
    if !b.stage1_support_ok
        z = _zero_like_eval_env(b.eval_vars, run_env)
        return oftype(z, -Inf)
    end
    for eg in b.plan.eval_guards
        if !Bool(_eval_core(eg, run_env))
            z = _zero_like_eval_env(b.eval_vars, run_env)
            return oftype(z, -Inf)
        end
    end
    return _eval_core(b.plan.eval_expr, run_env)
end

"""
    StagedRunner(plan::StagedPlan)

Stateful multi-stage executor with content-hash cache invalidation across
`STAGE_MODEL_ARGS` and `STAGE_CONDITION`. Changing conditioning observations `y`
reuses cached `STAGE_MODEL_ARGS` summaries (e.g. `qr(X)` / `X'X`) while recomputing
`STAGE_CONDITION` summaries. Every element of an input array, tuple, or `NamedTuple` is
checked, so mutating one in-place invalidates the affected stage cache. A stage that reads
any other value with mutable contents (e.g. a mutable struct) is recomputed on every call.
"""
mutable struct StagedRunner
    const plan::StagedPlan
    const ma_input_vars::Vector{Variable}
    const cond_input_vars::Vector{Variable}
    const eval_input_vars::Vector{Variable}
    const all_by_name::Dict{Symbol,Variable}
    ma_fp::UInt
    ma_valid::Bool
    ma_cache::Dict{Variable,Any}
    ma_ok::Bool
    cond_fp::UInt
    cond_valid::Bool
    cond_cache::Dict{Variable,Any}
    cond_ok::Bool
    ma_compute_count::Int
    cond_compute_count::Int
end

function StagedRunner(plan::StagedPlan)
    fvs = freevars(plan.original_expr)
    for (v, _) in plan.senv.stages
        push!(fvs, v)
    end
    ma_vars = Variable[]
    cond_vars = Variable[]
    ev_vars = Variable[]
    by_name = Dict{Symbol,Variable}()
    for v in sort!(collect(fvs); by = var_id)
        by_name[var_name(v)] = v
        st = stageof(plan.senv, v)
        if st <= STAGE_MODEL_ARGS
            push!(ma_vars, v)
        elseif st == STAGE_CONDITION
            push!(cond_vars, v)
        else
            push!(ev_vars, v)
        end
    end
    return StagedRunner(
        plan, ma_vars, cond_vars, ev_vars, by_name,
        UInt(0), false, Dict{Variable,Any}(), true,
        UInt(0), false, Dict{Variable,Any}(), true,
        0, 0,
    )
end

function _resolve_runner_inputs(runner::StagedRunner, env::AbstractDict{Variable,<:Any}, kwargs)
    out = Dict{Variable,Any}(k => v for (k, v) in env)
    for (k, v) in kwargs
        haskey(runner.all_by_name, k) || throw(ArgumentError("Unknown variable `:$k` in StagedRunner"))
        out[runner.all_by_name[k]] = v
    end
    return out
end

function _compile_stage(bindings::Vector{Pair{Variable,Any}})
    outputs = Variable[v for (v, _) in bindings]
    free = Set{Variable}()
    foreach(((_, rhs),) -> union!(free, freevars(rhs)), bindings)
    inputs = sort!(collect(setdiff!(free, outputs)); by = var_id)
    syms = Dict{Variable,Any}(v => gensym(var_name(v)) for v in Iterators.flatten((inputs, outputs)))
    body = Expr(:block)
    try
        for (v, rhs) in bindings
            push!(body.args, :($(syms[v]) = $(emit_julia_expr(rhs, syms))))
        end
    catch e
        e isa UnsupportedEmission || rethrow()
        return e
    end
    push!(body.args, Expr(:tuple, Any[syms[v] for v in outputs]...))
    fexpr = Expr(:->, Expr(:tuple, Any[syms[v] for v in inputs]...), body)
    mod = @__MODULE__
    f = RuntimeGeneratedFunctions.RuntimeGeneratedFunction(mod, mod, fexpr; opaque_closures = false)
    return StageKernel(inputs, outputs, RuntimeGeneratedFunctions.drop_expr(f))
end

function _run_stage!(env::Dict{Variable,Any}, kernel::StageKernel, _bindings)
    args = Any[_lookup(env, v) for v in kernel.inputs]
    for (v, val) in zip(kernel.outputs, kernel.f(args...))
        env[v] = val
    end
    return env
end

function _run_stage!(env::Dict{Variable,Any}, ::UnsupportedEmission, bindings)
    for (v, rhs) in bindings
        env[v] = _eval_core(rhs, env)
    end
    return env
end

"""
    bind_stages!(runner::StagedRunner, data_env = Dict{Variable,Any}(); kwargs...) -> BoundStagedCallable

Update `STAGE_MODEL_ARGS` and `STAGE_CONDITION` caches (recomputing only stages whose
input content fingerprints changed) and return a frozen [`BoundStagedCallable`](@ref)
for repeated `STAGE_EVAL` calls.
"""
function bind_stages!(
    runner::StagedRunner,
    data_env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}();
    kwargs...,
)::BoundStagedCallable
    inp = _resolve_runner_inputs(runner, data_env, kwargs)
    plan = runner.plan
    if !plan.optimized
        ev_by_name = Dict{Symbol,Variable}(var_name(v) => v for v in runner.eval_input_vars)
        return BoundStagedCallable(plan, inp, true, runner.eval_input_vars, ev_by_name)
    end

    # 1. Check / refresh `STAGE_MODEL_ARGS`
    cur_ma_fp = _stage_fingerprint(runner.ma_input_vars, inp)
    ma_recomputed = false
    if !runner.ma_valid || cur_ma_fp === nothing || cur_ma_fp != runner.ma_fp
        ma_env = Dict{Variable,Any}(v => inp[v] for v in runner.ma_input_vars if haskey(inp, v))
        kernels = plan.kernels
        if kernels.model_args === nothing
            kernels.model_args = _compile_stage(plan.model_args_bindings)
        end
        _run_stage!(ma_env, kernels.model_args, plan.model_args_bindings)
        runner.ma_cache = ma_env
        runner.ma_ok = plan.model_args_ok_var === nothing ? true : Bool(ma_env[plan.model_args_ok_var])
        runner.ma_fp = something(cur_ma_fp, UInt(0))
        runner.ma_valid = cur_ma_fp !== nothing
        runner.ma_compute_count += 1
        ma_recomputed = true
    end

    # 2. Check / refresh `STAGE_CONDITION` (invalidated if `ma_recomputed` OR `cond` inputs changed!)
    cur_cond_fp = _stage_fingerprint(runner.cond_input_vars, inp)
    if ma_recomputed || !runner.cond_valid || cur_cond_fp === nothing || cur_cond_fp != runner.cond_fp
        c_env = copy(runner.ma_cache)
        for v in runner.cond_input_vars
            haskey(inp, v) && (c_env[v] = inp[v])
        end
        if runner.ma_ok
            kernels = plan.kernels
            if kernels.condition === nothing
                kernels.condition = _compile_stage(plan.condition_bindings)
            end
            _run_stage!(c_env, kernels.condition, plan.condition_bindings)
            runner.cond_ok = plan.condition_ok_var === nothing ? true : Bool(c_env[plan.condition_ok_var])
        else
            runner.cond_ok = false
        end
        runner.cond_cache = c_env
        runner.cond_fp = something(cur_cond_fp, UInt(0))
        runner.cond_valid = cur_cond_fp !== nothing
        runner.cond_compute_count += 1
    end

    ev_by_name = Dict{Symbol,Variable}(var_name(v) => v for v in runner.eval_input_vars)
    return BoundStagedCallable(
        plan,
        copy(runner.cond_cache),
        runner.ma_ok && runner.cond_ok,
        runner.eval_input_vars,
        ev_by_name,
    )
end

function (runner::StagedRunner)(
    full_env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}();
    kwargs...,
)
    inp = _resolve_runner_inputs(runner, full_env, kwargs)
    bound = bind_stages!(runner, inp)
    ev_sub = Dict{Variable,Any}(v => inp[v] for v in runner.eval_input_vars if haskey(inp, v))
    return bound(ev_sub)
end

###############################################################################
# Native Julia `Expr` Code Generator (`emit_julia_expr`, `emit_staged_exprs`)

@inline _as_indexable_domain(d::Union{AbstractRange,AbstractArray,Tuple}) = d
@inline _as_indexable_domain(d) = collect(d)

emit_ext_julia_expr(t, _var_syms::Dict{Variable,Any}; unroll_threshold::Int = 16) =
    throw(UnsupportedEmission(typeof(t)))

_quote_lit(x::Union{Number,Bool}) = x
_quote_lit(s::Symbol) = QuoteNode(s)
_quote_lit(x) = QuoteNode(x)

"""
    emit_julia_expr(term, var_syms::Dict{Variable,Any}; unroll_threshold::Int = 16) -> Expr

Emit a closure-free, `ForwardDiff.Dual`-compatible Julia `Expr` for `term` (including
`LetTerm`, `Sum`, `SumLog` 512-chunk `significand`/`exponent` loops, `WelfordSummary`,
`WelfordCovSummary`, `ProductMonoid`, `GuardedReduction`, and static `< unroll_threshold` unrolling).
"""
function emit_julia_expr(raw_t, var_syms::Dict{Variable,Any}; unroll_threshold::Int = 16)
    t = beta_reduce(tosym(raw_t))
    if t isa Variable
        haskey(var_syms, t) || error("Unmapped symbolic variable $t in emit_julia_expr")
        return var_syms[t]
    elseif !(t isa SymTerm)
        return _quote_lit(t)
    elseif t isa LetTerm
        sub_syms = copy(var_syms)
        assigns = Expr[]
        for (v, rhs) in zip(t.vars, t.rhss)
            rhs_ex = emit_julia_expr(rhs, sub_syms; unroll_threshold)
            gs = gensym(var_name(v))
            sub_syms[v] = gs
            push!(assigns, :($gs = $rhs_ex))
        end
        body_ex = emit_julia_expr(t.body, sub_syms; unroll_threshold)
        return Expr(:let, Expr(:block, assigns...), body_ex)
    elseif t isa SymCall
        op_ex = (t.op isa GlobalRef || t.op isa Function || t.op isa Type || t.op isa Colon) ? t.op : _quote_lit(t.op)
        return Expr(:call, op_ex, Any[emit_julia_expr(a, var_syms; unroll_threshold) for a in t.args]...)
    elseif t isa GetField
        return :($Base.getproperty($(emit_julia_expr(t.obj, var_syms; unroll_threshold)), $(QuoteNode(t.field))))
    elseif t isa GetIndex
        return Expr(
            :call,
            GlobalRef(Base, :getindex),
            emit_julia_expr(t.arr, var_syms; unroll_threshold),
            Any[emit_julia_expr(i, var_syms; unroll_threshold) for i in t.indices]...,
        )
    elseif t isa TupleTerm
        return Expr(:tuple, Any[emit_julia_expr(e, var_syms; unroll_threshold) for e in t.elems]...)
    elseif t isa NamedTupleTerm
        vt = Expr(:tuple, Any[emit_julia_expr(v, var_syms; unroll_threshold) for v in t.vals]...)
        return :(NamedTuple{$(t.names)}($vt))
    elseif t isa IfTerm
        return Expr(
            :if,
            emit_julia_expr(t.cond, var_syms; unroll_threshold),
            emit_julia_expr(t.then_branch, var_syms; unroll_threshold),
            emit_julia_expr(t.else_branch, var_syms; unroll_threshold),
        )
    elseif t isa Reduction && t.map isa Lambda && length(t.map.vars) == 1
        dom_ex = emit_julia_expr(t.domain, var_syms; unroll_threshold)
        iv = t.map.vars[1]
        # Static unrolling for concrete small unit ranges on `SumMonoid`!
        if t.monoid isa SumMonoid && t.domain isa AbstractRange && !isempty(t.domain) && length(t.domain) <= unroll_threshold
            unrolled = Any[]
            for idx_val in t.domain
                sub_syms = copy(var_syms)
                sub_syms[iv] = idx_val
                push!(unrolled, emit_julia_expr(t.map.body, sub_syms; unroll_threshold))
            end
            return foldl((a, b) -> :($a + $b), unrolled)
        elseif t.monoid isa SumMonoid
            # Type-generic `ForwardDiff.Dual`-safe `iterate` accumulator (never hardcodes `0.0`!)
            @gensym dom_s it_s idx_s st_s acc_s
            sub_syms = copy(var_syms)
            sub_syms[iv] = idx_s
            body_ex = emit_julia_expr(t.map.body, sub_syms; unroll_threshold)
            return quote
                let $dom_s = $dom_ex
                    $it_s = $Base.iterate($dom_s)
                    if $it_s === nothing
                        0.0
                    else
                        $idx_s, $st_s = $it_s
                        $acc_s = $body_ex
                        $it_s = $Base.iterate($dom_s, $st_s)
                        while $it_s !== nothing
                            $idx_s, $st_s = $it_s
                            $acc_s = $acc_s + $body_ex
                            $it_s = $Base.iterate($dom_s, $st_s)
                        end
                        $acc_s
                    end
                end
            end
        elseif t.monoid isa AllTrueMonoid
            @gensym idx_s ok_s
            sub_syms = copy(var_syms)
            sub_syms[iv] = idx_s
            body_ex = emit_julia_expr(t.map.body, sub_syms; unroll_threshold)
            return quote
                let $ok_s = true
                    for $idx_s in $dom_ex
                        if !Bool($body_ex)
                            $ok_s = false
                            break
                        end
                    end
                    $ok_s
                end
            end
        else
            @gensym dom_s mon_s it_s idx_s st_s acc_s
            sub_syms = copy(var_syms)
            sub_syms[iv] = idx_s
            body_ex = emit_julia_expr(t.map.body, sub_syms; unroll_threshold)
            return quote
                let $dom_s = $dom_ex, $mon_s = $(t.monoid)
                    $it_s = $Base.iterate($dom_s)
                    if $it_s === nothing
                        $monoid_finalize($mon_s, $monoid_empty($mon_s))
                    else
                        $idx_s, $st_s = $it_s
                        $acc_s = $monoid_embed($mon_s, $body_ex)
                        $it_s = $Base.iterate($dom_s, $st_s)
                        while $it_s !== nothing
                            $idx_s, $st_s = $it_s
                            $acc_s = $monoid_step($mon_s, $acc_s, $body_ex)
                            $it_s = $Base.iterate($dom_s, $st_s)
                        end
                        $monoid_finalize($mon_s, $acc_s)
                    end
                end
            end
        end
    elseif t isa GuardedReduction && t.guard_map isa Lambda && t.body_map isa Lambda
        dom_ex = emit_julia_expr(t.domain, var_syms; unroll_threshold)
        @gensym dom_s gm_s idx_s accs_s first_s ok_s vals_s
        sg = copy(var_syms); sg[t.guard_map.vars[1]] = idx_s
        sb = copy(var_syms); sb[t.body_map.vars[1]] = idx_s
        g_ex = emit_julia_expr(t.guard_map.body, sg; unroll_threshold)
        b_ex = emit_julia_expr(t.body_map.body, sb; unroll_threshold)
        ms_val = t.monoids
        return quote
            let $dom_s = $dom_ex, $gm_s = $ms_val
                $accs_s = $Base.map($monoid_empty, $gm_s)
                $first_s = true
                $ok_s = true
                for $idx_s in $dom_s
                    if !Bool($g_ex)
                        $ok_s = false
                        break
                    end
                    $vals_s = $b_ex
                    $accs_s = $first_s ? $Base.map($monoid_embed, $gm_s, $vals_s) : $Base.map($monoid_step, $gm_s, $accs_s, $vals_s)
                    $first_s = false
                end
                $ok_s ? (true, $Base.map($monoid_finalize, $gm_s, $accs_s)...) : (false, $Base.map($monoid_empty, $gm_s)...)
            end
        end
    elseif t isa GroupBuild && t.key_map isa Lambda
        dom_ex = emit_julia_expr(t.domain, var_syms; unroll_threshold)
        @gensym idx_k keys_s
        sk = copy(var_syms); sk[t.key_map.vars[1]] = idx_k
        k_ex = emit_julia_expr(t.key_map.body, sk; unroll_threshold)
        return quote
            let $keys_s = Any[]
                for $idx_k in $dom_ex
                    $Base.push!($keys_s, $k_ex)
                end
                $build_grouped_table(1:$Base.length($keys_s), $Base.Fix1($Base.getindex, $keys_s))
            end
        end
    elseif t isa GroupedSum && t.key_kernel isa Lambda
        tbl_ex = emit_julia_expr(t.table, var_syms; unroll_threshold)
        @gensym tbl_s j_s u_s acc_s n_s
        sk = copy(var_syms); sk[t.key_kernel.vars[1]] = u_s
        k_ex = emit_julia_expr(t.key_kernel.body, sk; unroll_threshold)
        return quote
            let $tbl_s = $tbl_ex
                $n_s = $Base.length($tbl_s.unique_keys)
                if $n_s == 0
                    0.0
                else
                    $u_s = @inbounds $tbl_s.unique_keys[1]
                    $acc_s = (@inbounds $tbl_s.counts[1]) * ($k_ex)
                    for $j_s in 2:$n_s
                        $u_s = @inbounds $tbl_s.unique_keys[$j_s]
                        $acc_s = $acc_s + (@inbounds $tbl_s.counts[$j_s]) * ($k_ex)
                    end
                    $acc_s
                end
            end
        end
    elseif t isa Tabulate && t.map isa Lambda && length(t.map.vars) == length(t.domains)
        R = length(t.domains)
        dom_exs = Any[emit_julia_expr(d, var_syms; unroll_threshold) for d in t.domains]
        dom_syms = Symbol[gensym(:tdom) for _ in 1:R]
        idx_syms = Symbol[gensym(:tidx) for _ in 1:R]
        sub_syms = copy(var_syms)
        for m in 1:R
            sub_syms[t.map.vars[m]] = idx_syms[m]
        end
        body_ex = emit_julia_expr(t.map.body, sub_syms; unroll_threshold)
        @gensym dims_s ci_s it_s I_s st_s first_s out_s
        let_binds = Any[:($(dom_syms[m]) = $_as_indexable_domain($(dom_exs[m]))) for m in 1:R]
        dim_tup_ex = Expr(:tuple, Any[:($Base.length($(dom_syms[m]))) for m in 1:R]...)
        bind_first_idxs = Expr(:block, Any[:($(idx_syms[m]) = @inbounds $(dom_syms[m])[$I_s[$m]]) for m in 1:R]...)
        return quote
            let $(let_binds...)
                $dims_s = $dim_tup_ex
                $ci_s = $Base.CartesianIndices($dims_s)
                $it_s = $Base.iterate($ci_s)
                if $it_s === nothing
                    $Base.Array{Float64}(undef, $dims_s...)
                else
                    $I_s, $st_s = $it_s
                    $bind_first_idxs
                    $first_s = $body_ex
                    $out_s = $Base.Array{typeof($first_s)}(undef, $dims_s...)
                    @inbounds $out_s[$I_s] = $first_s
                    $it_s = $Base.iterate($ci_s, $st_s)
                    while $it_s !== nothing
                        $I_s, $st_s = $it_s
                        $bind_first_idxs
                        @inbounds $out_s[$I_s] = $body_ex
                        $it_s = $Base.iterate($ci_s, $st_s)
                    end
                    $out_s
                end
            end
        end
    elseif t isa ScatterWelfordBuild && t.group_map isa Lambda && t.val_map isa Lambda
        dom_ex = emit_julia_expr(t.domain, var_syms; unroll_threshold)
        ng_ex = emit_julia_expr(t.num_groups, var_syms; unroll_threshold)
        @gensym idx_s acc_s
        sg = copy(var_syms); sg[t.group_map.vars[1]] = idx_s
        sv = copy(var_syms); sv[t.val_map.vars[1]] = idx_s
        g_ex = emit_julia_expr(t.group_map.body, sg; unroll_threshold)
        v_ex = emit_julia_expr(t.val_map.body, sv; unroll_threshold)
        return quote
            let $acc_s = $scatter_welford_empty($ng_ex)
                for $idx_s in $dom_ex
                    $scatter_welford_step!($acc_s, $g_ex, $v_ex)
                end
                $acc_s
            end
        end
    end
    return emit_ext_julia_expr(t, var_syms; unroll_threshold)
end

"""
    emit_eval_stage_expr(
        plan::StagedPlan,
        frozen_summary_exprs::Dict{Variable,Any},
        eval_var_exprs::Dict{Variable,Any};
        unroll_threshold::Int = 16,
    ) -> Expr

Emit the specialized inner-loop `STAGE_EVAL` Julia `Expr` given expressions/values for
precomputed stage-1 summary variables (`frozen_summary_exprs`) and dynamic `STAGE_EVAL`
variables (`eval_var_exprs`).
"""
function emit_eval_stage_expr(
    plan::StagedPlan,
    frozen_summary_exprs::Dict{Variable,Any},
    eval_var_exprs::Dict{Variable,Any};
    unroll_threshold::Int = 16,
)
    var_map = merge(frozen_summary_exprs, eval_var_exprs)
    core_ex = emit_julia_expr(plan.eval_expr, var_map; unroll_threshold)

    # Build type-preserving `-Inf` expression for `ForwardDiff.Dual` safety on guard failure
    zero_terms = Any[:($_scalar_zero_of($ex)) for ex in values(eval_var_exprs)]
    zero_ex = isempty(zero_terms) ? :(0.0) : foldl((a, b) -> :($a + $b), zero_terms)
    neginf_ex = :(oftype($zero_ex, -Inf))

    ok_checks = Any[]
    if plan.model_args_ok_var !== nothing && haskey(var_map, plan.model_args_ok_var)
        push!(ok_checks, var_map[plan.model_args_ok_var])
    end
    if plan.condition_ok_var !== nothing && haskey(var_map, plan.condition_ok_var)
        push!(ok_checks, var_map[plan.condition_ok_var])
    end
    for eg in plan.eval_guards
        push!(ok_checks, emit_julia_expr(eg, var_map; unroll_threshold))
    end
    isempty(ok_checks) && return core_ex
    cond_ex = foldl((a, b) -> :($a && $b), ok_checks)
    return :(if $cond_ex
        $core_ex
    else
        $neginf_ex
    end)
end
