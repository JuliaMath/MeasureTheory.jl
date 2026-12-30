# Modular `Metatheory` v3 (`ale/3.0`) equational theories for `MeasureTheory.SymbolicCodegen`:
# - `SCALAR_ALGEBRA_THEORY`
# - `LINEAR_OP_THEORY` / `make_linear_op_theory`
# - `REDUCTION_THEORY` (`REDUCTION_COMPACT_THEORY`, `REDUCTION_FISSION_THEORY`, `FUBINI_THEORY`)
# - `SEPARATION_THEORY` / `make_separation_theory`
# - `CONTRACTION_THEORY` / `make_contraction_theory`
# - `STABILIZATION_THEORY` / `make_stabilization_theory`
# - `GROUPING_THEORY` / `make_grouping_theory`

using Metatheory: @theory, @rule, RewriteRule, EGraph, SaturationParams, saturate!, extract!, addexpr!, union!
using Metatheory.EGraphs: EClass

###############################################################################
# Cycle-safe, binder-aware grounded extraction helpers for `@theory` dynamic rules

function _node_extract_penalty(@nospecialize(op), prefer_desugared::Bool)::Float64
    if prefer_desugared
        # Prefer `Sum` / `Tabulate` over `dot` / broadcasts / already-stabilized summaries
        # so multi-step rules (e.g. `dot -> Sum` followed by `_indexed_poly_expand` / QR)
        # compose cleanly through the e-graph!
        (op === dot || op === Base.Broadcast.materialize ||
         op === Base.Broadcast.broadcasted || op === Base.broadcast) && return 1.0e4
        (op === l2_qr_eval_ssq || op === l2_qr_project || op === l2_qr_design ||
         op === gram_xtx || op === gram_xtz || op === gram_xty || op === gram_yty ||
         op === col_sums || op === _bilinear_form || op === GroupedSum ||
         op === GroupBuild || op === ScatterWelfordBuild) && return 1.0e5
        return 1.0
    else
        (op === Tabulate || op === Reduction) && return 15.0
        (op === GroupedSum || op === GroupBuild || op === ScatterWelfordBuild) && return 25.0
        return 1.0
    end
end

function _extract_eclass_grounded(
    g::EGraph{SymTerm},
    cid_raw::Id;
    avoid::Union{Variable,Nothing} = nothing,
    prefer_desugared::Bool = false,
)
    memo = Dict{Tuple{Id,Union{Variable,Nothing}},Tuple{Float64,Any}}()
    visiting = Set{Tuple{Id,Union{Variable,Nothing}}}()

    function solve(raw_id::Id, forb::Union{Variable,Nothing})::Tuple{Float64,Any}
        cid = Metatheory.find(g, raw_id)
        key = (cid, forb)
        haskey(memo, key) && return memo[key]
        ec = g.classes[IdKey(cid)]

        # Fast path: check leaf constants first
        for n in ec.nodes
            if !v_isexpr(n)
                val = get_constant(g, v_head(n))
                if forb === nothing || !(forb in freevars(val))
                    res = (0.5, val)
                    memo[key] = res
                    return res
                end
            end
        end

        key in visiting && return (Inf, nothing)
        push!(visiting, key)

        best_c = Inf
        best_t = nothing

        for n in ec.nodes
            v_isexpr(n) || continue
            op = get_constant(g, v_head(n))
            ch = v_children(n)
            pen = _node_extract_penalty(op, prefer_desugared)
            if prefer_desugared
                if op === Reduction && length(ch) == 3
                    # Penalize already-stabilized monoids when looking for algebraic `Sum` core
                    mon_ec = g.classes[IdKey(Metatheory.find(g, ch[1]))]
                    for mn in mon_ec.nodes
                        if !v_isexpr(mn)
                            mv = get_constant(g, v_head(mn))
                            if mv isa Union{WelfordMonoid,WelfordCovMonoid,SumLogMonoid}
                                pen += 1.0e5
                            end
                        end
                    end
                elseif op === (*) && length(ch) == 2 &&
                       any(m -> v_isexpr(m) && get_constant(g, v_head(m)) === Tabulate, ec.nodes)
                    # Prefer `Tabulate` over un-desugared matrix-vector `A * b`
                    pen += 1.0e4
                elseif op === GetIndex && !isempty(ch)
                    # Prefer beta-reduced element expressions over `GetIndex` on `Tabulate` / broadcast / matvec
                    arr_ec = g.classes[IdKey(Metatheory.find(g, ch[1]))]
                    for an in arr_ec.nodes
                        if v_isexpr(an)
                            aop = get_constant(g, v_head(an))
                            if aop === Tabulate || aop === Base.Broadcast.materialize ||
                               aop === Base.Broadcast.broadcasted || aop === Base.broadcast
                                pen += 1.0e4
                                break
                            end
                        end
                    end
                end
            end

            if op === Lambda && length(ch) == 2
                c_vars, t_vars = solve(ch[1], nothing)
                t_vars isa Tuple || continue
                shadowed = forb !== nothing && (forb in t_vars)
                c_body, t_body = solve(ch[2], shadowed ? nothing : forb)
                t_body === nothing && continue
                tot = pen + c_vars + c_body
                if tot < best_c
                    best_c = tot
                    best_t = TI.maketerm(SymTerm, Lambda, Any[t_vars, t_body], nothing)
                end
            elseif op === LetTerm && length(ch) >= 2
                c_vars, t_vars = solve(ch[1], nothing)
                t_vars isa Tuple || continue
                m_rhss = length(ch) - 2
                length(t_vars) == m_rhss || continue
                cur_forb = forb
                rhs_terms = Vector{Any}(undef, m_rhss)
                tot = pen + c_vars
                ok_let = true
                for k in 1:m_rhss
                    cr, tr = solve(ch[2 + k], cur_forb)
                    if tr === nothing
                        ok_let = false
                        break
                    end
                    rhs_terms[k] = tr
                    tot += cr
                    if cur_forb !== nothing && t_vars[k] === cur_forb
                        cur_forb = nothing
                    end
                end
                ok_let || continue
                cb, tb = solve(ch[2], cur_forb)
                tb === nothing && continue
                tot += cb
                if tot < best_c
                    best_c = tot
                    best_t = TI.maketerm(SymTerm, LetTerm, Any[t_vars, tb, rhs_terms...], nothing)
                end
            else
                m = length(ch)
                args = Vector{Any}(undef, m)
                tot = pen
                ok = true
                for k in 1:m
                    ck, tk = solve(ch[k], forb)
                    if tk === nothing
                        ok = false
                        break
                    end
                    args[k] = tk
                    tot += ck
                end
                ok || continue
                if tot < best_c
                    best_c = tot
                    best_t = TI.maketerm(SymTerm, op, args, nothing)
                end
            end
        end

        delete!(visiting, key)
        res = (best_c, best_t)
        if best_t !== nothing
            memo[key] = res
        end
        return res
    end

    return solve(cid_raw, avoid)[2]
end

@inline _ec_rep(::Nothing, x) = x
@inline _ec_rep(g::EGraph{SymTerm}, x) =
    x isa EClass ? _extract_eclass_grounded(g, x.id; prefer_desugared = false) : x

@inline _ec_desugared_rep(::Nothing, x) = x
@inline _ec_desugared_rep(g::EGraph{SymTerm}, x) =
    x isa EClass ? _extract_eclass_grounded(g, x.id; prefer_desugared = true) : x

@inline function _ec_rep_avoiding(::Nothing, x, v::Variable)
    return (v in freevars(x)) ? nothing : x
end
@inline function _ec_rep_avoiding(g::EGraph{SymTerm}, x, v::Variable)
    if x isa EClass
        return _extract_eclass_grounded(g, x.id; avoid = v, prefer_desugared = false)
    end
    return (v in freevars(x)) ? nothing : x
end

function _contains_reduction(t)::Bool
    t isa Reduction && return true
    if t isa SymTerm && TI.isexpr(t)
        return any(_contains_reduction, TI.arguments(t))
    end
    return false
end

function _is_reduced_sum_core(body_rep, iv::Variable)::Bool
    adds = _flatten_add(body_rep)
    length(adds) == 1 && adds[1][1] == 1 || return false
    ms, facs = _flatten_mul(body_rep)
    ms == 1 || return false
    return all(f -> iv in freevars(f), facs)
end

###############################################################################
# 1. `SCALAR_ALGEBRA_THEORY`: Ring identities, constant folding, links, beta & projections

@inline _sc_add(a::Number, b::Number) = a + b
@inline _sc_add(a, b) = SymCall(+, Any[a, b])
@inline _sc_sub(a::Number, b::Number) = a - b
@inline _sc_sub(a, b) = SymCall(-, Any[a, b])
@inline _sc_neg(a::Number) = -a
@inline _sc_neg(a) = SymCall(-, Any[a])
@inline _sc_mul(a::Number, b::Number) = a * b
@inline _sc_mul(a, b) = SymCall(*, Any[a, b])
@inline _sc_div(a::Number, b::Number) = a / b
@inline _sc_div(a, b) = SymCall(/, Any[a, b])

function _rule_beta_apply(g, vars_raw, body_raw, args_raw)
    vars = _ec_rep(g, vars_raw)
    (vars isa Tuple && length(vars) == length(args_raw)) || return nothing
    body_t = _ec_rep(g, body_raw)
    body_t === nothing && return nothing
    subs = Dict{Variable,Any}()
    for (v, a) in zip(vars, args_raw)
        at = _ec_rep(g, a)
        at === nothing && return nothing
        subs[v] = at
    end
    return substitute(body_t, subs)
end

function _rule_tuple_getindex(g, tup_raw, k::Integer)
    k >= 1 || return nothing
    if g !== nothing && tup_raw isa EClass
        ec = g.classes[IdKey(Metatheory.find(g, tup_raw.id))]
        for n in ec.nodes
            if v_isexpr(n) && get_constant(g, v_head(n)) === TupleTerm
                ch = v_children(n)
                k <= length(ch) && return g[ch[k]]
            end
        end
    end
    tup = _ec_rep(g, tup_raw)
    (tup isa TupleTerm && k <= length(tup.elems)) && return tup.elems[k]
    return nothing
end

function _rule_nt_getfield(g, nt_raw, f::Symbol)
    if g !== nothing && nt_raw isa EClass
        ec = g.classes[IdKey(Metatheory.find(g, nt_raw.id))]
        for n in ec.nodes
            if v_isexpr(n) && get_constant(g, v_head(n)) === NamedTupleTerm
                ch = v_children(n)
                if !isempty(ch)
                    names = _ec_rep(g, g[ch[1]])
                    if names isa Tuple && f in names && length(names) == length(ch) - 1
                        idx = findfirst(==(f), names)::Int
                        return g[ch[1 + idx]]
                    end
                end
            end
        end
    end
    nt = _ec_rep(g, nt_raw)
    (nt isa NamedTupleTerm && f in nt.names) && return nt.vals[findfirst(==(f), nt.names)::Int]
    return nothing
end

const SCALAR_ALGEBRA_THEORY = @theory x y a b c d e vars body a1 a2 a3 tup nt k f begin
    +(a, b, c) --> (a + b) + c
    +(a, b, c, d) --> ((a + b) + c) + d
    +(a, b, c, d, e) --> (((a + b) + c) + d) + e
    *(a, b, c) --> (a * b) * c
    *(a, b, c, d) --> ((a * b) * c) * d
    *(a, b, c, d, e) --> (((a * b) * c) * d) * e
    x + 0 --> x
    0 + x --> x
    x - 0 --> x
    0 - x --> -x
    x + 0.0 --> x
    0.0 + x --> x
    x - 0.0 --> x
    0.0 - x --> -x
    x - x --> 0
    x * 1 --> x
    1 * x --> x
    x * 1.0 --> x
    1.0 * x --> x
    x * -1 --> -x
    -1 * x --> -x
    x * -1.0 --> -x
    -1.0 * x --> -x
    x / 1 --> x
    x / 1.0 --> x
    -(-x) --> x
    x^1 --> x
    x^0 --> 1
    (a * b)^2 --> (a^2) * (b^2)
    (a / b)^2 --> (a^2) / (b^2)
    abs2(a * b) --> abs2(a) * abs2(b)
    abs2(a / b) --> abs2(a) / abs2(b)

    # IEEE-754-safe zero multiplication (never folds `0 * Inf` or `0 * -Inf`)
    a::Number * x => (iszero(a) && !(_ec_rep(_egraph, x) isa Number && isinf(_ec_rep(_egraph, x))) ? zero(a) : nothing)
    x * a::Number => (iszero(a) && !(_ec_rep(_egraph, x) isa Number && isinf(_ec_rep(_egraph, x))) ? zero(a) : nothing)
    a::Number / x => (iszero(a) && !(_ec_rep(_egraph, x) isa Number && iszero(_ec_rep(_egraph, x))) ? zero(a) : nothing)

    # Exact numeric constant folding
    a::Number + b::Number => a + b
    a::Number - b::Number => a - b
    a::Number * b::Number => a * b
    a::Number / b::Number => (!iszero(b) ? (a / b) : nothing)
    -(a::Number) => -a
    (x + a::Number) + b::Number => (iszero(a + b) ? x : _sc_add(x, a + b))
    a::Number * (b::Number * x) => _sc_mul(a * b, x)

    # Boolean & conditional identities
    true & x --> x
    x & true --> x
    false & x --> false
    x & false --> false
    IfTerm(true, x, y) --> x
    IfTerm(false, x, y) --> y
    IfTerm(c, x, x) --> x

    # Beta reduction & tuple / named-tuple projections
    Apply(Lambda(vars::Tuple, body)) => _rule_beta_apply(_egraph, vars, body, ())
    Apply(Lambda(vars::Tuple, body), a1) => _rule_beta_apply(_egraph, vars, body, (a1,))
    Apply(Lambda(vars::Tuple, body), a1, a2) => _rule_beta_apply(_egraph, vars, body, (a1, a2))
    Apply(Lambda(vars::Tuple, body), a1, a2, a3) => _rule_beta_apply(_egraph, vars, body, (a1, a2, a3))
    GetIndex(tup, k::Integer) => _rule_tuple_getindex(_egraph, tup, k)
    GetField(nt, f::Symbol) => _rule_nt_getfield(_egraph, nt, f)

    # Exponential, log, link, and pointwise numerical-stability identities
    exp(log(x)) --> x
    exp(0) --> 1
    exp(0.0) --> 1.0
    log(1) --> 0
    log(1.0) --> 0.0
    inv(1 + exp(-x)) == logistic(x)
    1 / (1 + exp(-x)) == logistic(x)
    exp(x) / (1 + exp(x)) == logistic(x)
    log(1 + exp(x)) == log1pexp(x)
    log(exp(x) + 1) == log1pexp(x)
    log(1 + x) --> log1p(x)
    log(x + 1) --> log1p(x)
    log(1.0 + x) --> log1p(x)
    log(x + 1.0) --> log1p(x)
end

###############################################################################
# 2. `LINEAR_OP_THEORY`: `dot(u, v)`, `A * b`, broadcast indexing, and `Tabulate` beta

function _is_2d_matrix_eclass(g, x, senv::StageEnv)::Bool
    if g !== nothing && x isa EClass
        ec = g.classes[IdKey(Metatheory.find(g, x.id))]
        for n in ec.nodes
            h = get_constant(g, v_head(n))
            if !v_isexpr(n)
                _is_2d_matrix_expr(h, senv) && return true
            elseif h === Tabulate && length(v_children(n)) == 3
                return true
            end
        end
        return false
    end
    return _is_2d_matrix_expr(x, senv)
end

function _is_1d_vector_eclass(g, x, senv::StageEnv)::Bool
    if g !== nothing && x isa EClass
        ec = g.classes[IdKey(Metatheory.find(g, x.id))]
        for n in ec.nodes
            h = get_constant(g, v_head(n))
            if !v_isexpr(n)
                _is_1d_vector_expr(h, senv) && return true
            elseif h === Tabulate && length(v_children(n)) == 2
                return true
            elseif h === Base.Broadcast.materialize || h === Base.Broadcast.broadcasted || h === Base.broadcast
                return true
            elseif h === (*) && length(v_children(n)) == 2 &&
                   _is_2d_matrix_eclass(g, g[v_children(n)[1]], senv)
                return true
            end
        end
        return false
    end
    return _is_1d_vector_expr(x, senv)
end

function _rule_tabulate_getindex(g, doms_raw, vars_raw, body_raw, idxs_raw, senv::StageEnv)
    vars = _ec_rep(g, vars_raw)
    (vars isa Tuple && length(doms_raw) == length(idxs_raw) == length(vars)) || return nothing
    dom_terms = Vector{Any}(undef, length(doms_raw))
    for k in eachindex(doms_raw)
        dt = _ec_rep(g, doms_raw[k])
        (dt !== nothing && _is_one_based_domain(dt)) || return nothing
        dom_terms[k] = dt
    end
    body_t = _ec_desugared_rep(g, body_raw)
    body_t === nothing && return nothing
    # Do not undo already-separated closed stage-1 `Tabulate` sufficient-statistic tensors!
    if !isempty(senv.stages)
        tab_t = Tabulate(dom_terms, Lambda(vars, body_t))
        expr_stage(tab_t, senv) <= STAGE_CONDITION && return nothing
    end
    subs = Dict{Variable,Any}()
    for (v, ix) in zip(vars, idxs_raw)
        ixt = _ec_rep(g, ix)
        ixt === nothing && return nothing
        subs[v] = ixt
    end
    return substitute(body_t, subs)
end

function _slice_elem_and_dom_eclass(g, u_raw, jv::Variable, senv::StageEnv)
    u = _ec_rep(g, u_raw)
    u === nothing && return nothing
    if u isa GetIndex && length(u.indices) == 2 && u.indices[2] === Colon()
        return (GetIndex(u.arr, Any[u.indices[1], jv]), _axis_domain(u.arr, 2, senv), true)
    elseif u isa SymCall && u.op === Base.view && length(u.args) == 3 && u.args[3] === Colon()
        return (GetIndex(u.args[1], Any[u.args[2], jv]), _axis_domain(u.args[1], 2, senv), true)
    elseif u isa GetIndex && length(u.indices) == 2 && u.indices[1] === Colon()
        return (GetIndex(u.arr, Any[jv, u.indices[2]]), _axis_domain(u.arr, 1, senv), true)
    elseif u isa SymCall && u.op === Base.view && length(u.args) == 3 && u.args[2] === Colon()
        return (GetIndex(u.args[1], Any[jv, u.args[3]]), _axis_domain(u.args[1], 1, senv), true)
    end
    u_des = _ec_desugared_rep(g, u_raw)
    if u_des isa Tabulate && length(u_des.domains) == 1 && _is_one_based_domain(u_des.domains[1]) &&
       u_des.map isa Lambda && length(u_des.map.vars) == 1
        return (substitute(u_des.map.body, u_des.map.vars[1] => jv), u_des.domains[1], true)
    end
    return (GetIndex(u_raw, Any[jv]), _vec_domain(u, senv), false)
end

function _rule_dot_to_sum(g, u_raw, v_raw, senv::StageEnv)
    u_t = _ec_rep(g, u_raw)
    v_t = _ec_rep(g, v_raw)
    (u_t === nothing || v_t === nothing) && return nothing
    jv = _det_binder(:j, (:dot, u_t, v_t), u_t, v_t)
    su = _slice_elem_and_dom_eclass(g, u_raw, jv, senv)
    sv = _slice_elem_and_dom_eclass(g, v_raw, jv, senv)
    (su === nothing || sv === nothing) && return nothing
    eu, du, slice_u = su
    ev, dv, _ = sv
    dom = du isa AbstractUnitRange ? du :
          (dv isa AbstractUnitRange ? dv : (slice_u ? du : dv))
    return Sum(dom, Lambda(jv, _sc_mul(eu, ev)))
end

function _rule_matvec_to_tabulate(g, A_raw, b_raw, senv::StageEnv)
    (_is_2d_matrix_eclass(g, A_raw, senv) && _is_1d_vector_eclass(g, b_raw, senv)) || return nothing
    A_t = _ec_rep(g, A_raw)
    b_t = _ec_rep(g, b_raw)
    (A_t === nothing || b_t === nothing) && return nothing
    d1 = _axis_domain(A_t, 1, senv)
    d2 = _axis_domain(A_t, 2, senv)
    iv = _det_binder(:i, (:matvec_i, A_t, b_t), A_t, b_t, d1, d2)
    jv = _det_binder(:j, (:matvec_j, A_t, b_t), A_t, b_t, d1, d2, iv)
    return Tabulate(Any[d1], Lambda(iv, Sum(d2, Lambda(jv, GetIndex(A_raw, Any[iv, jv]) * GetIndex(b_raw, Any[jv])))))
end

function _rule_bcast_getindex(g, f_raw, bargs_raw, idx_raw, senv::StageEnv)
    f_op = _ec_rep(g, f_raw)
    f_op === nothing && return nothing
    p_args = Any[
        _is_1d_vector_eclass(g, ba, senv) ? GetIndex(ba, Any[idx_raw]) : ba
        for ba in bargs_raw
    ]
    return SymCall(f_op, p_args)
end

function _find_bcast_in_eclass(g::EGraph{SymTerm}, cid::Id)
    ec = g.classes[IdKey(Metatheory.find(g, cid))]
    for n in ec.nodes
        v_isexpr(n) || continue
        op = get_constant(g, v_head(n))
        ch = v_children(n)
        if (op === Base.Broadcast.broadcasted || op === Base.broadcast) && length(ch) >= 2
            return (g[ch[1]], EClass[g[ch[k]] for k in 2:length(ch)])
        elseif op === Base.Broadcast.materialize && length(ch) == 1
            ec_in = g.classes[IdKey(Metatheory.find(g, ch[1]))]
            for nin in ec_in.nodes
                v_isexpr(nin) || continue
                opin = get_constant(g, v_head(nin))
                chin = v_children(nin)
                if (opin === Base.Broadcast.broadcasted || opin === Base.broadcast) && length(chin) >= 2
                    return (g[chin[1]], EClass[g[chin[k]] for k in 2:length(chin)])
                end
            end
        end
    end
    return nothing
end

function _rule_bcast_eclass_getindex(g, arr_raw, idx_raw, senv::StageEnv)
    if g !== nothing && arr_raw isa EClass
        bc = _find_bcast_in_eclass(g, arr_raw.id)
        bc !== nothing && return _rule_bcast_getindex(g, bc[1], bc[2], idx_raw, senv)
        return nothing
    end
    bc_t = _match_broadcast_call(arr_raw)
    bc_t !== nothing && return _rule_bcast_getindex(nothing, bc_t[1], bc_t[2], idx_raw, senv)
    return nothing
end

function make_linear_op_theory(senv::StageEnv = StageEnv())::Vector{RewriteRule}
    return @theory u v A b arr idx d1 d2 d3 i1 i2 i3 vars body begin
        GetIndex(Tabulate(d1, Lambda(vars::Tuple, body)), i1) =>
            _rule_tabulate_getindex(_egraph, (d1,), vars, body, (i1,), senv)
        GetIndex(Tabulate(d1, d2, Lambda(vars::Tuple, body)), i1, i2) =>
            _rule_tabulate_getindex(_egraph, (d1, d2), vars, body, (i1, i2), senv)
        GetIndex(Tabulate(d1, d2, d3, Lambda(vars::Tuple, body)), i1, i2, i3) =>
            _rule_tabulate_getindex(_egraph, (d1, d2, d3), vars, body, (i1, i2, i3), senv)

        dot(u, v) => _rule_dot_to_sum(_egraph, u, v, senv)

        A * b => _rule_matvec_to_tabulate(_egraph, A, b, senv)

        GetIndex(arr, idx) => _rule_bcast_eclass_getindex(_egraph, arr, idx, senv)
    end
end

const LINEAR_OP_THEORY = make_linear_op_theory()

###############################################################################
# 3. `REDUCTION_THEORY`: Finite-domain reduction identities, hoisting, & Fubini

function _rule_empty_reduction(g, m::AbstractMonoid, dom_raw)
    d = _ec_rep(g, dom_raw)
    if (d isa AbstractRange || d isa AbstractArray || d isa Tuple) && isempty(d)
        return monoid_finalize(m, monoid_empty(m))
    end
    return nothing
end

function _rule_singleton_reduction(g, m::AbstractMonoid, dom_raw, vars::Tuple, body_raw)
    length(vars) == 1 || return nothing
    m isa Union{SumMonoid,ProdMonoid,MaxMonoid,MinMonoid,AllTrueMonoid,LogSumExpMonoid,SumLogMonoid} || return nothing
    d = _ec_rep(g, dom_raw)
    if (d isa AbstractRange || d isa AbstractArray || d isa Tuple) && length(d) == 1
        bt = _ec_rep(g, body_raw)
        bt === nothing && return nothing
        val = fold_scalar_constants(substitute(bt, vars[1] => first(d)))
        return m isa SumLogMonoid ? log(val) : val
    end
    return nothing
end

function _rule_alltrue_const(g, dom_raw, vars::Tuple, body_raw)
    length(vars) == 1 || return nothing
    d = _ec_rep(g, dom_raw)
    (d !== nothing && is_finite_domain(d) === true) || return nothing
    c_wit = _ec_rep_avoiding(g, body_raw, vars[1])
    c_wit === nothing && return nothing
    c_wit === true && return true
    if d isa AbstractRange || d isa AbstractArray || d isa Tuple
        return isempty(d) ? true : c_wit
    end
    return IfTerm(symeq(domain_length_expr(d), 0), true, c_wit)
end

function _rule_alltrue_mul_ineq(g, dom_raw, vars::Tuple, body_raw)
    length(vars) == 1 || return nothing
    d = _ec_rep(g, dom_raw)
    (d !== nothing && is_finite_domain(d) === true) || return nothing
    bt = _ec_rep(g, body_raw)
    bt === nothing && return nothing
    iv = vars[1]
    m_ineq = _match_mul_zero_ineq(bt, iv)
    m_ineq === nothing && return nothing
    a_ex, b_ex, is_strict = m_ineq
    fn = is_strict ? _eval_all_mul_pos : _eval_all_mul_nonneg
    is_emp = (d isa AbstractRange || d isa AbstractArray || d isa Tuple) ?
             isempty(d) : symeq(domain_length_expr(d), 0)
    return SymCall(
        fn,
        Any[
            is_emp,
            AllTrue(dom_raw, Lambda(vars, SymCall(_not_isnan, Any[a_ex]))),
            Minimum(dom_raw, Lambda(vars, a_ex)),
            Maximum(dom_raw, Lambda(vars, a_ex)),
            b_ex,
        ],
    )
end

function _rule_sum_const(g, dom_raw, vars::Tuple, body_raw)
    length(vars) == 1 || return nothing
    d = _ec_rep(g, dom_raw)
    (d !== nothing && is_finite_domain(d) === true) || return nothing
    c_wit = _ec_rep_avoiding(g, body_raw, vars[1])
    c_wit === nothing && return nothing
    (c_wit isa Number && iszero(c_wit)) && return zero(c_wit)
    return fold_scalar_constants(_sc_mul(domain_length_expr(d), c_wit))
end

function _rule_sum_hoist_mul(g, dom_raw, vars::Tuple, op_fn, a_raw, b_raw)
    length(vars) == 1 || return nothing
    d = _ec_rep(g, dom_raw)
    (d !== nothing && is_finite_domain(d) === true) || return nothing
    ar = _ec_rep(g, a_raw)
    br = _ec_rep(g, b_raw)
    (ar === nothing || br === nothing) && return nothing
    bt = SymCall(op_fn, Any[ar, br])
    iv = vars[1]
    sgn, facs = _flatten_mul(bt)
    indep = Any[]
    dep = Any[]
    for f in facs
        if iv in freevars(f)
            push!(dep, f)
        else
            push!(indep, f)
        end
    end
    ((!isempty(indep) || sgn == -1) && !isempty(dep)) || return nothing
    c_part = _rebuild_mul(sgn, indep)
    dep_part = _rebuild_mul(1, dep)
    return _sc_mul(c_part, Reduction(SumMonoid(), dom_raw, Lambda(vars, dep_part)))
end

function _rule_sum_xlogy_1st(g, op_fn, dom_raw, vars::Tuple, a_raw, b_raw)
    length(vars) == 1 || return nothing
    d = _ec_rep(g, dom_raw)
    (d !== nothing && is_finite_domain(d) === true) || return nothing
    cb = _ec_rep_avoiding(g, b_raw, vars[1])
    cb === nothing && return nothing
    _ec_rep_avoiding(g, a_raw, vars[1]) !== nothing && return nothing
    return SymCall(op_fn, Any[Reduction(SumMonoid(), dom_raw, Lambda(vars, a_raw)), cb])
end

function _rule_sum_indicator(g, dom_raw, vars::Tuple, cond_raw, then_raw, else_raw)
    length(vars) == 1 || return nothing
    d = _ec_rep(g, dom_raw)
    (d !== nothing && is_unit_range_domain(d)) || return nothing
    er = _ec_rep(g, else_raw)
    (er isa Number && iszero(er)) || return nothing
    cr = _ec_rep(g, cond_raw)
    tr = _ec_rep(g, then_raw)
    (cr === nothing || tr === nothing) && return nothing
    ind = _match_indicator(IfTerm(cr, tr, er), vars[1])
    ind === nothing && return nothing
    j_val, then_ex = ind
    eval_at_j = fold_scalar_constants(substitute(then_ex, vars[1] => j_val))
    if d isa AbstractRange && j_val isa Integer
        return (j_val in d) ? eval_at_j : 0
    end
    return IfTerm(symin(j_val, d), eval_at_j, 0)
end

function _rule_sum_telescoping(g, dom_raw, vars::Tuple, a_raw, b_raw)
    length(vars) == 1 || return nothing
    d = _ec_rep(g, dom_raw)
    (d !== nothing && is_unit_range_domain(d)) || return nothing
    ar = _ec_rep(g, a_raw)
    br = _ec_rep(g, b_raw)
    (ar === nothing || br === nothing) && return nothing
    return _match_telescoping(ar - br, vars[1], d)
end

function _rule_fubini_swap(g, dom_i_raw, vars_i::Tuple, dom_j_raw, vars_j::Tuple, body_raw)
    (length(vars_i) == 1 && length(vars_j) == 1 && vars_i[1] !== vars_j[1]) || return nothing
    di = _ec_rep(g, dom_i_raw)
    dj = _ec_rep(g, dom_j_raw)
    (di !== nothing && dj !== nothing &&
     is_finite_domain(di) === true && is_finite_domain(dj) === true) || return nothing
    (!(vars_i[1] in freevars(dj)) && !(vars_j[1] in freevars(di))) || return nothing
    return Reduction(SumMonoid(), dom_j_raw, Lambda(vars_j, Reduction(SumMonoid(), dom_i_raw, Lambda(vars_i, body_raw))))
end

function _rule_fubini_distribute_mul(g, dom_i_raw, vars_i::Tuple, c_raw, dom_j_raw, vars_j::Tuple, f_raw)
    (length(vars_i) == 1 && length(vars_j) == 1 && vars_i[1] !== vars_j[1]) || return nothing
    di = _ec_rep(g, dom_i_raw)
    dj = _ec_rep(g, dom_j_raw)
    (di !== nothing && dj !== nothing &&
     is_finite_domain(di) === true && is_finite_domain(dj) === true) || return nothing
    (!(vars_i[1] in freevars(dj)) && !(vars_j[1] in freevars(di))) || return nothing
    c_wit = _ec_rep_avoiding(g, c_raw, vars_j[1])
    (c_wit !== nothing && (vars_i[1] in freevars(c_wit))) || return nothing
    return Reduction(SumMonoid(), dom_j_raw, Lambda(vars_j, Reduction(SumMonoid(), dom_i_raw, Lambda(vars_i, _sc_mul(c_wit, f_raw)))))
end

function _rule_cauchy_sum_mul(g, dom_j_raw, vars_j::Tuple, u_raw, dom_k_raw, vars_k::Tuple, v_raw)
    (length(vars_j) == 1 && length(vars_k) == 1) || return nothing
    dj = _ec_rep(g, dom_j_raw)
    dk = _ec_rep(g, dom_k_raw)
    (dj !== nothing && dk !== nothing &&
     is_finite_domain(dj) === true && is_finite_domain(dk) === true) || return nothing
    ut = _ec_rep(g, u_raw)
    vt = _ec_rep(g, v_raw)
    (ut !== nothing && vt !== nothing && !_contains_reduction(ut) && !_contains_reduction(vt)) || return nothing
    jv = vars_j[1]
    kv_orig = vars_k[1]
    if kv_orig === jv || (kv_orig in freevars(ut)) || (jv in freevars(dk))
        lam_k = Lambda((kv_orig,), vt)
        kv = _det_binder(var_name(kv_orig), (:cauchy, dj, dk, Lambda(vars_j, ut), lam_k), dj, dk, ut, lam_k, jv)
        vt_sub = substitute(vt, kv_orig => kv)
        return Reduction(SumMonoid(), dom_j_raw, Lambda(vars_j, Reduction(SumMonoid(), dom_k_raw, Lambda((kv,), _sc_mul(u_raw, vt_sub)))))
    end
    return Reduction(SumMonoid(), dom_j_raw, Lambda(vars_j, Reduction(SumMonoid(), dom_k_raw, Lambda(vars_k, _sc_mul(u_raw, v_raw)))))
end

const REDUCTION_COMPACT_THEORY = @theory m ms ma dom vars body a b c cond then_b else_b begin
    # Empty & singleton domains
    Reduction(m::AbstractMonoid, dom, Lambda(vars::Tuple, body)) =>
        _rule_empty_reduction(_egraph, m, dom)
    Reduction(m::AbstractMonoid, dom, Lambda(vars::Tuple, body)) =>
        _rule_singleton_reduction(_egraph, m, dom, vars, body)

    # `AllTrue` conjunction fission, constant collapse, and IEEE-754 multiplicative sign separation
    Reduction(ma::AllTrueMonoid, dom, Lambda(vars::Tuple, a & b)) =>
        ((length(vars) == 1 && is_finite_domain(_ec_rep(_egraph, dom)) === true) ?
         symand(Reduction(ma, dom, Lambda(vars, a)), Reduction(ma, dom, Lambda(vars, b))) : nothing)
    Reduction(ma::AllTrueMonoid, dom, Lambda(vars::Tuple, body)) =>
        _rule_alltrue_const(_egraph, dom, vars, body)
    Reduction(ma::AllTrueMonoid, dom, Lambda(vars::Tuple, body)) =>
        _rule_alltrue_mul_ineq(_egraph, dom, vars, body)

    # Finite `Sum` constant collapse, invariant factor hoisting, `xlogy`/`xlog1py` linearity,
    # indicator elimination, and telescoping sums
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, body)) =>
        _rule_sum_const(_egraph, dom, vars, body)
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, a * b)) =>
        _rule_sum_hoist_mul(_egraph, dom, vars, *, a, b)
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, a / b)) =>
        _rule_sum_hoist_mul(_egraph, dom, vars, /, a, b)
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, -a)) =>
        ((length(vars) == 1 && is_finite_domain(_ec_rep(_egraph, dom)) === true) ?
         -Reduction(ms, dom, Lambda(vars, a)) : nothing)
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, xlogy(a, b))) =>
        _rule_sum_xlogy_1st(_egraph, xlogy, dom, vars, a, b)
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, xlog1py(a, b))) =>
        _rule_sum_xlogy_1st(_egraph, xlog1py, dom, vars, a, b)
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, IfTerm(cond, then_b, else_b))) =>
        _rule_sum_indicator(_egraph, dom, vars, cond, then_b, else_b)
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, a - b)) =>
        _rule_sum_telescoping(_egraph, dom, vars, a, b)
end

const REDUCTION_FISSION_THEORY = @theory ms dom vars a b begin
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, a + b)) =>
        ((length(vars) == 1 && is_finite_domain(_ec_rep(_egraph, dom)) === true) ?
         (Reduction(ms, dom, Lambda(vars, a)) + Reduction(ms, dom, Lambda(vars, b))) : nothing)
    Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, a - b)) =>
        ((length(vars) == 1 && is_finite_domain(_ec_rep(_egraph, dom)) === true) ?
         (Reduction(ms, dom, Lambda(vars, a)) - Reduction(ms, dom, Lambda(vars, b))) : nothing)
end

const FUBINI_THEORY = @theory ms1 ms2 dom_i dom_j vars_i vars_j body c u v begin
    Reduction(ms1::SumMonoid, dom_i, Lambda(vars_i::Tuple, Reduction(ms2::SumMonoid, dom_j, Lambda(vars_j::Tuple, body)))) =>
        _rule_fubini_swap(_egraph, dom_i, vars_i, dom_j, vars_j, body)

    Reduction(ms1::SumMonoid, dom_i, Lambda(vars_i::Tuple, c * Reduction(ms2::SumMonoid, dom_j, Lambda(vars_j::Tuple, body)))) =>
        _rule_fubini_distribute_mul(_egraph, dom_i, vars_i, c, dom_j, vars_j, body)
    Reduction(ms1::SumMonoid, dom_i, Lambda(vars_i::Tuple, Reduction(ms2::SumMonoid, dom_j, Lambda(vars_j::Tuple, body)) * c)) =>
        _rule_fubini_distribute_mul(_egraph, dom_i, vars_i, c, dom_j, vars_j, body)

    Reduction(ms1::SumMonoid, dom_i, Lambda(vars_i::Tuple, u)) * Reduction(ms2::SumMonoid, dom_j, Lambda(vars_j::Tuple, v)) =>
        _rule_cauchy_sum_mul(_egraph, dom_i, vars_i, u, dom_j, vars_j, v)
    (Reduction(ms1::SumMonoid, dom_i, Lambda(vars_i::Tuple, u)))^2 =>
        _rule_cauchy_sum_mul(_egraph, dom_i, vars_i, u, dom_i, vars_i, u)
    abs2(Reduction(ms1::SumMonoid, dom_i, Lambda(vars_i::Tuple, u))) =>
        _rule_cauchy_sum_mul(_egraph, dom_i, vars_i, u, dom_i, vars_i, u)
end

const REDUCTION_THEORY = RewriteRule[REDUCTION_COMPACT_THEORY...; REDUCTION_FISSION_THEORY...]

###############################################################################
# 4. `SEPARATION_THEORY`: Stage-aware separation of variables & `Tabulate` lifting

function _rule_sum_xlogy_2nd(g, is_1p::Bool, dom_raw, vars::Tuple, p_raw, d_raw, senv::StageEnv, data_stage::Stage)
    length(vars) == 1 || return nothing
    dom_t = _ec_rep(g, dom_raw)
    (dom_t !== nothing && is_finite_domain(dom_t) === true && expr_stage(dom_t, senv) <= data_stage) || return nothing
    iv = vars[1]
    p_wit = _ec_rep_avoiding(g, p_raw, iv)
    p_wit === nothing && return nothing
    d_t = _ec_rep(g, d_raw)
    (d_t !== nothing && (iv in freevars(d_t)) &&
     all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(d_t))) || return nothing
    log_arg = is_1p ? _sc_add(1, d_t) : d_t
    return _sc_mul(p_wit, Reduction(SumMonoid(), dom_raw, Lambda(vars, SymCall(log, Any[log_arg]))))
end

function _rule_sum_indexed_poly_separate(
    g,
    dom_raw,
    vars::Tuple,
    body_raw,
    senv::StageEnv,
    data_stage::Stage,
    stabilize::Bool,
)
    length(vars) == 1 || return nothing
    dom_t = _ec_rep(g, dom_raw)
    (dom_t !== nothing && is_finite_domain(dom_t) === true && expr_stage(dom_t, senv) <= data_stage) || return nothing
    iv = vars[1]
    body_t = _ec_desugared_rep(g, body_raw)
    (body_t !== nothing && _is_reduced_sum_core(body_t, iv)) || return nothing

    # When `stabilize = true`, never emit numerically unstable raw second moments for 1D quadratics
    # that `STABILIZATION_THEORY` already lowers to `O(1)` centered `WelfordSummary` / `WelfordCovSummary`!
    if stabilize && (
        _match_1d_centered_quadratic(body_t, iv, senv, data_stage) !== nothing ||
        _match_grouped_1d_quadratic(body_t, iv, senv, data_stage) !== nothing ||
        _match_1d_regression_quadratic(body_t, iv, senv, data_stage) !== nothing
    )
        return nothing
    end

    # Must genuinely mix data and `> data_stage` dynamic parameters
    fvs = freevars(body_t)
    any(v -> v !== iv && stageof(senv, v) > data_stage, fvs) || return nothing

    ibasis = _indexed_poly_expand(body_t, iv, senv, data_stage)
    ibasis === nothing && return nothing

    # Avoid trivial identity re-emission of an already-separated single unindexed term
    if length(ibasis) == 1 && isempty(ibasis[1].binders) &&
       ((ibasis[1].param_expr isa Number && isone(ibasis[1].param_expr)) || !(iv in freevars(ibasis[1].data_coeff)))
        return nothing
    end

    out_parts = Tuple{Int,Any}[]
    for (b_idx, bt) in enumerate(ibasis)
        if isempty(bt.binders)
            data_red = if !(iv in freevars(bt.data_coeff))
                fold_scalar_constants(domain_length_expr(dom_t) * bt.data_coeff)
            else
                Sum(dom_t, Lambda(vars, bt.data_coeff))
            end
            push!(out_parts, (1, fold_scalar_constants(data_red * bt.param_expr)))
        else
            r = length(bt.binders)
            # Move pure numeric constants from `bt.data_coeff` onto `bt.param_expr` so `Tabulate`
            # exposes clean `X[i, j] * y[i]` contractions for `CONTRACTION_THEORY`!
            ds, dfacs = _flatten_mul(bt.data_coeff)
            num_c = ds == -1 ? -1 : 1
            clean_dfacs = Any[]
            for df in dfacs
                if df isa Number
                    num_c = num_c * df
                else
                    push!(clean_dfacs, df)
                end
            end
            clean_d = _rebuild_mul(1, clean_dfacs)
            clean_p = fold_scalar_constants(num_c * bt.param_expr)

            b_vars_tup = Tuple(bd[1] for bd in bt.binders)
            lam_d_key = Lambda((iv, b_vars_tup...), clean_d)
            lam_p_key = Lambda(b_vars_tup, clean_p)

            fv_i = _det_binder(var_name(iv), (:sep_i, b_idx, dom_t, lam_d_key), dom_t, lam_d_key, lam_p_key)
            t_vars = Vector{Variable}(undef, r)
            e_vars = Vector{Variable}(undef, r)
            doms_r = Any[bd[2] for bd in bt.binders]
            acc_avoid = Any[dom_t, lam_d_key, lam_p_key, fv_i, doms_r...]
            for k in 1:r
                tv = _det_binder(var_name(bt.binders[k][1]), (:sep_t, b_idx, k, dom_t, lam_d_key), acc_avoid...)
                t_vars[k] = tv
                push!(acc_avoid, tv)
                ev = _det_binder(var_name(bt.binders[k][1]), (:sep_e, b_idx, k, dom_t, lam_p_key), acc_avoid...)
                e_vars[k] = ev
                push!(acc_avoid, ev)
            end

            d_subs = Dict{Variable,Any}(iv => fv_i)
            p_subs = Dict{Variable,Any}()
            for k in 1:r
                d_subs[bt.binders[k][1]] = t_vars[k]
                p_subs[bt.binders[k][1]] = e_vars[k]
            end
            d_body = substitute(clean_d, d_subs)
            inner_sum = !(fv_i in freevars(d_body)) ?
                        fold_scalar_constants(domain_length_expr(dom_t) * d_body) :
                        Sum(dom_t, Lambda(fv_i, d_body))
            tab_node = Tabulate(doms_r, Lambda(Tuple(t_vars), inner_sum))

            p_body = substitute(clean_p, p_subs)
            contract_ex = fold_scalar_constants(GetIndex(tab_node, Any[e_vars...]) * p_body)
            for k in r:-1:1
                contract_ex = Sum(doms_r[k], Lambda(e_vars[k], contract_ex))
            end
            push!(out_parts, (1, contract_ex))
        end
    end
    return _rebuild_add(out_parts)
end

function make_separation_theory(
    senv::StageEnv = StageEnv();
    data_stage::Stage = STAGE_CONDITION,
    stabilize::Bool = false,
)::Vector{RewriteRule}
    return @theory ms dom vars body p d begin
        Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, xlogy(p, d))) =>
            _rule_sum_xlogy_2nd(_egraph, false, dom, vars, p, d, senv, data_stage)
        Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, xlog1py(p, d))) =>
            _rule_sum_xlogy_2nd(_egraph, true, dom, vars, p, d, senv, data_stage)
        Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, body)) =>
            _rule_sum_indexed_poly_separate(_egraph, dom, vars, body, senv, data_stage, stabilize)
    end
end

const SEPARATION_THEORY = make_separation_theory()

###############################################################################
# 5. `CONTRACTION_THEORY`: Stage-1 `Tabulate` materialization & BLAS / `dot` realization

function _rule_lift_1d_stage1_tabulate(
    g,
    dom_j_raw,
    vars_j::Tuple,
    p_raw,
    dom_i_raw,
    vars_i::Tuple,
    d_raw,
    senv::StageEnv,
    data_stage::Stage,
)
    (length(vars_j) == 1 && length(vars_i) == 1 && vars_j[1] !== vars_i[1]) || return nothing
    dj = _ec_rep(g, dom_j_raw)
    di = _ec_rep(g, dom_i_raw)
    (dj !== nothing && di !== nothing && _is_one_based_domain(dj) &&
     is_finite_domain(di) === true && expr_stage(dj, senv) <= data_stage &&
     expr_stage(di, senv) <= data_stage) || return nothing
    jv = vars_j[1]
    iv = vars_i[1]
    pt = _ec_rep(g, p_raw)
    dt = _ec_rep(g, d_raw)
    (pt !== nothing && dt !== nothing) || return nothing
    # `p` must depend on `> data_stage` parameters (and not `iv`); `d` must be pure `<= data_stage` data!
    (!(iv in freevars(pt)) && any(v -> v !== jv && stageof(senv, v) > data_stage, freevars(pt))) || return nothing
    all(v -> v === iv || v === jv || stageof(senv, v) <= data_stage, freevars(dt)) || return nothing

    lam_ji = Lambda((jv, iv), dt)
    tj = _det_binder(var_name(jv), (:tab_lift1_j, dj, di, lam_ji), dj, di, lam_ji)
    ti = _det_binder(var_name(iv), (:tab_lift1_i, dj, di, lam_ji), dj, di, lam_ji, tj)
    dt_sub = substitute(dt, Dict{Variable,Any}(jv => tj, iv => ti))
    tab = Tabulate(Any[dj], Lambda(tj, Sum(di, Lambda(ti, dt_sub))))
    return Sum(dom_j_raw, Lambda(vars_j, _sc_mul(GetIndex(tab, Any[jv]), p_raw)))
end

function _rule_realize_1d_tabulate(g, dom_j_raw, vars_j::Tuple, dom_i_raw, vars_i::Tuple, body_raw, senv::StageEnv)
    (length(vars_j) == 1 && length(vars_i) == 1) || return nothing
    dj = _ec_rep(g, dom_j_raw)
    di = _ec_rep(g, dom_i_raw)
    bt = _ec_rep(g, body_raw)
    (dj !== nothing && di !== nothing && bt !== nothing) || return nothing
    jv = vars_j[1]
    iv = vars_i[1]
    ms, facs = _flatten_mul(bt)
    ms == 1 || return nothing
    x_mat = nothing
    y_vec = nothing
    for f in facs
        if x_mat === nothing && f isa GetIndex && length(f.indices) == 2 &&
           f.indices[1] === iv && f.indices[2] === jv &&
           !(iv in freevars(f.arr)) && !(jv in freevars(f.arr)) &&
           _matches_matrix_axis(di, f.arr, 1, senv) && _matches_matrix_axis(dj, f.arr, 2, senv)
            x_mat = f.arr
        elseif y_vec === nothing && f isa GetIndex && length(f.indices) == 1 &&
               f.indices[1] === iv && !(iv in freevars(f.arr)) && !(jv in freevars(f.arr)) &&
               _matches_vector_axis(di, f.arr, senv)
            y_vec = f.arr
        else
            return nothing
        end
    end
    x_mat === nothing && return nothing
    return y_vec === nothing ? SymCall(col_sums, Any[x_mat]) : SymCall(gram_xty, Any[x_mat, y_vec])
end

function _rule_realize_2d_tabulate(
    g,
    dom_j_raw,
    dom_k_raw,
    vars_jk::Tuple,
    dom_i_raw,
    vars_i::Tuple,
    body_raw,
    senv::StageEnv,
)
    (length(vars_jk) == 2 && length(vars_i) == 1) || return nothing
    dj = _ec_rep(g, dom_j_raw)
    dk = _ec_rep(g, dom_k_raw)
    di = _ec_rep(g, dom_i_raw)
    bt = _ec_rep(g, body_raw)
    (dj !== nothing && dk !== nothing && di !== nothing && bt !== nothing) || return nothing
    jv, kv = vars_jk[1], vars_jk[2]
    iv = vars_i[1]
    ms, facs = _flatten_mul(bt)
    (ms == 1 && length(facs) == 2) || return nothing
    f1, f2 = facs[1], facs[2]
    for (a, b) in ((f1, f2), (f2, f1))
        if a isa GetIndex && length(a.indices) == 2 && a.indices[1] === iv && a.indices[2] === jv &&
           b isa GetIndex && length(b.indices) == 2 && b.indices[1] === iv && b.indices[2] === kv &&
           !(iv in freevars(a.arr)) && !(jv in freevars(a.arr)) && !(kv in freevars(a.arr)) &&
           !(iv in freevars(b.arr)) && !(jv in freevars(b.arr)) && !(kv in freevars(b.arr)) &&
           _matches_matrix_axis(di, a.arr, 1, senv) && _matches_matrix_axis(dj, a.arr, 2, senv) &&
           _matches_matrix_axis(di, b.arr, 1, senv) && _matches_matrix_axis(dk, b.arr, 2, senv)
            return a.arr == b.arr ? SymCall(gram_xtx, Any[a.arr]) : SymCall(gram_xtz, Any[a.arr, b.arr])
        end
    end
    return nothing
end

function _rule_realize_1d_sum_contraction(g, dom_raw, vars::Tuple, body_raw, senv::StageEnv)
    length(vars) == 1 || return nothing
    dj = _ec_rep(g, dom_raw)
    (dj !== nothing && _is_one_based_domain(dj)) || return nothing
    jv = vars[1]
    bt = _ec_rep(g, body_raw)
    bt === nothing && return nothing

    # 1. `Sum(I, i -> y[i]^2)` -> `gram_yty(y)`
    if ((bt isa SymCall && bt.op === (^) && length(bt.args) == 2 && bt.args[2] == 2) ||
        (bt isa SymCall && bt.op === abs2 && length(bt.args) == 1)) &&
       bt.args[1] isa GetIndex && length(bt.args[1].indices) == 1 && bt.args[1].indices[1] === jv &&
       !(jv in freevars(bt.args[1].arr)) && _matches_vector_axis(dj, bt.args[1].arr, senv)
        return SymCall(gram_yty, Any[bt.args[1].arr])
    end

    ms, facs = _flatten_mul(bt)

    # 2. 2D nested `Sum(J, j -> ... * Sum(K, k -> M[j, k] * u[j] * v[k]))` -> `c * _bilinear_form(u, M, v)`
    inner_idx = findfirst(
        f -> f isa Reduction && f.monoid isa SumMonoid && f.map isa Lambda &&
             length(f.map.vars) == 1 && _is_one_based_domain(f.domain),
        facs,
    )
    if inner_idx !== nothing
        isum = facs[inner_idx]::Reduction
        dk = isum.domain
        kv = isum.map.vars[1]
        ims, ifacs = _flatten_mul(isum.map.body)
        all_facs = vcat(Any[facs[i] for i in eachindex(facs) if i != inner_idx], ifacs)
        tot_s = ms * ims
        m_arr = nothing
        u_arr = nothing
        v_arr = nothing
        consts = Any[]
        ok_bi = true
        for f in all_facs
            if m_arr === nothing && f isa GetIndex && length(f.indices) == 2 &&
               f.indices[1] === jv && f.indices[2] === kv &&
               !(jv in freevars(f.arr)) && !(kv in freevars(f.arr)) &&
               _matches_matrix_axis(dj, f.arr, 1, senv) && _matches_matrix_axis(dk, f.arr, 2, senv)
                m_arr = f.arr
            elseif u_arr === nothing && f isa GetIndex && length(f.indices) == 1 &&
                   f.indices[1] === jv && !(jv in freevars(f.arr)) && !(kv in freevars(f.arr)) &&
                   _matches_vector_axis(dj, f.arr, senv)
                u_arr = f.arr
            elseif v_arr === nothing && f isa GetIndex && length(f.indices) == 1 &&
                   f.indices[1] === kv && !(jv in freevars(f.arr)) && !(kv in freevars(f.arr)) &&
                   _matches_vector_axis(dk, f.arr, senv)
                v_arr = f.arr
            elseif !(jv in freevars(f)) && !(kv in freevars(f))
                push!(consts, f)
            else
                ok_bi = false
                break
            end
        end
        if ok_bi && m_arr !== nothing && u_arr !== nothing && v_arr !== nothing
            c_ex = _rebuild_mul(tot_s, consts)
            return fold_scalar_constants(c_ex * SymCall(_bilinear_form, Any[u_arr, m_arr, v_arr]))
        end
    end

    # 3. 1D `Sum(J, j -> c * u[j] * v[j])` -> `c * dot(u, v)`
    u_arr = nothing
    v_arr = nothing
    consts = Any[]
    ok_dot = true
    for f in facs
        if u_arr === nothing && f isa GetIndex && length(f.indices) == 1 &&
           f.indices[1] === jv && !(jv in freevars(f.arr)) &&
           _matches_vector_axis(dj, f.arr, senv)
            u_arr = f.arr
        elseif v_arr === nothing && f isa GetIndex && length(f.indices) == 1 &&
               f.indices[1] === jv && !(jv in freevars(f.arr)) &&
               _matches_vector_axis(dj, f.arr, senv)
            v_arr = f.arr
        elseif !(jv in freevars(f))
            push!(consts, f)
        else
            ok_dot = false
            break
        end
    end
    if ok_dot && u_arr !== nothing && v_arr !== nothing
        c_ex = _rebuild_mul(ms, consts)
        return fold_scalar_constants(c_ex * SymCall(dot, Any[u_arr, v_arr]))
    end
    return nothing
end

function make_contraction_theory(
    senv::StageEnv = StageEnv();
    data_stage::Stage = STAGE_CONDITION,
)::Vector{RewriteRule}
    return @theory ms1 ms2 dom_j dom_k dom_i vars_j vars_jk vars_i body p d begin
        # Lift outer-parameter 1D contraction `Sum_j (p_j * Sum_i d_ij)` into stage-1 `Tabulate`
        Reduction(ms1::SumMonoid, dom_j, Lambda(vars_j::Tuple, p * Reduction(ms2::SumMonoid, dom_i, Lambda(vars_i::Tuple, d)))) =>
            _rule_lift_1d_stage1_tabulate(_egraph, dom_j, vars_j, p, dom_i, vars_i, d, senv, data_stage)
        Reduction(ms1::SumMonoid, dom_j, Lambda(vars_j::Tuple, Reduction(ms2::SumMonoid, dom_i, Lambda(vars_i::Tuple, d)) * p)) =>
            _rule_lift_1d_stage1_tabulate(_egraph, dom_j, vars_j, p, dom_i, vars_i, d, senv, data_stage)

        # Realize stage-1 1D & 2D `Tabulate` tensors as BLAS `gram_xty`, `col_sums`, `gram_xtx`, `gram_xtz`
        Tabulate(dom_j, Lambda(vars_j::Tuple, Reduction(ms1::SumMonoid, dom_i, Lambda(vars_i::Tuple, body)))) =>
            _rule_realize_1d_tabulate(_egraph, dom_j, vars_j, dom_i, vars_i, body, senv)
        Tabulate(dom_j, dom_k, Lambda(vars_jk::Tuple, Reduction(ms1::SumMonoid, dom_i, Lambda(vars_i::Tuple, body)))) =>
            _rule_realize_2d_tabulate(_egraph, dom_j, dom_k, vars_jk, dom_i, vars_i, body, senv)

        # Realize 1D/2D `Sum` contractions as `gram_yty`, `dot`, and `_bilinear_form`
        Reduction(ms1::SumMonoid, dom_j, Lambda(vars_j::Tuple, body)) =>
            _rule_realize_1d_sum_contraction(_egraph, dom_j, vars_j, body, senv)
    end
end

const CONTRACTION_THEORY = make_contraction_theory()

###############################################################################
# 6. `STABILIZATION_THEORY`: `SumLog`, centered Welford, scatter Welford, & L2 Householder QR

function _rule_stabilize_sum_quadratics(
    g,
    dom_raw,
    vars::Tuple,
    body_raw,
    senv::StageEnv,
    data_stage::Stage,
    wl::Workload,
)
    length(vars) == 1 || return nothing
    dom_t = _ec_rep(g, dom_raw)
    (dom_t !== nothing && is_finite_domain(dom_t) === true && expr_stage(dom_t, senv) <= data_stage) || return nothing
    iv = vars[1]
    body_t = _ec_desugared_rep(g, body_raw)
    (body_t !== nothing && _is_reduced_sum_core(body_t, iv)) || return nothing

    # 1. 1D centered Welford: `∑ (z(i) - μ)^2 = M2 + n * (μ - mean_z)^2` (O(1) memory)
    cq = _match_1d_centered_quadratic(body_t, iv, senv, data_stage)
    if cq !== nothing
        z_ex, μ_ex = cq
        w_sum = WelfordSummary(dom_t, Lambda(vars, z_ex))
        n_w = GetIndex(w_sum, Any[1])
        mean_w = GetIndex(w_sum, Any[2])
        m2_w = GetIndex(w_sum, Any[3])
        return m2_w + n_w * (μ_ex - mean_w)^2
    end

    # 2. Grouped 1D scatter Welford: `∑_{i=1}^n (z(i) - θ[group(i)])^2` -> `O(G)`
    gq = _match_grouped_1d_quadratic(body_t, iv, senv, data_stage)
    if gq !== nothing
        z_ex, g_ex, θ_vec, G_ex = gq
        sw = ScatterWelfordBuild(dom_t, G_ex, Lambda(vars, g_ex), Lambda(vars, z_ex))
        ns_g = GetIndex(sw, Any[1])
        means_g = GetIndex(sw, Any[2])
        m2s_g = GetIndex(sw, Any[3])
        gv = _det_binder(:g, (:scatter_g, dom_t, G_ex, g_ex, z_ex, θ_vec), dom_t, G_ex, g_ex, z_ex, θ_vec)
        return Sum(
            1:G_ex,
            Lambda(gv, GetIndex(m2s_g, Any[gv]) + GetIndex(ns_g, Any[gv]) * (GetIndex(θ_vec, Any[gv]) - GetIndex(means_g, Any[gv]))^2),
        )
    end

    # 3. 1D centered affine regression: `∑ (y(i) - α - β*x(i))^2` via `WelfordCovSummary` (O(1) memory)
    rq = _match_1d_regression_quadratic(body_t, iv, senv, data_stage)
    if rq !== nothing
        x_ex, y_ex, α_ex, β_ex = rq
        wc = WelfordCovSummary(dom_t, Lambda(vars, TupleTerm(Any[x_ex, y_ex])))
        nw = GetIndex(wc, Any[1])
        mx = GetIndex(wc, Any[2])
        my = GetIndex(wc, Any[3])
        mxx = GetIndex(wc, Any[4])
        myy = GetIndex(wc, Any[5])
        cxy = GetIndex(wc, Any[6])
        r_perp_y = IfTerm(symgt(mxx, 0.0), myy - (cxy * cxy) / mxx, myy)
        beta_hat = IfTerm(symgt(mxx, 0.0), cxy / mxx, 0.0)
        slope_ssq = r_perp_y + mxx * (β_ex - beta_hat)^2
        mean_ssq = nw * (my - α_ex - β_ex * mx)^2
        return slope_ssq + mean_ssq
    end

    # 4. Universal weighted/unweighted L2 centered Householder QR (`enforce_budget = false`:
    #    union candidate into the e-class and let `stages.jl` + `extract_workload_optimal`
    #    select QR vs Gram vs Direct residuals under `Workload`!)
    return _try_stabilize_l2_least_squares(
        dom_t, iv, body_t, 1, senv, data_stage, wl;
        enforce_budget = false,
    )
end

function make_stabilization_theory(
    senv::StageEnv = StageEnv();
    workload::Workload = Workload(),
    data_stage::Stage = STAGE_CONDITION,
)::Vector{RewriteRule}
    return @theory ms dom vars arg body begin
        # 512-chunk `significand`/`exponent` `SumLog` for `∑ log(f(i))` and `∑ log1p(f(i))`
        Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, log(arg))) =>
            ((length(vars) == 1 && is_finite_domain(_ec_rep(_egraph, dom)) === true) ?
             SumLog(dom, Lambda(vars, arg)) : nothing)
        Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, log1p(arg))) =>
            ((length(vars) == 1 && is_finite_domain(_ec_rep(_egraph, dom)) === true) ?
             SumLog(dom, Lambda(vars, _sc_add(1, arg))) : nothing)

        # Centered Welford, scatter Welford, and universal L2 Householder QR
        Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, body)) =>
            _rule_stabilize_sum_quadratics(_egraph, dom, vars, body, senv, data_stage, workload)
    end
end

const STABILIZATION_THEORY = make_stabilization_theory()

###############################################################################
# 7. `GROUPING_THEORY`: Repeated-covariate `GroupBuild` + `GroupedSum` compression

function _rule_group_sum(g, dom_raw, vars::Tuple, body_raw, senv::StageEnv, data_stage::Stage)
    length(vars) == 1 || return nothing
    dom_t = _ec_rep(g, dom_raw)
    (dom_t !== nothing && is_finite_domain(dom_t) === true && expr_stage(dom_t, senv) <= data_stage) || return nothing
    bt = _ec_rep(g, body_raw)
    (bt !== nothing && _is_reduced_sum_core(bt, vars[1])) || return nothing
    cand = group_by_known_covariates(Sum(dom_t, Lambda(vars, bt)), senv; data_stage)
    cand isa GroupedSum && return cand
    return nothing
end

function make_grouping_theory(
    senv::StageEnv = StageEnv();
    data_stage::Stage = STAGE_CONDITION,
)::Vector{RewriteRule}
    return @theory ms dom vars body begin
        Reduction(ms::SumMonoid, dom, Lambda(vars::Tuple, body)) =>
            _rule_group_sum(_egraph, dom, vars, body, senv, data_stage)
    end
end

const GROUPING_THEORY = make_grouping_theory()

###############################################################################
# Theory Assembler & E-Graph-Driven Standalone Entry Points

const DEFAULT_CODEGEN_THEORY_NAMES = (
    :scalar_algebra,
    :linear_ops,
    :reductions,
    :fubini,
    :separation,
    :contractions,
    :stabilization,
)

function assemble_codegen_theory(
    senv::StageEnv = StageEnv();
    theories = DEFAULT_CODEGEN_THEORY_NAMES,
    workload::Workload = Workload(),
    stabilize::Bool = (:stabilization in theories),
    group_covariates::Bool = (:grouping in theories),
    data_stage::Stage = STAGE_CONDITION,
)::Vector{RewriteRule}
    rules = RewriteRule[]
    :scalar_algebra in theories && append!(rules, SCALAR_ALGEBRA_THEORY)
    :linear_ops in theories && append!(rules, make_linear_op_theory(senv))
    :reductions in theories && append!(rules, REDUCTION_THEORY)
    :fubini in theories && append!(rules, FUBINI_THEORY)
    :separation in theories && append!(rules, make_separation_theory(senv; data_stage, stabilize = (stabilize && :stabilization in theories)))
    :contractions in theories && append!(rules, make_contraction_theory(senv; data_stage))
    (stabilize && :stabilization in theories) &&
        append!(rules, make_stabilization_theory(senv; workload, data_stage))
    group_covariates && append!(rules, make_grouping_theory(senv; data_stage))
    return rules
end

function _simplify_reduction_cost(n::VecExpr, @nospecialize(op), costs)::Float64
    v_isexpr(n) || return 1.0
    s = isempty(costs) ? 0.0 : sum(costs)
    if op === Reduction && length(costs) == 3
        # Loop body is weighted by trip factor 12 so invariant hoisting, additive fission,
        # constant/indicator/telescoping elimination, and AllTrue sign separation win cleanly!
        return 1.0 + costs[1] + costs[2] + 12.0 * costs[3]
    elseif op === Lambda && length(costs) == 2
        return 0.25 + costs[2]
    elseif op === _eval_all_mul_nonneg || op === _eval_all_mul_pos
        return 0.5 + 0.2 * s
    end
    return 1.0 + s
end

function desugar_linear_ops(raw_t, senv::StageEnv = StageEnv())
    t = fold_scalar_constants(beta_reduce(tosym(raw_t)))
    (t isa SymTerm && TI.isexpr(t)) || return t
    rules = RewriteRule[SCALAR_ALGEBRA_THEORY...; make_linear_op_theory(senv)...]
    g = EGraph{SymTerm}(t)
    saturate!(g, rules, SaturationParams(timeout = 8, eclasslimit = 1500, enodelimit = 6000, timer = false))
    Metatheory.rebuild!(g)
    ex = _extract_eclass_grounded(g, g.root; prefer_desugared = true)
    return ex === nothing ? t : fold_scalar_constants(beta_reduce(ex))
end

function _contraction_extract_cost(n::VecExpr, @nospecialize(op), costs)::Float64
    v_isexpr(n) || return 1.0
    s = isempty(costs) ? 0.0 : sum(costs)
    if op === gram_xtx || op === gram_xtz || op === gram_xty ||
       op === gram_yty || op === col_sums || op === _bilinear_form || op === dot
        return 0.5 + s
    elseif op === Tabulate || op === Reduction
        return 50.0 + 4.0 * s
    end
    return 1.0 + s
end

function _saturate_and_extract(
    raw_t,
    rules::Vector{RewriteRule},
    cost_fn;
    budget::SaturationParams = SaturationParams(timeout = 8, eclasslimit = 1500, enodelimit = 6000, timer = false),
)
    t = fold_scalar_constants(beta_reduce(tosym(raw_t)))
    (t isa SymTerm && TI.isexpr(t)) || return t
    g = EGraph{SymTerm}(t)
    saturate!(g, rules, budget)
    Metatheory.rebuild!(g)
    return fold_scalar_constants(beta_reduce(extract!(g, cost_fn)))
end

"""
    simplify_reductions(term; fission::Bool = true)

Simplify guarded finite-domain reductions via `Metatheory` v3 equality saturation over
[`SCALAR_ALGEBRA_THEORY`](@ref) and [`REDUCTION_THEORY`](@ref) (or
[`REDUCTION_COMPACT_THEORY`](@ref) when `fission = false`).
"""
function simplify_reductions(raw_t; fission::Bool = true)
    rules = fission ? RewriteRule[SCALAR_ALGEBRA_THEORY...; REDUCTION_THEORY...] :
                      RewriteRule[SCALAR_ALGEBRA_THEORY...; REDUCTION_COMPACT_THEORY...]
    return _saturate_and_extract(raw_t, rules, _simplify_reduction_cost)
end

"""
    desugar_linear_ops(term, senv::StageEnv = StageEnv())

Desugar `dot(u, v)`, `X * β`, `(f.(a, b))[i]`, and 1-based `Tabulate` indexing into
indexed `Sum` and `Tabulate` expressions via `Metatheory` v3 equality saturation over
[`make_linear_op_theory`](@ref).
"""
desugar_linear_ops

"""
    realize_contractions(term, senv::StageEnv = StageEnv())

Realize stage-1 `Tabulate`/`Sum` tensors as BLAS contractions (`gram_xtx`, `gram_xtz`,
`gram_xty`, `col_sums`, `gram_yty`) and stage-2 `Sum` contractions as `dot` /
`_bilinear_form` via `Metatheory` v3 equality saturation over [`make_contraction_theory`](@ref).
"""
function realize_contractions(raw_t, senv::StageEnv = StageEnv())
    rules = RewriteRule[SCALAR_ALGEBRA_THEORY...; make_contraction_theory(senv)...]
    return _saturate_and_extract(raw_t, rules, _contraction_extract_cost)
end
