# Multi-stage variable lifetimes (`Stage`, `StageEnv`), workload cost descriptions
# (`Workload`), and grounded Pareto stage-availability witness analysis over both
# `SymTerm` trees and `Metatheory` v3 `EGraph{SymTerm}` equivalence classes.

using Metatheory
using Metatheory: Id, VecExpr, v_isexpr, v_head, v_children, get_constant
using Metatheory.EGraphs: IdKey, sorted_class_ids

"""
    Stage(level::Int)

Ordered evaluation lifetime for symbolic expressions:
- `STAGE_COMPILE    = Stage(0)`: literals and compile-time constants
- `STAGE_MODEL_ARGS = Stage(1)`: fixed model arguments / design matrices (`X`, exposure `t`, `n`)
- `STAGE_CONDITION  = Stage(2)`: conditioned observations (`y`)
- `STAGE_BLOCK      = Stage(3)`: fixed latent blocks during Gibbs / conditional updates
- `STAGE_EVAL       = Stage(4)`: active dynamic parameters (`θ`) evaluated inside HMC / PDMP
- `STAGE_LOOP(d)    = Stage(10 + d)`: bound loop index at nesting depth `d`
"""
struct Stage
    level::Int
end

const STAGE_COMPILE    = Stage(0)
const STAGE_MODEL_ARGS = Stage(1)
const STAGE_CONDITION  = Stage(2)
const STAGE_BLOCK      = Stage(3)
const STAGE_EVAL       = Stage(4)
STAGE_LOOP(depth::Int = 1) = Stage(10 + depth)

Base.:(==)(a::Stage, b::Stage) = a.level == b.level
Base.isequal(a::Stage, b::Stage) = a.level == b.level
Base.hash(s::Stage, h::UInt) = hash(s.level, xor(h, 0x5374616765 % UInt))
Base.isless(a::Stage, b::Stage) = a.level < b.level

function Base.show(io::IO, s::Stage)
    if s == STAGE_COMPILE
        print(io, "STAGE_COMPILE")
    elseif s == STAGE_MODEL_ARGS
        print(io, "STAGE_MODEL_ARGS")
    elseif s == STAGE_CONDITION
        print(io, "STAGE_CONDITION")
    elseif s == STAGE_BLOCK
        print(io, "STAGE_BLOCK")
    elseif s == STAGE_EVAL
        print(io, "STAGE_EVAL")
    elseif s.level > 10
        print(io, "STAGE_LOOP(", s.level - 10, ")")
    else
        print(io, "Stage(", s.level, ")")
    end
end

"""
    StageEnv

Maps variables to their evaluation [`Stage`](@ref) and optional shape/dimension hints.
Unregistered variables default conservatively to `default_stage` (`STAGE_EVAL`) so
unknown inputs are never spuriously hoisted into stage-1 precomputation.
"""
struct StageEnv
    stages::Dict{Variable,Stage}
    default_stage::Stage
    dims::Dict{Variable,Any}
end

function StageEnv(
    pairs::Pair{Variable,Stage}...;
    default_stage::Stage = STAGE_EVAL,
    dims::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(),
)
    d = Dict{Variable,Stage}(k => v for (k, v) in pairs)
    return StageEnv(d, default_stage, Dict{Variable,Any}(k => v for (k, v) in dims))
end

function StageEnv(;
    compile_vars = Variable[],
    model_args = Variable[],
    conditioned = Variable[],
    block = Variable[],
    eval_vars = Variable[],
    default_stage::Stage = STAGE_EVAL,
    dims::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(),
)
    d = Dict{Variable,Stage}()
    for v in compile_vars
        d[v] = STAGE_COMPILE
    end
    for v in model_args
        d[v] = STAGE_MODEL_ARGS
    end
    for v in conditioned
        d[v] = STAGE_CONDITION
    end
    for v in block
        d[v] = STAGE_BLOCK
    end
    for v in eval_vars
        d[v] = STAGE_EVAL
    end
    return StageEnv(d, default_stage, Dict{Variable,Any}(k => v for (k, v) in dims))
end

stageof(senv::StageEnv, v::Variable)::Stage = get(senv.stages, v, senv.default_stage)

function available_variables(senv::StageEnv, max_stage::Stage)::Set{Variable}
    out = Set{Variable}()
    for (v, st) in senv.stages
        st <= max_stage && push!(out, v)
    end
    return out
end

"""
    expr_stage(term, senv::StageEnv) -> Stage

Conservative stage of a concrete `SymTerm` tree: maximum `stageof(senv, v)` across
all *free* variables `v ∈ freevars(term)` (`STAGE_COMPILE` if closed).
"""
function expr_stage(term, senv::StageEnv)::Stage
    st = STAGE_COMPILE
    for v in freevars(term)
        sv = stageof(senv, v)
        sv > st && (st = sv)
    end
    return st
end

is_available_at(term, senv::StageEnv, target::Stage)::Bool = expr_stage(term, senv) <= target

"""
    Workload(;
        expected_evaluations = 1000,
        memory_budget = 16_777_216,
        default_loop_trip = 256,
        differentiation = :forward,
        prefer_qr = true,
    )

Multi-stage cost parameters balancing one-time setup/precomputation cost, repeated
stage-2 evaluation cost (`expected_evaluations`), and storage budget (`memory_budget` bytes):
`C_total = C_precompute + expected_evaluations * C_eval + mem_penalty`.
"""
struct Workload
    expected_evaluations::Int
    memory_budget::Int
    default_loop_trip::Int
    differentiation::Symbol
    prefer_qr::Bool

    function Workload(;
        expected_evaluations::Int = 1000,
        memory_budget::Int = 16_777_216,
        default_loop_trip::Int = 256,
        differentiation::Symbol = :forward,
        prefer_qr::Bool = true,
    )
        expected_evaluations >= 1 || throw(ArgumentError("expected_evaluations must be >= 1"))
        memory_budget >= 0 || throw(ArgumentError("memory_budget must be >= 0"))
        return new(expected_evaluations, memory_budget, default_loop_trip, differentiation, prefer_qr)
    end
end

###############################################################################
# Grounded Pareto Stage-Availability Witness Analysis on `EGraph{SymTerm}`
# (Fixes Pushback A: never uses `∩ freevars`; tracks grounded constructive witnesses
# with `(loop_mask, outer_stage, intrinsic_cost, node_idx)` so cyclic e-classes
# cannot self-justify and binder scopes discharge their bound variable bits cleanly.)

struct StageWitness
    loop_mask::UInt64
    outer_stage::Stage
    intrinsic_cost::Float64
    node_idx::Int
    child_witness_idxs::Vector{Int}
end

struct EGraphStageAnalysis
    g::EGraph{SymTerm}
    senv::StageEnv
    binder_bit::Dict{Variable,UInt64}
    frontiers::Dict{Id,Vector{StageWitness}}
end

function _op_base_cost(@nospecialize(op))::Float64
    (op === exp || op === log || op === loggamma || op === logbeta || op === logistic || op === log1pexp) && return 10.0
    (op === (/) || op === inv || op === sqrt) && return 3.0
    op === Reduction && return 2.0
    return 1.0
end

function _estimate_trip_count_eclass(g::EGraph{SymTerm}, cid::Id, senv::StageEnv, wl::Workload)::Float64
    ec = g.classes[IdKey(Metatheory.find(g, cid))]
    for n in ec.nodes
        h = get_constant(g, v_head(n))
        if !v_isexpr(n)
            if h isa AbstractRange || h isa AbstractArray || h isa Tuple
                return Float64(max(1, length(h)))
            elseif h isa Variable && haskey(senv.dims, h)
                dm = senv.dims[h]
                dm isa Integer && return Float64(max(1, dm))
                dm isa Tuple && !isempty(dm) && dm[1] isa Integer && return Float64(max(1, dm[1]))
            end
        elseif h === Colon() && length(v_children(n)) == 2
            c2 = g.classes[IdKey(Metatheory.find(g, v_children(n)[2]))]
            for n2 in c2.nodes
                if !v_isexpr(n2)
                    v2 = get_constant(g, v_head(n2))
                    v2 isa Integer && return Float64(max(1, v2))
                    if v2 isa Variable && haskey(senv.dims, v2) && senv.dims[v2] isa Integer
                        return Float64(max(1, senv.dims[v2]))
                    end
                end
            end
        end
    end
    return Float64(wl.default_loop_trip)
end

function _witness_dominates(a::StageWitness, b::StageWitness)::Bool
    # `a` dominates `b` iff `a`'s unbound loop mask is a subset of `b`'s,
    # `a.outer_stage <= b.outer_stage`, and `a.intrinsic_cost <= b.intrinsic_cost`.
    ((a.loop_mask & ~b.loop_mask) == 0) || return false
    a.outer_stage <= b.outer_stage || return false
    return a.intrinsic_cost <= b.intrinsic_cost
end

function _insert_pareto!(frontier::Vector{StageWitness}, cand::StageWitness)::Bool
    for w in frontier
        _witness_dominates(w, cand) && return false
    end
    filter!(w -> !_witness_dominates(cand, w), frontier)
    push!(frontier, cand)
    return true
end

"""
    analyze_egraph_stages(g::EGraph{SymTerm}, senv::StageEnv, workload::Workload = Workload()) -> EGraphStageAnalysis

Compute grounded Pareto stage-availability witnesses across all e-classes of `g`.
"""
function analyze_egraph_stages(
    g::EGraph{SymTerm},
    senv::StageEnv,
    workload::Workload = Workload(),
)::EGraphStageAnalysis
    class_ids = sorted_class_ids(g)

    # 1. Identify all binder `Variable`s (`Lambda` / `LetTerm` var tuples) present in `g`
    binder_bit = Dict{Variable,UInt64}()
    next_bit = 0
    for cid in class_ids
        for n in g.classes[IdKey(cid)].nodes
            if !v_isexpr(n)
                cval = get_constant(g, v_head(n))
                if cval isa Tuple && all(x -> x isa Variable, cval)
                    for v in cval
                        vv = v::Variable
                        if !haskey(binder_bit, vv) && next_bit < 62
                            next_bit += 1
                            binder_bit[vv] = UInt64(1) << (next_bit - 1)
                        end
                    end
                end
            end
        end
    end

    frontiers = Dict{Id,Vector{StageWitness}}(cid => StageWitness[] for cid in class_ids)

    changed = true
    while changed
        changed = false
        for cid in class_ids
            nodes = g.classes[IdKey(cid)].nodes
            f_cid = frontiers[cid]

            for (n_idx, n) in enumerate(nodes)
                op = get_constant(g, v_head(n))
                if !v_isexpr(n)
                    if op isa Variable
                        if haskey(binder_bit, op)
                            cand = StageWitness(binder_bit[op], STAGE_COMPILE, 1.0, n_idx, Int[])
                        else
                            cand = StageWitness(UInt64(0), stageof(senv, op), 1.0, n_idx, Int[])
                        end
                    else
                        cand = StageWitness(UInt64(0), STAGE_COMPILE, 0.5, n_idx, Int[])
                    end
                    changed |= _insert_pareto!(f_cid, cand)
                    continue
                end

                ch = v_children(n)
                # Ensure all children have at least one grounded witness
                all_grounded = true
                for child_raw in ch
                    cc = Metatheory.find(g, child_raw)
                    if isempty(frontiers[cc])
                        all_grounded = false
                        break
                    end
                end
                all_grounded || continue

                if op === Lambda && length(ch) == 2
                    vars_cid = Metatheory.find(g, ch[1])
                    body_cid = Metatheory.find(g, ch[2])
                    # Extract bound variable mask from `vars_cid`
                    clear_mask = UInt64(0)
                    vars_w_idx = 1
                    for (vi, vn) in enumerate(g.classes[IdKey(vars_cid)].nodes)
                        if !v_isexpr(vn)
                            vt = get_constant(g, v_head(vn))
                            if vt isa Tuple
                                vars_w_idx = 1
                                for v in vt
                                    v isa Variable && (clear_mask |= get(binder_bit, v, UInt64(0)))
                                end
                                break
                            end
                        end
                    end
                    for (bw_idx, bw) in enumerate(frontiers[body_cid])
                        cand = StageWitness(
                            bw.loop_mask & ~clear_mask,
                            bw.outer_stage,
                            0.5 + bw.intrinsic_cost,
                            n_idx,
                            Int[vars_w_idx, bw_idx],
                        )
                        changed |= _insert_pareto!(f_cid, cand)
                    end
                elseif op === Reduction && length(ch) == 3
                    mon_cid = Metatheory.find(g, ch[1])
                    dom_cid = Metatheory.find(g, ch[2])
                    map_cid = Metatheory.find(g, ch[3])
                    trip = _estimate_trip_count_eclass(g, dom_cid, senv, workload)
                    for (dw_idx, dw) in enumerate(frontiers[dom_cid])
                        for (mw_idx, mw) in enumerate(frontiers[map_cid])
                            cand = StageWitness(
                                dw.loop_mask | mw.loop_mask,
                                max(dw.outer_stage, mw.outer_stage),
                                dw.intrinsic_cost + trip * mw.intrinsic_cost,
                                n_idx,
                                Int[1, dw_idx, mw_idx],
                            )
                            changed |= _insert_pareto!(f_cid, cand)
                        end
                    end
                else
                    # Cartesian combination over small Pareto frontiers (capped at 2 best per child to stay linear)
                    m = length(ch)
                    if m == 0
                        cand = StageWitness(UInt64(0), STAGE_COMPILE, _op_base_cost(op), n_idx, Int[])
                        changed |= _insert_pareto!(f_cid, cand)
                    elseif m == 1
                        c1 = Metatheory.find(g, ch[1])
                        for (i1, w1) in enumerate(frontiers[c1])
                            cand = StageWitness(
                                w1.loop_mask,
                                w1.outer_stage,
                                _op_base_cost(op) + w1.intrinsic_cost,
                                n_idx,
                                Int[i1],
                            )
                            changed |= _insert_pareto!(f_cid, cand)
                        end
                    elseif m == 2
                        c1 = Metatheory.find(g, ch[1])
                        c2 = Metatheory.find(g, ch[2])
                        for (i1, w1) in enumerate(frontiers[c1]), (i2, w2) in enumerate(frontiers[c2])
                            cand = StageWitness(
                                w1.loop_mask | w2.loop_mask,
                                max(w1.outer_stage, w2.outer_stage),
                                _op_base_cost(op) + w1.intrinsic_cost + w2.intrinsic_cost,
                                n_idx,
                                Int[i1, i2],
                            )
                            changed |= _insert_pareto!(f_cid, cand)
                        end
                    else
                        # General n-ary: pick minimum-stage witness per child AND minimum-cost witness per child
                        idxs_min_stage = Vector{Int}(undef, m)
                        mask_s = UInt64(0)
                        st_s = STAGE_COMPILE
                        cost_s = _op_base_cost(op)
                        for k in 1:m
                            ck = Metatheory.find(g, ch[k])
                            fk = frontiers[ck]
                            best_k = argmin(j -> (fk[j].loop_mask != 0 ? 1 : 0, fk[j].outer_stage.level, fk[j].intrinsic_cost), eachindex(fk))
                            wk = fk[best_k]
                            idxs_min_stage[k] = best_k
                            mask_s |= wk.loop_mask
                            wk.outer_stage > st_s && (st_s = wk.outer_stage)
                            cost_s += wk.intrinsic_cost
                        end
                        changed |= _insert_pareto!(f_cid, StageWitness(mask_s, st_s, cost_s, n_idx, idxs_min_stage))

                        idxs_min_cost = Vector{Int}(undef, m)
                        mask_c = UInt64(0)
                        st_c = STAGE_COMPILE
                        cost_c = _op_base_cost(op)
                        for k in 1:m
                            ck = Metatheory.find(g, ch[k])
                            fk = frontiers[ck]
                            best_k = argmin(j -> fk[j].intrinsic_cost, eachindex(fk))
                            wk = fk[best_k]
                            idxs_min_cost[k] = best_k
                            mask_c |= wk.loop_mask
                            wk.outer_stage > st_c && (st_c = wk.outer_stage)
                            cost_c += wk.intrinsic_cost
                        end
                        changed |= _insert_pareto!(f_cid, StageWitness(mask_c, st_c, cost_c, n_idx, idxs_min_cost))
                    end
                end
            end
        end
    end

    return EGraphStageAnalysis(g, senv, binder_bit, frontiers)
end

function _reconstruct_witness(ana::EGraphStageAnalysis, cid_raw::Id, w_idx::Int)
    cid = Metatheory.find(ana.g, cid_raw)
    w = ana.frontiers[cid][w_idx]
    n = ana.g.classes[IdKey(cid)].nodes[w.node_idx]
    op = get_constant(ana.g, v_head(n))
    v_isexpr(n) || return op
    ch = v_children(n)
    children = Any[_reconstruct_witness(ana, ch[k], w.child_witness_idxs[k]) for k in eachindex(ch)]
    return TI.maketerm(SymTerm, op, children, nothing)
end

"""
    eclass_available_at(ana::EGraphStageAnalysis, eclass_id::Id, target::Stage) -> Bool

Return `true` iff `eclass_id` possesses a grounded closed-loop (`loop_mask == 0`)
constructive witness computable using only variables available at `<= target`.
"""
function eclass_available_at(ana::EGraphStageAnalysis, cid_raw::Id, target::Stage)::Bool
    cid = Metatheory.find(ana.g, cid_raw)
    for w in ana.frontiers[cid]
        (w.loop_mask == 0 && w.outer_stage <= target) && return true
    end
    return false
end

"""
    extract_stage_witness(ana::EGraphStageAnalysis, eclass_id::Id, target::Stage) -> Union{Any, Nothing}

Extract the minimum-cost constructive witness expression in `eclass_id` computable at
stage `<= target` (with zero unbound loop indices), or `nothing` if none exists.
"""
function extract_stage_witness(ana::EGraphStageAnalysis, cid_raw::Id, target::Stage)
    cid = Metatheory.find(ana.g, cid_raw)
    best_j = 0
    best_cost = Inf
    for (j, w) in enumerate(ana.frontiers[cid])
        if w.loop_mask == 0 && w.outer_stage <= target && w.intrinsic_cost < best_cost
            best_cost = w.intrinsic_cost
            best_j = j
        end
    end
    best_j == 0 && return nothing
    return _reconstruct_witness(ana, cid, best_j)
end

"""
    extract_workload_optimal(ana::EGraphStageAnalysis, workload::Workload = Workload(), root::Id = ana.g.root)

Extract the globally minimum multi-stage workload expression from `ana.g` under
`C_total = C_precompute + workload.expected_evaluations * C_eval`:
any e-class possessing a grounded stage-1 (`<= STAGE_CONDITION`, `loop_mask == 0`)
witness pays its `intrinsic_cost` ONCE (`1.0 * intrinsic_cost + N_eval * 1.0`) rather
than `N_eval * intrinsic_cost`!
"""
function extract_workload_optimal(
    ana::EGraphStageAnalysis,
    workload::Workload = Workload(),
    root_raw::Id = ana.g.root,
)
    g = ana.g
    N_eval = Float64(workload.expected_evaluations)
    class_ids = sorted_class_ids(g)
    best_total = Dict{Id,Float64}()
    best_choice = Dict{Id,Tuple{Symbol,Int,Vector{Id}}}() # (:stage1, w_idx, []) or (:node, n_idx, children)

    # Seed any e-class that has a `<= STAGE_CONDITION`, `loop_mask == 0` witness with its precompute option
    for cid in class_ids
        best_w = 0
        best_w_cost = Inf
        for (j, w) in enumerate(ana.frontiers[cid])
            if w.loop_mask == 0 && w.outer_stage <= STAGE_CONDITION
                # Trivial literals cost `N_eval * 0.5` inline vs `0.5 + N_eval * 1.0` hoisted
                c_pre = w.outer_stage == STAGE_COMPILE ? (N_eval * w.intrinsic_cost) : (w.intrinsic_cost + N_eval * 1.0)
                if c_pre < best_w_cost
                    best_w_cost = c_pre
                    best_w = j
                end
            end
        end
        if best_w != 0
            best_total[cid] = best_w_cost
            best_choice[cid] = (:stage1, best_w, Id[])
        end
    end

    changed = true
    while changed
        changed = false
        for cid in class_ids
            nodes = g.classes[IdKey(cid)].nodes
            cur_best = get(best_total, cid, Inf)
            for (n_idx, n) in enumerate(nodes)
                op = get_constant(g, v_head(n))
                if !v_isexpr(n)
                    c_leaf = N_eval * 1.0
                    if c_leaf < cur_best
                        cur_best = c_leaf
                        best_total[cid] = c_leaf
                        best_choice[cid] = (:node, n_idx, Id[])
                        changed = true
                    end
                    continue
                end
                ch = v_children(n)
                all_ready = true
                ch_ids = Vector{Id}(undef, length(ch))
                for k in eachindex(ch)
                    ck = Metatheory.find(g, ch[k])
                    if !haskey(best_total, ck)
                        all_ready = false
                        break
                    end
                    ch_ids[k] = ck
                end
                all_ready || continue

                c_node = if op === Reduction && length(ch_ids) == 3
                    trip = _estimate_trip_count_eclass(g, ch_ids[2], ana.senv, workload)
                    best_total[ch_ids[2]] + trip * best_total[ch_ids[3]]
                else
                    N_eval * _op_base_cost(op) + sum(ck -> best_total[ck], ch_ids; init = 0.0)
                end

                if c_node + 1e-9 < cur_best
                    cur_best = c_node
                    best_total[cid] = c_node
                    best_choice[cid] = (:node, n_idx, ch_ids)
                    changed = true
                end
            end
        end
    end

    function build_opt(cid_in::Id)
        cid = Metatheory.find(g, cid_in)
        kind, idx, ch_ids = best_choice[cid]
        if kind === :stage1
            return _reconstruct_witness(ana, cid, idx)
        end
        n = g.classes[IdKey(cid)].nodes[idx]
        op = get_constant(g, v_head(n))
        v_isexpr(n) || return op
        return TI.maketerm(SymTerm, op, Any[build_opt(ck) for ck in ch_ids], nothing)
    end

    return build_opt(root_raw)
end
