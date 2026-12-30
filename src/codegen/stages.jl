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
        memory_budget = 268_435_456,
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
        memory_budget::Int = 268_435_456,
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
    (op === exp || op === log || op === log1p || op === expm1 ||
     op === loggamma || op === logbeta || op === logistic || op === log1pexp ||
     op === logaddexp || op === xlogy || op === xlog1py) && return 10.0
    (op === (/) || op === inv || op === sqrt) && return 3.0
    op === Reduction && return 2.0
    return 1.0
end

function _estimate_scalar_int_eclass(g::EGraph{SymTerm}, cid::Id, senv::StageEnv, default_val::Float64)::Float64
    ec = g.classes[IdKey(Metatheory.find(g, cid))]
    for n in ec.nodes
        h = get_constant(g, v_head(n))
        if !v_isexpr(n)
            h isa Integer && return Float64(max(1, h))
            if h isa Variable && haskey(senv.dims, h) && senv.dims[h] isa Integer
                return Float64(max(1, senv.dims[h]))
            end
        elseif h === Base.size && length(v_children(n)) == 2
            arr_c = g.classes[IdKey(Metatheory.find(g, v_children(n)[1]))]
            dim_c = g.classes[IdKey(Metatheory.find(g, v_children(n)[2]))]
            dim_int = 0
            for nd in dim_c.nodes
                if !v_isexpr(nd)
                    vd = get_constant(g, v_head(nd))
                    if vd isa Integer
                        dim_int = Int(vd)
                        break
                    end
                end
            end
            if dim_int > 0
                for na in arr_c.nodes
                    if !v_isexpr(na)
                        va = get_constant(g, v_head(na))
                        va isa AbstractArray && return Float64(max(1, size(va, dim_int)))
                        if va isa Variable && haskey(senv.dims, va)
                            dm = senv.dims[va]
                            if dm isa Tuple && dim_int <= length(dm) && dm[dim_int] isa Integer
                                return Float64(max(1, dm[dim_int]))
                            end
                        end
                    end
                end
                dim_int == 2 && return 8.0
            end
        elseif h === Base.length && length(v_children(n)) == 1
            arr_c = g.classes[IdKey(Metatheory.find(g, v_children(n)[1]))]
            for na in arr_c.nodes
                if !v_isexpr(na)
                    va = get_constant(g, v_head(na))
                    (va isa AbstractArray || va isa AbstractRange || va isa Tuple) &&
                        return Float64(max(1, length(va)))
                    if va isa Variable
                        if haskey(senv.dims, va)
                            dm = senv.dims[va]
                            dm isa Integer && return Float64(max(1, dm))
                            (dm isa Tuple && !isempty(dm) && dm[1] isa Integer) && return Float64(max(1, dm[1]))
                        elseif stageof(senv, va) > STAGE_CONDITION
                            return 8.0
                        end
                    end
                end
            end
        end
    end
    return default_val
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
            return _estimate_scalar_int_eclass(g, v_children(n)[2], senv, Float64(wl.default_loop_trip))
        elseif h === Base.eachindex && length(v_children(n)) == 1
            return _estimate_vec_len_eclass(g, v_children(n)[1], senv, wl, Float64(wl.default_loop_trip))
        elseif h === Base.axes && length(v_children(n)) == 2
            d_int = Int(round(_estimate_scalar_int_eclass(g, v_children(n)[2], senv, 1.0)))
            n1, n2 = _estimate_mat_dims_eclass(g, v_children(n)[1], senv, wl)
            return d_int == 2 ? n2 : n1
        end
    end
    return Float64(wl.default_loop_trip)
end

# Loop length used to price a `Reduction`. `senv.dims` describes the first data a plan is
# compiled for, but the plan may be rebound to data of any size, so a hint can raise the
# estimate and never lower it. Literal domains such as `1:3` keep their exact length.
function _loop_trip_count(g::EGraph{SymTerm}, cid::Id, senv::StageEnv, unhinted::StageEnv, wl::Workload)::Float64
    return max(_estimate_trip_count_eclass(g, cid, senv, wl), _estimate_trip_count_eclass(g, cid, unhinted, wl))
end

_without_size_hints(senv::StageEnv) = StageEnv(senv.stages, senv.default_stage, Dict{Variable,Any}())

function _estimate_mat_dims_eclass(
    g::EGraph{SymTerm},
    cid::Id,
    senv::StageEnv,
    wl::Workload,
)::Tuple{Float64,Float64}
    ec = g.classes[IdKey(Metatheory.find(g, cid))]
    for n in ec.nodes
        h = get_constant(g, v_head(n))
        if !v_isexpr(n)
            h isa AbstractMatrix && return (Float64(max(1, size(h, 1))), Float64(max(1, size(h, 2))))
            if h isa Variable && haskey(senv.dims, h)
                dm = senv.dims[h]
                if dm isa Tuple && length(dm) == 2 && dm[1] isa Integer && dm[2] isa Integer
                    return (Float64(max(1, dm[1])), Float64(max(1, dm[2])))
                end
            end
        elseif h === Tabulate && length(v_children(n)) == 3
            ch = v_children(n)
            return (
                _estimate_trip_count_eclass(g, ch[1], senv, wl),
                _estimate_trip_count_eclass(g, ch[2], senv, wl),
            )
        elseif h === gram_xtx && length(v_children(n)) == 1
            _, p = _estimate_mat_dims_eclass(g, v_children(n)[1], senv, wl)
            return (p, p)
        elseif h === gram_xtz && length(v_children(n)) == 2
            _, p1 = _estimate_mat_dims_eclass(g, v_children(n)[1], senv, wl)
            _, p2 = _estimate_mat_dims_eclass(g, v_children(n)[2], senv, wl)
            return (p1, p2)
        end
    end
    return (Float64(wl.default_loop_trip), 8.0)
end

function _estimate_vec_len_eclass(
    g::EGraph{SymTerm},
    cid::Id,
    senv::StageEnv,
    wl::Workload,
    fallback::Float64 = 8.0,
)::Float64
    ec = g.classes[IdKey(Metatheory.find(g, cid))]
    for n in ec.nodes
        h = get_constant(g, v_head(n))
        if !v_isexpr(n)
            h isa AbstractVector && return Float64(max(1, length(h)))
            if h isa Variable && haskey(senv.dims, h)
                dm = senv.dims[h]
                dm isa Integer && return Float64(max(1, dm))
                (dm isa Tuple{Int}) && return Float64(max(1, dm[1]))
            end
        elseif h === Tabulate && length(v_children(n)) == 2
            return _estimate_trip_count_eclass(g, v_children(n)[1], senv, wl)
        elseif (h === gram_xty || h === col_sums) && !isempty(v_children(n))
            _, p = _estimate_mat_dims_eclass(g, v_children(n)[1], senv, wl)
            return p
        elseif h === Base.view && length(v_children(n)) == 3
            _, p = _estimate_mat_dims_eclass(g, v_children(n)[1], senv, wl)
            return p
        elseif h === GetIndex && length(v_children(n)) == 3
            _, p = _estimate_mat_dims_eclass(g, v_children(n)[1], senv, wl)
            return p
        end
    end
    return fallback
end

function _estimate_qr_dims_eclass(
    g::EGraph{SymTerm},
    design_cid::Id,
    senv::StageEnv,
    wl::Workload,
)::Tuple{Float64,Float64}
    ec = g.classes[IdKey(Metatheory.find(g, design_cid))]
    for n in ec.nodes
        if v_isexpr(n) && get_constant(g, v_head(n)) === l2_qr_design
            ch = v_children(n)
            if length(ch) >= 4
                n_est = _estimate_scalar_int_eclass(g, ch[1], senv, Float64(wl.default_loop_trip))
                p_tot = 0.0
                for b_idx in 4:length(ch)
                    bc = g.classes[IdKey(Metatheory.find(g, ch[b_idx]))]
                    is_mat = false
                    p_b = 1.0
                    for bn in bc.nodes
                        bh = get_constant(g, v_head(bn))
                        if !v_isexpr(bn)
                            if bh isa AbstractMatrix
                                is_mat = true
                                p_b = Float64(max(1, size(bh, 2)))
                                break
                            elseif bh isa Variable && haskey(senv.dims, bh) && senv.dims[bh] isa Tuple{Int,Int}
                                is_mat = true
                                p_b = Float64(max(1, senv.dims[bh][2]))
                                break
                            end
                        elseif bh === Tabulate && length(v_children(bn)) == 3
                            is_mat = true
                            p_b = _estimate_trip_count_eclass(g, v_children(bn)[2], senv, wl)
                            break
                        end
                    end
                    # Untyped matrix variable fallback when not explicitly 1D vector
                    if !is_mat
                        for bn in bc.nodes
                            if !v_isexpr(bn)
                                bh = get_constant(g, v_head(bn))
                                if bh isa Variable && !haskey(senv.dims, bh)
                                    p_b = 8.0
                                end
                            end
                        end
                    end
                    p_tot += p_b
                end
                return (n_est, max(1.0, p_tot))
            end
        end
    end
    return (Float64(wl.default_loop_trip), 8.0)
end

function _estimate_groupbuild_trip(
    g::EGraph{SymTerm},
    gb_cid::Id,
    senv::StageEnv,
    wl::Workload,
)::Float64
    ec = g.classes[IdKey(Metatheory.find(g, gb_cid))]
    for n in ec.nodes
        if v_isexpr(n) && get_constant(g, v_head(n)) === GroupBuild && length(v_children(n)) == 2
            orig = _estimate_trip_count_eclass(g, v_children(n)[1], senv, wl)
            return min(orig, max(4.0, sqrt(orig)))
        end
    end
    return max(4.0, sqrt(Float64(wl.default_loop_trip)))
end

function _special_op_cost_and_mem(
    @nospecialize(op),
    ch::AbstractVector{Id},
    g::EGraph{SymTerm},
    senv::StageEnv,
    wl::Workload,
)::Union{Tuple{Float64,Float64},Nothing}
    if op === dot && length(ch) == 2
        p1 = _estimate_vec_len_eclass(g, ch[1], senv, wl, 0.0)
        p2 = _estimate_vec_len_eclass(g, ch[2], senv, wl, 0.0)
        p_est = p1 > 0 ? p1 : (p2 > 0 ? p2 : 8.0)
        return (1.0 * p_est, 0.0)
    elseif op === _bilinear_form && length(ch) == 3
        p1, p2 = _estimate_mat_dims_eclass(g, ch[2], senv, wl)
        return (1.5 * p1 * p2, 0.0)
    elseif op === gram_xtx && length(ch) == 1
        n_est, p_est = _estimate_mat_dims_eclass(g, ch[1], senv, wl)
        return (2.0 * n_est * p_est * p_est, 8.0 * p_est * p_est)
    elseif op === gram_xtz && length(ch) == 2
        n_est, p1 = _estimate_mat_dims_eclass(g, ch[1], senv, wl)
        _, p2 = _estimate_mat_dims_eclass(g, ch[2], senv, wl)
        return (2.0 * n_est * p1 * p2, 8.0 * p1 * p2)
    elseif op === gram_xty && length(ch) == 2
        n_est, p_est = _estimate_mat_dims_eclass(g, ch[1], senv, wl)
        return (2.0 * n_est * p_est, 8.0 * p_est)
    elseif op === col_sums && length(ch) == 1
        n_est, p_est = _estimate_mat_dims_eclass(g, ch[1], senv, wl)
        return (1.0 * n_est * p_est, 8.0 * p_est)
    elseif op === gram_yty && length(ch) == 1
        n_est = _estimate_vec_len_eclass(g, ch[1], senv, wl, Float64(wl.default_loop_trip))
        return (2.0 * n_est, 8.0)
    elseif op === l2_qr_design && length(ch) >= 4
        # Compute `(n_est, p_tot)` directly from children `ch`
        n_est = _estimate_scalar_int_eclass(g, ch[1], senv, Float64(wl.default_loop_trip))
        p_tot = 0.0
        for b_idx in 4:length(ch)
            bc = g.classes[IdKey(Metatheory.find(g, ch[b_idx]))]
            p_b = 1.0
            for bn in bc.nodes
                bh = get_constant(g, v_head(bn))
                if !v_isexpr(bn)
                    if bh isa AbstractMatrix
                        p_b = Float64(max(1, size(bh, 2)))
                        break
                    elseif bh isa Variable
                        if haskey(senv.dims, bh) && senv.dims[bh] isa Tuple{Int,Int}
                            p_b = Float64(max(1, senv.dims[bh][2]))
                            break
                        elseif !haskey(senv.dims, bh)
                            p_b = 8.0
                        end
                    end
                elseif bh === Tabulate && length(v_children(bn)) == 3
                    p_b = _estimate_trip_count_eclass(g, v_children(bn)[2], senv, wl)
                    break
                end
            end
            p_tot += p_b
        end
        p_tot = max(1.0, p_tot)
        mem = 8.0 * (p_tot * p_tot + n_est * min(n_est, p_tot))
        return (2.0 * n_est * p_tot * p_tot, mem)
    elseif op === l2_qr_project && length(ch) == 2
        n_est, p_tot = _estimate_qr_dims_eclass(g, ch[1], senv, wl)
        return (2.0 * n_est * p_tot, 8.0 * (p_tot + 4.0))
    elseif op === l2_qr_eval_ssq && length(ch) >= 4
        # `ch[1]` is `l2_qr_project(design, u)` -> find `design` e-class for `P_est`
        p_tot = 8.0
        proj_ec = g.classes[IdKey(Metatheory.find(g, ch[1]))]
        for pn in proj_ec.nodes
            if v_isexpr(pn) && get_constant(g, v_head(pn)) === l2_qr_project && length(v_children(pn)) == 2
                _, p_tot = _estimate_qr_dims_eclass(g, v_children(pn)[1], senv, wl)
                break
            end
        end
        pen = wl.prefer_qr ? 0.0 : 1.0e9
        return (pen + 0.75 * p_tot * p_tot + 2.0, 0.0)
    elseif op === Base.Broadcast.materialize && length(ch) == 1
        n_est = _estimate_vec_len_eclass(g, ch[1], senv, wl, Float64(wl.default_loop_trip))
        return (2.0 * n_est, 8.0 * n_est)
    elseif op === (*) && length(ch) == 2
        # Check if `ch[1]` is a 2D matrix e-class (allocating `n`-element `A * b` vector)
        c1_ec = g.classes[IdKey(Metatheory.find(g, ch[1]))]
        for n1 in c1_ec.nodes
            h1 = get_constant(g, v_head(n1))
            if (!v_isexpr(n1) && (h1 isa AbstractMatrix || (h1 isa Variable && get(senv.dims, h1, nothing) isa Tuple{Int,Int}))) ||
               (v_isexpr(n1) && h1 === Tabulate && length(v_children(n1)) == 3)
                n_est, p_est = _estimate_mat_dims_eclass(g, ch[1], senv, wl)
                return (2.0 * n_est * p_est, 8.0 * n_est)
            end
        end
    end
    return nothing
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
    unhinted = _without_size_hints(senv)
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
                elseif op === Tabulate && length(ch) >= 2
                    map_cid = Metatheory.find(g, ch[end])
                    ndoms = length(ch) - 1
                    trip_prod = 1.0
                    dom_cost = 0.0
                    dom_mask = UInt64(0)
                    dom_st = STAGE_COMPILE
                    dom_w_idxs = Vector{Int}(undef, ndoms)
                    for d_i in 1:ndoms
                        dc = Metatheory.find(g, ch[d_i])
                        trip_prod *= _estimate_trip_count_eclass(g, dc, senv, workload)
                        fd = frontiers[dc]
                        best_d = argmin(j -> (fd[j].loop_mask != 0 ? 1 : 0, fd[j].outer_stage.level, fd[j].intrinsic_cost), eachindex(fd))
                        wd = fd[best_d]
                        dom_w_idxs[d_i] = best_d
                        dom_mask |= wd.loop_mask
                        wd.outer_stage > dom_st && (dom_st = wd.outer_stage)
                        dom_cost += wd.intrinsic_cost
                    end
                    mem_est = 8.0 * trip_prod
                    if mem_est <= Float64(workload.memory_budget)
                        for (mw_idx, mw) in enumerate(frontiers[map_cid])
                            cand = StageWitness(
                                dom_mask | mw.loop_mask,
                                max(dom_st, mw.outer_stage),
                                dom_cost + trip_prod * mw.intrinsic_cost,
                                n_idx,
                                Int[dom_w_idxs..., mw_idx],
                            )
                            changed |= _insert_pareto!(f_cid, cand)
                        end
                    end
                elseif op === Reduction && length(ch) == 3
                    mon_cid = Metatheory.find(g, ch[1])
                    dom_cid = Metatheory.find(g, ch[2])
                    map_cid = Metatheory.find(g, ch[3])
                    trip = _loop_trip_count(g, dom_cid, senv, unhinted, workload)
                    mon_factor = 1.0
                    for mn in g.classes[IdKey(mon_cid)].nodes
                        if !v_isexpr(mn) && get_constant(g, v_head(mn)) isa Union{WelfordMonoid,WelfordCovMonoid,SumLogMonoid}
                            mon_factor = 0.4
                            break
                        end
                    end
                    for (dw_idx, dw) in enumerate(frontiers[dom_cid])
                        for (mw_idx, mw) in enumerate(frontiers[map_cid])
                            cand = StageWitness(
                                dw.loop_mask | mw.loop_mask,
                                max(dw.outer_stage, mw.outer_stage),
                                dw.intrinsic_cost + mon_factor * trip * mw.intrinsic_cost,
                                n_idx,
                                Int[1, dw_idx, mw_idx],
                            )
                            changed |= _insert_pareto!(f_cid, cand)
                        end
                    end
                elseif op === GroupedSum && length(ch) == 2
                    tbl_cid = Metatheory.find(g, ch[1])
                    kk_cid = Metatheory.find(g, ch[2])
                    m_trip = _estimate_groupbuild_trip(g, tbl_cid, senv, workload)
                    for (tw_idx, tw) in enumerate(frontiers[tbl_cid])
                        for (kw_idx, kw) in enumerate(frontiers[kk_cid])
                            cand = StageWitness(
                                tw.loop_mask | kw.loop_mask,
                                max(tw.outer_stage, kw.outer_stage),
                                tw.intrinsic_cost + m_trip * kw.intrinsic_cost,
                                n_idx,
                                Int[tw_idx, kw_idx],
                            )
                            changed |= _insert_pareto!(f_cid, cand)
                        end
                    end
                else
                    # Check specialized BLAS / QR / dot flop & memory-budget model first
                    spec = _special_op_cost_and_mem(op, ch, g, senv, workload)
                    if spec !== nothing && spec[2] > Float64(workload.memory_budget)
                        continue
                    end
                    op_c = spec === nothing ? _op_base_cost(op) : spec[1]
                    # Cartesian combination over small Pareto frontiers (capped at 2 best per child to stay linear)
                    m = length(ch)
                    if m == 0
                        cand = StageWitness(UInt64(0), STAGE_COMPILE, op_c, n_idx, Int[])
                        changed |= _insert_pareto!(f_cid, cand)
                    elseif m == 1
                        c1 = Metatheory.find(g, ch[1])
                        for (i1, w1) in enumerate(frontiers[c1])
                            cand = StageWitness(
                                w1.loop_mask,
                                w1.outer_stage,
                                op_c + w1.intrinsic_cost,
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
                                op_c + w1.intrinsic_cost + w2.intrinsic_cost,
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
                        cost_s = op_c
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
                        cost_c = op_c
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
    unhinted = _without_size_hints(ana.senv)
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
                    trip = _loop_trip_count(g, ch_ids[2], ana.senv, unhinted, workload)
                    best_total[ch_ids[2]] + trip * best_total[ch_ids[3]]
                elseif op === GroupedSum && length(ch_ids) == 2
                    m_trip = _estimate_groupbuild_trip(g, ch_ids[1], ana.senv, workload)
                    best_total[ch_ids[1]] + m_trip * best_total[ch_ids[2]]
                elseif op === Tabulate && length(ch_ids) >= 2
                    ndoms = length(ch_ids) - 1
                    trip_prod = prod(d_i -> _estimate_trip_count_eclass(g, ch_ids[d_i], ana.senv, workload), 1:ndoms)
                    if 8.0 * trip_prod > Float64(workload.memory_budget)
                        Inf
                    else
                        sum(d_i -> best_total[ch_ids[d_i]], 1:ndoms; init = 0.0) + trip_prod * best_total[ch_ids[end]]
                    end
                else
                    spec = _special_op_cost_and_mem(op, ch_ids, g, ana.senv, workload)
                    if spec !== nothing && spec[2] > Float64(workload.memory_budget)
                        Inf
                    else
                        op_c = spec === nothing ? _op_base_cost(op) : spec[1]
                        N_eval * op_c + sum(ck -> best_total[ck], ch_ids; init = 0.0)
                    end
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
