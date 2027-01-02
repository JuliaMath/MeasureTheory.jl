# When the parts of an expression can be computed (`Stage`, `StageEnv`), what they cost
# (`Workload`), and the choice of the cheapest among the equal expressions in an e-graph.

using Metatheory
using Metatheory: Id, VecExpr, v_isexpr, v_head, v_children, get_constant
using Metatheory.EGraphs: IdKey, sorted_class_ids

"""
    Stage(level::Int)

When a value becomes known:
- `STAGE_COMPILE`: when the plan is compiled
- `STAGE_MODEL_ARGS`: with the arguments of the model, such as a design matrix or a size
- `STAGE_CONDITION`: with the data that the model is conditioned on
- `STAGE_EVAL`: at each evaluation
"""
struct Stage
    level::Int
end

const STAGE_COMPILE    = Stage(0)
const STAGE_MODEL_ARGS = Stage(1)
const STAGE_CONDITION  = Stage(2)
const STAGE_EVAL       = Stage(3)

Base.isless(a::Stage, b::Stage) = a.level < b.level

const STAGE_NAMES = ("STAGE_COMPILE", "STAGE_MODEL_ARGS", "STAGE_CONDITION", "STAGE_EVAL")
Base.show(io::IO, s::Stage) = print(io, STAGE_NAMES[s.level + 1])

"""
    StageEnv(; model_args, conditioned, eval_vars, compile_vars, default_stage, dims)
    StageEnv(v => stage, ...; default_stage, dims)

The [`Stage`](@ref) at which each variable gets its value. A variable that isn't listed has
`default_stage`, normally `STAGE_EVAL`, so nothing that depends on it is computed too early.

`dims` maps variables to their value, for a size like `n`, or to their size, for an array.
These are only used to estimate costs: a plan is correct for data of any size.
"""
struct StageEnv
    stages::Dict{Variable,Stage}
    default_stage::Stage
    dims::Dict{Variable,Any}
end

StageEnv(
    pairs::Pair{Variable,Stage}...;
    default_stage::Stage = STAGE_EVAL,
    dims::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(),
) = StageEnv(Dict{Variable,Stage}(pairs), default_stage, Dict{Variable,Any}(dims))

function StageEnv(;
    compile_vars = (), model_args = (), conditioned = (), eval_vars = (),
    default_stage::Stage = STAGE_EVAL,
    dims::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(),
)
    by_stage = (compile_vars, model_args, conditioned, eval_vars)
    stages = Dict{Variable,Stage}(v => Stage(k - 1) for (k, vars) in enumerate(by_stage) for v in vars)
    return StageEnv(stages, default_stage, Dict{Variable,Any}(dims))
end

"""
    stageof(senv::StageEnv, v::Variable) -> Stage

When `v` becomes known.
"""
stageof(senv::StageEnv, v::Variable) = get(senv.stages, v, senv.default_stage)

"""
    expr_stage(term, senv::StageEnv) -> Stage

The first stage at which `term` can be computed: the last stage of its free variables.
"""
expr_stage(term, senv::StageEnv) =
    mapreduce(v -> stageof(senv, v), max, ordered_freevars(term); init = STAGE_COMPILE)

"""
    Workload(; expected_evaluations = 1000, memory_budget = 2^28, default_loop_trip = 256, prefer_qr = true)

What a plan will be used for. The plan chosen has the least total cost for
`expected_evaluations` evaluations and one binding of data, among those that store at most
`memory_budget` bytes of summaries. `default_loop_trip` is the assumed length of loops whose
length isn't known, and the least length assumed for a loop whose length can change.

For least squares, `prefer_qr` stores a factorization of the design matrix that is reused when
only the response changes. It takes as much memory as the design matrix. Otherwise the design
and the response are reduced together, a few rows at a time.
"""
Base.@kwdef struct Workload
    expected_evaluations::Int = 1000
    memory_budget::Int = 268_435_456
    default_loop_trip::Int = 256
    prefer_qr::Bool = true
end

# The record kept by a plan contains no e-graph, candidate terms, or data.
struct SaturationInfo
    phase::Symbol
    reason::Symbol
    iterations::Int
    classes::Int
    nodes::Int
    alternatives::Vector{Pair{Symbol,Int}}
end

struct CostEstimate
    preparation::Float64
    evaluation::Float64
    bytes::Float64
    score::Float64
    selected::Bool
end

struct PlanDiagnostics
    workload::Workload
    saturation::Vector{SaturationInfo}
    candidates::Vector{CostEstimate}
end
PlanDiagnostics(w::Workload) = PlanDiagnostics(w, SaturationInfo[], CostEstimate[])

###############################################################################
# Loops: which variables range over which domain

"""
    loops(term) -> Vector{Pair{Variable,Any}}

The variables bound by the functions that `term` calls in a loop, each with its domain.
"""
loops(_) = Pair{Variable,Any}[]
loops(t::Reduction) = _pairs(t.map, t.domain)
loops(t::Tabulate) = _pairs(t.map, t.domains...)
loops(t::SymCall) = call_loops(t.op, t.args...)

call_loops(_, args...) = Pair{Variable,Any}[]
call_loops(::typeof(group_by), domain, key) = _pairs(key, domain)
call_loops(::typeof(partition_rows), domain, predicate) = _pairs(predicate, domain)
call_loops(::typeof(reduce_grouped), _, _, domain, f) = _pairs(f, domain)
call_loops(::typeof(l2_qr_design), domain, blocks...) = mapreduce(b -> _block_loops(domain, b), vcat, blocks)
call_loops(::typeof(l2_qr_project), _, domain, z) = _pairs(z, domain)
call_loops(::typeof(l2_triangle), domain, z, blocks...) =
    vcat(_pairs(z, domain), call_loops(l2_qr_design, domain, blocks...))
call_loops(::typeof(grouped_triangles), _, domain, z, blocks...) = call_loops(l2_triangle, domain, z, blocks...)
call_loops(::typeof(l2_qr_eval_ssq), S, _, θ...) =
    mapreduce((f, J) -> J === nothing ? _pairs(f) : _pairs(f, J), vcat, θ, block_axes(S))

_pairs(_, _...) = Pair{Variable,Any}[]
_pairs(f::Lambda, domains...) = Pair{Variable,Any}[v => d for (v, d) in zip(f.vars, domains)]
_block_loops(domain, block) = _pairs(block, domain)
_block_loops(domain, block::TupleTerm) = _pairs(block.elems[2], domain, block.elems[1])

# For each block of columns in a least-squares summary, its domain, or `nothing` for a column
block_axes(S::GetIndex) = block_axes(S.arr)
function block_axes(S::SymCall)
    S.op === l2_qr_project && return block_axes(S.args[1])
    first_block = S.op === grouped_triangles ? 4 : S.op === l2_triangle ? 3 : 2
    return map(_block_axis, S.args[first_block:end])
end
_block_axis(_) = nothing
_block_axis(block::TupleTerm) = block.elems[1]

###############################################################################
# Costs, in units of about one floating point operation

"""
    trips(domain, senv, workload) -> Float64

An estimate of the length of a domain. The size of data can change from one binding to the
next, so a hint for it doesn't lower the estimate. Data has many rows, though, not columns.
"""
trips(D, ::StageEnv, ::Workload) = Float64(length(D))
trips(D::SymTerm, senv::StageEnv, wl::Workload) = Float64(max(size_hint(D, senv), wl.default_loop_trip))
trips(D::SymCall, senv::StageEnv, wl::Workload) = call_trips(D.op, D.args, D, senv, wl)
call_trips(_, _, D, senv, wl) = Float64(max(size_hint(D, senv), wl.default_loop_trip))
call_trips(::typeof(groups), _, _, _, wl) = wl.default_loop_trip / 8
call_trips(::typeof(selected_rows), args, _, senv, wl) = trips(first(args).args[1], senv, wl) / 2
call_trips(::typeof(eachindex), args, _, senv, wl) = trips(args[1], senv, wl)
function call_trips(::typeof(axes), args, D, senv, wl)
    n = size_hint(D, senv)
    is_columns = length(args) == 2 && args[2] isa Integer && args[2] > 1
    return Float64(is_columns ? (n > 0 ? n : 8) : max(n, wl.default_loop_trip))
end

"The length of a domain, or the value of a size, according to `senv.dims`. 0 if not known."
size_hint(_, _) = 0
size_hint(n::Integer, _) = n
size_hint(v::Variable, senv) = prod(get(senv.dims, v, 0))
size_hint(t::SymCall, senv) = call_size_hint(t.op, t.args, senv)
call_size_hint(_, _, _) = 0
call_size_hint(::Colon, args, senv) = size_hint(last(args), senv)
call_size_hint(::typeof(length), args, senv) = size_hint(args[1], senv)
call_size_hint(::Union{typeof(axes),typeof(size)}, args, senv) =
    args[1] isa Variable && length(args) == 2 ? get(Tuple(get(senv.dims, args[1], ())), args[2], 0) : 0

op_cost(_) = 1.0
for f in (:exp, :expm1, :log, :log1p, :^, :logistic, :log1pexp, :logaddexp, :xlogy, :xlog1py, :loggamma, :logbeta)
    @eval op_cost(::typeof($f)) = 10.0
end
for f in (:/, :inv, :sqrt, :checked_div)
    @eval op_cost(::typeof($f)) = 3.0
end
op_cost(::Union{typeof(wide),typeof(inexact)}) = 0.0    # no more than a conversion

"""
    work(term, len) -> Float64

The cost of the operation at the root of `term`, without its arguments and the functions it
calls in a loop. `len(domain)` estimates the length of a domain.
"""
work(_, _) = 0.0
work(::Union{Apply,GetField,GetIndex,IfTerm,Tabulate}, _) = 1.0
# Even a loop-invariant body requires one reduction per element.
work(t::Reduction, len) = len(t.domain)
work(t::SymCall, len) = call_work(t.op, t.args, len)
call_work(op, _, _) = op_cost(op)
call_work(::Union{typeof(dot),typeof(sum)}, args, len) = len(args[1])
call_work(::typeof(Base.Broadcast.materialize), args, len) = 4 * len(args[1])
call_work(::typeof(sumsq_about), _, _) = 12.0
call_work(::typeof(l2_qr_design), args, len) = 2 * len(args[1]) * _columns(SymCall(l2_qr_design, args), len)^2
call_work(::typeof(l2_triangle), args, len) = 3 * len(args[1]) * _columns(SymCall(l2_triangle, args), len)^2
call_work(::typeof(grouped_triangles), args, len) = 3 * len(args[2]) * _columns(SymCall(grouped_triangles, args), len)^2
call_work(::typeof(l2_qr_project), args, len) = 2 * len(args[2]) * _columns(args[1], len)
call_work(::typeof(l2_qr_eval_ssq), args, len) = 5 + _columns(args[1], len)^2 / 2
_columns(S, len) = sum(J -> J === nothing ? 1.0 : len(J), block_axes(S))

"Bytes taken by the value of `term`, counting only arrays"
storage(_, _) = 0.0
storage(t::Tabulate, len) = 8 * prod(len, t.domains)
storage(t::SymCall, len) = call_storage(t.op, t.args, len)
call_storage(_, _, _) = 0.0
call_storage(::typeof(group_by), args, len) = 16 * len(args[1])
call_storage(::typeof(partition_rows), args, len) = 8 * len(args[1])
call_storage(::typeof(reduce_grouped), args, len) = 32 * len(SymCall(groups, Any[args[2]]))
function call_storage(::typeof(grouped_triangles), args, len)
    p = _columns(SymCall(grouped_triangles, args), len)
    return 8 * len(SymCall(groups, (args[1],))) * (p^2 + 2p + 1)
end
call_storage(::typeof(l2_qr_design), args, len) = 8 * len(args[1]) * _columns(SymCall(l2_qr_design, args), len)
call_storage(::Union{typeof(l2_qr_project),typeof(l2_triangle)}, args, len) = 0.0

###############################################################################
# Choosing among the equal expressions in an e-graph
#
# Each e-class gets a few candidates: terms built bottom-up, so a term never contains itself,
# with what is needed to compare them. A candidate that is no better than another in any
# respect is dropped.

struct Candidate
    term::Any
    stage::Stage                                        # last stage of the free variables
    open::Vector{Variable}                              # loop variables that are free in `term`
    costs::Vector{Pair{Vector{Variable},Float64}}       # per evaluation, by the loops around it
    preparation::Float64                                # before evaluation
    memory::Float64
end

struct EGraphStageAnalysis
    graph::EGraph{SymTerm}
    senv::StageEnv
    workload::Workload
    binders::Set{Variable}
    candidates::Dict{Id,Vector{Candidate}}
end

const MAX_CANDIDATES = 4

"""
    analyze_egraph_stages(g::EGraph{SymTerm}, senv::StageEnv, workload = Workload())

The best terms of each e-class, for each stage at which one can be computed.
"""
function analyze_egraph_stages(g::EGraph{SymTerm}, senv::StageEnv, workload::Workload = Workload())
    ids = sorted_class_ids(g)
    binders = Set{Variable}()
    for id in ids, n in g.classes[IdKey(id)].nodes
        v = v_isexpr(n) ? nothing : get_constant(g, v_head(n))
        v isa Tuple{Variable,Vararg{Variable}} && union!(binders, v)
    end
    ana = EGraphStageAnalysis(g, senv, workload, binders, Dict{Id,Vector{Candidate}}(id => Candidate[] for id in ids))
    changed = true
    while changed
        changed = false
        for id in ids, n in g.classes[IdKey(id)].nodes
            changed |= _add_candidates!(ana, ana.candidates[id], n)
        end
    end
    return ana
end

candidates(ana::EGraphStageAnalysis, id::Id) = ana.candidates[Metatheory.find(ana.graph, id)]

function _add_candidates!(ana, frontier, n::VecExpr)
    head = get_constant(ana.graph, v_head(n))
    v_isexpr(n) || return _insert!(ana, frontier, _leaf_candidate(ana, head))
    changed = false
    for args in Iterators.product((candidates(ana, id) for id in v_children(n))...)
        changed |= _insert!(ana, frontier, _node_candidate(ana, head, args))
    end
    return changed
end

function _leaf_candidate(ana, x)
    is_loop_variable = x isa Variable && x in ana.binders
    stage = x isa Variable && !is_loop_variable ? stageof(ana.senv, x) : STAGE_COMPILE
    return Candidate(x, stage, is_loop_variable ? [x] : Variable[], Pair{Vector{Variable},Float64}[], 0.0, 0.0)
end

function _dependencies(term, args)
    open = sort!(unique!(mapreduce(a -> a.open, vcat, args; init = Variable[])); by = var_id)
    term isa Lambda && setdiff!(open, term.vars)
    costs = mapreduce(a -> a.costs, vcat, args; init = Pair{Vector{Variable},Float64}[])
    return open, costs
end

function _dependencies(term::LetTerm, args)
    # Work backwards from the body. Each name is in scope only in the
    # suffix, so resolve its uses before adding its own definition. In
    # `let u = sin(i), i = 1; u end` the outer i still determines the work.
    open, costs = copy(args[2].open), args[2].costs
    for i in reverse(eachindex(term.vars))
        v, rhs = term.vars[i], args[i + 2]
        filter!(!=(v), open)
        union!(open, rhs.open)
        costs = [v in vars ? sort!(union(setdiff(vars, [v]), rhs.open); by = var_id) => w : vars => w
                 for (vars, w) in costs]
        append!(costs, rhs.costs)
    end
    return sort!(open; by = var_id), costs
end

function _node_candidate(ana, head, args)
    term = construct_term(head, Any[a.term for a in args])
    len(domain) = trips(domain, ana.senv, ana.workload)
    open, costs = _dependencies(term, args)
    stage = maximum(a -> a.stage, args; init = STAGE_COMPILE)
    own = work(term, len)
    own > 0 && (costs = vcat(costs, [open => own]))
    for (v, domain) in loops(term)
        n = len(domain)
        costs = [v in vars ? filter(!=(v), vars) => n * w : vars => w for (vars, w) in costs]
    end
    preparation = sum(a -> a.preparation, args; init = 0.0)
    memory = sum(a -> a.memory, args; init = 0.0)
    if stage <= STAGE_CONDITION && isempty(open) && !(term isa Lambda)
        # Computed once, when data is bound
        preparation += _total(costs, ana.workload)
        costs = empty(costs)
        memory += storage(term, len)
    end
    return Candidate(term, stage, open, _merged(costs), preparation, memory)
end

_total(costs, wl::Workload) =
    sum(((vars, w),) -> w * Float64(wl.default_loop_trip)^length(vars), costs; init = 0.0)

function _merged(costs)
    out = empty(costs)
    for (vars, w) in costs
        k = findfirst(c -> first(c) == vars, out)
        k === nothing ? push!(out, vars => w) : (out[k] = vars => last(out[k]) + w)
    end
    return out
end

score(c::Candidate, wl::Workload) = c.preparation + wl.expected_evaluations * _total(c.costs, wl)

_dominates(a::Candidate, b::Candidate, wl) =
    a.stage <= b.stage && a.memory <= b.memory && score(a, wl) <= score(b, wl) && issubset(a.open, b.open)

function _insert!(ana, frontier, c::Candidate)
    wl = ana.workload
    any(old -> _dominates(old, c, wl), frontier) && return false
    filter!(old -> !_dominates(c, old, wl), frontier)
    push!(frontier, c)
    sort!(frontier; by = c -> score(c, wl))
    length(frontier) <= MAX_CANDIDATES && return true
    # Keep a candidate for the earliest stage: it can make a larger term available earlier
    earliest = argmin(k -> frontier[k].stage, eachindex(frontier))
    dropped = splice!(frontier, earliest == length(frontier) ? length(frontier) - 1 : length(frontier))
    return dropped !== c
end

"""
    extract_workload_optimal(ana::EGraphStageAnalysis, id = ana.graph.root)

The cheapest term of e-class `id` whose summaries fit in the memory budget of the workload.
"""
function extract_workload_optimal(ana::EGraphStageAnalysis, id::Id = ana.graph.root)
    return _chosen(ana, id).term
end
function _chosen(ana, id)
    cs = candidates(ana, id)
    k = findfirst(c -> c.memory <= ana.workload.memory_budget, cs)
    return k === nothing ? argmin(c -> c.memory, cs) : cs[k]
end

function _extract(d::PlanDiagnostics, ana)
    root, wl = ana.graph.root, ana.workload
    best = _chosen(ana, root)
    for c in candidates(ana, root)
        push!(d.candidates, CostEstimate(c.preparation, _total(c.costs, wl), c.memory, score(c, wl), c === best))
    end
    return best.term
end
_extract(::Nothing, ana) = extract_workload_optimal(ana)
