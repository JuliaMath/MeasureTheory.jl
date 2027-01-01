# Explanations are snapshots. No plan, e-graph, data values or mutable
# counters are retained, and no last-call state is shared by callers.

struct StageSummary
    stage::Stage
    inputs::Vector{Symbol}
    bindings::Int
    checks::Int
    loops::Vector{Symbol}
    status::Symbol
end

struct PlanExplanation
    optimized::Bool
    binding::Symbol
    stages::Vector{StageSummary}
    saturation::Vector{SaturationInfo}
    candidates::Vector{CostEstimate}
    workload::Workload
end

"""
    explain(plan::StagedPlan)
    explain(bound::BoundStagedCallable)
    explain(bound::BoundStagedCallable, parameters::NamedTuple)

Inspect a plan without evaluating it. The result has `stages` with input names,
bindings, check counts and scheduled loops (including inner loops), and `saturation` with the size,
stop reason and iterations of each e-graph. Its `alternatives` count proposals
from named dynamic rules, including rediscoveries. A proposal can lose during
extraction. The `candidates` are the final scalar alternatives, with estimates
of preparation and evaluation work, storage in bytes and total score for the
`workload`. Only the chosen candidate has `selected = true`.

For a bound plan, `binding` gives the outcome of preparation and each stage
reports whether it was computed, reused or skipped. With a second argument,
run **one** evaluation and return `(; value, path, reason)`. The path is
`:optimized` or `:definition`. This never changes how other calls are run.
"""
explain(plan::StagedPlan) = _explain(plan, nothing)
explain(b::BoundStagedCallable) = _explain(b.plan, b.binding)
function explain(b::BoundStagedCallable{T,Names,Accepted}, parameters::NamedTuple) where {T,Names,Accepted}
    return _evaluate(b, _select(parameters, Val(Names), Val(Accepted)), Val(true))
end

function _loop_kinds!(kinds, loops, stage)
    for loop in loops
        loop.stage == stage || continue
        push!(kinds, loop.kind)
        _loop_kinds!(kinds, loop.nested, stage)
    end
    return kinds
end

function _explain(plan, info)
    d = plan.diagnostics
    stages = StageSummary[]
    kinds(stage) = _loop_kinds!(Symbol[], plan.schedules, stage)
    inputs, params = plan.define.arguments
    for (k, s) in enumerate(plan.preparation)
        supplied = Symbol[var_name(v) for v in inputs if _input_stage(plan, v) == k]
        status = if info === nothing
            :unbound
        elseif info.failed_stage !== nothing && info.failed_stage < s.stage
            :skipped
        elseif k >= info.recomputed_from
            :computed
        else
            :reused
        end
        push!(stages, StageSummary(s.stage, supplied, length(s.bindings), length(s.checks) + length(s.flags),
                                   kinds(s.stage), status))
    end
    supplied = Symbol[var_name(v) for v in params]
    is_optimized(plan) || prepend!(supplied, map(var_name, inputs))
    binding = info === nothing ? :unbound : info.reason
    push!(stages, StageSummary(STAGE_EVAL, supplied, 0, 0, kinds(STAGE_EVAL), binding))
    return PlanExplanation(is_optimized(plan), binding, stages, deepcopy(d.saturation), copy(d.candidates), d.workload)
end

function Base.show(io::IO, r::PlanExplanation)
    print(io, r.optimized ? "Staged plan" : "Definition only")
    r.binding === :unbound || print(io, " (", r.binding, ")")
    for s in r.saturation
        print(io, "\n  ", s.phase, " e-graph ", s.reason, " after ", s.iterations, " iterations, ",
              s.classes, " classes, ", s.nodes, " nodes")
        isempty(s.alternatives) || print(io, "\n    proposals ", join(("$k × $n" for (k, n) in s.alternatives), ", "))
    end
    for s in r.stages
        print(io, "\n  ", s.stage, "(", join(s.inputs, ", "), ")")
        s.status === :unbound || print(io, " ", s.status)
        s.stage == STAGE_EVAL || print(io, ", ", s.bindings, " bindings, ", s.checks, " checks")
        print(io, isempty(s.loops) ? ", no scheduled loops" : ", loops " * join(s.loops, ", "))
    end
    if !isempty(r.candidates)
        print(io, "\n  Estimated work for ", r.workload.expected_evaluations, " evaluations, ",
              r.workload.memory_budget, " byte budget")
        for c in r.candidates
            print(io, c.selected ? "\n    chosen " : "\n    other  ", c.preparation, " preparation, ",
                  c.evaluation, " per evaluation, ", c.bytes, " bytes, score ", c.score)
        end
    end
end
