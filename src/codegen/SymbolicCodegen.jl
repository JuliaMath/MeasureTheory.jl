# Generates code for scalar expressions with sums over data. It knows nothing about measures:
# this module may not import `MeasureBase` or the rest of `MeasureTheory`.
#
#   core.jl          terms, and the traversals that respect bound variables
#   numeric.jl       arithmetic for rewritten code, and the rule that makes rewriting sound
#   assumptions.jl   shared scalar preconditions and rule contracts
#   monoids.jl       the loop that all reductions run
#   summaries.jl     summaries of data: moments, groups, least squares
#   reductions.jl    reductions as terms, and an interpreter for terms
#   stages.jl        when a term can be computed, what it costs, and choosing the cheapest
#   rewrites.jl      sums as functions of summaries
#   theories.jl      the same as e-graph rules
#   emit.jl          Julia code for terms
#   plan.jl          from an expression to a plan
#   fingerprints.jl  noticing changes in data
#   runner.jl        running a plan
#   explain.jl       inspecting a plan and tracing a single evaluation

module SymbolicCodegen

import RuntimeGeneratedFunctions
RuntimeGeneratedFunctions.init(@__MODULE__)

include("core.jl")
include("numeric.jl")
include("assumptions.jl")
include("monoids.jl")
include("summaries.jl")
include("reductions.jl")
include("stages.jl")
include("rewrites.jl")
include("theories.jl")
include("emit.jl")
include("plan.jl")
include("fingerprints.jl")
include("runner.jl")
include("explain.jl")

export SymTerm, SymSort, sortof, tosym
export SORT_POINT, SORT_MAP, SORT_MEASURE, SORT_KERNEL, SORT_QUERY
export Variable, variable, var_id, var_name
export Lambda, @λ, Apply, OpaqueMap, LetTerm
export SymCall, GetIndex, symview, GetField, symfield, TupleTerm, NamedTupleTerm, IfTerm
export trace_call, untraced, is_tracing, SymbolicComparisonError
export symeq, symgt, symge, symlt, symle, symand, symin
export freevars, substitute, beta_reduce, alphacanonicalize, alphaequiv
export Reduction, Sum, Prod, Maximum, Minimum, LogSumExp, AllTrue, SumLog, WelfordSummary
export GuardedReduction, GroupedTable, Tabulate, eval_scalar
export Stage, STAGE_COMPILE, STAGE_MODEL_ARGS, STAGE_CONDITION, STAGE_EVAL
export StageEnv, stageof, expr_stage, Workload
export analyze_egraph_stages, extract_workload_optimal
export is_finite_domain, domain_length_expr, fold_scalar_constants
export scoped_cse_and_licm, emit_julia_expr
export StagePlan, StagedPlan, compile_staged, BoundStagedCallable, StagedRunner, bind_stages!
export is_optimized, prepared_bindings, parameter_names, has_summaries, prepared_values, preparation_counts
export explain

end # module SymbolicCodegen
