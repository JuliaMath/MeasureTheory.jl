# Self-contained, measure-independent symbolic binder, reduction, variable-separation,
# numerical-stabilization, and multi-stage compilation engine.
#
# Architectural invariant: `SymbolicCodegen` NEVER imports `MeasureBase`,
# `MeasureTheory`, or `Tilde`.

module SymbolicCodegen

import RuntimeGeneratedFunctions
RuntimeGeneratedFunctions.init(@__MODULE__)

include("core.jl")
include("monoids.jl")
include("reductions.jl")
include("stages.jl")
include("algebra.jl")
include("theories.jl")
include("lowering.jl")

export SymTerm, SymSort, sortof, tosym, sym_pow, sym_measure_pow, construct_term, contains_ext_sym, eval_ext_term, is_ext_finite_domain
export SORT_POINT, SORT_MAP, SORT_PREDICATE, SORT_POTENTIAL, SORT_LOGPOTENTIAL
export SORT_MEASURE, SORT_KERNEL, SORT_QUERY, SORT_REDUCTION
export Variable, variable, var_id, var_name
export Lambda, @λ, Apply, OpaqueMap, LetTerm
export SymCall, GetIndex, symgetindex, symview, GetField, symfield, TupleTerm, NamedTupleTerm, IfTerm
export trace_call, untraced, is_tracing, SymbolicComparisonError
export symeq, symgt, symge, symlt, symle, symand, symor, symin
export freevars, substitute, symrename, beta_reduce, alphacanonicalize, alphaequiv
export AbstractMonoid, SumMonoid, ProdMonoid, MaxMonoid, MinMonoid, LogSumExpMonoid, AllTrueMonoid
export WelfordMonoid, WelfordCovMonoid, SumLogMonoid, ProductMonoid, GuardedProductMonoid
export monoid_empty, monoid_embed, monoid_step, monoid_combine, monoid_finalize, execute_monoid_reduction, reduce_sumlog_fast
export Reduction, Sum, Prod, Maximum, Minimum, LogSumExp, AllTrue, SumLog, WelfordSummary, WelfordCovSummary
export GuardedReduction, GroupedTable, build_grouped_table, GroupBuild, GroupedSum, ScatterWelfordBuild, Tabulate, execute_tabulate
export eval_scalar
export Stage, STAGE_COMPILE, STAGE_MODEL_ARGS, STAGE_CONDITION, STAGE_BLOCK, STAGE_EVAL, STAGE_LOOP
export StageEnv, stageof, available_variables, expr_stage, is_available_at, Workload
export EGraphStageAnalysis, analyze_egraph_stages, eclass_available_at, extract_stage_witness, extract_workload_optimal
export is_finite_domain, domain_length_expr, fold_scalar_constants, simplify_reductions, interchange_nested_sum
export SeparatedTerm, separated_to_expr, separate, group_by_known_covariates, desugar_linear_ops, realize_contractions
export SCALAR_ALGEBRA_THEORY, LINEAR_OP_THEORY, make_linear_op_theory
export REDUCTION_COMPACT_THEORY, REDUCTION_FISSION_THEORY, FUBINI_THEORY, REDUCTION_THEORY
export SEPARATION_THEORY, make_separation_theory, CONTRACTION_THEORY, make_contraction_theory
export STABILIZATION_THEORY, make_stabilization_theory, GROUPING_THEORY, make_grouping_theory
export DEFAULT_CODEGEN_THEORY_NAMES, assemble_codegen_theory
export l2_qr_design, l2_qr_project, l2_qr_eval_ssq, qr_design_factors, qr_response_projection, qr_eval_ssq, gram_xtx, gram_xtz, gram_xty, gram_yty, col_sums, gram_eval_ssq
export fuse_residual_sums, scoped_cse_and_licm, fuse_stage_bindings
export LoopScheduleInfo, StagedPlan, local_schedule, compile_staged
export BoundStagedCallable, StagedRunner, bind_stages!
export emit_julia_expr, emit_eval_stage_expr, emit_ext_julia_expr

end # module SymbolicCodegen
