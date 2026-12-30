module Symbolic

using ..MeasureTheory
using ..SymbolicCodegen
using MeasureBase
using ConstructionBase
using DensityInterface
using InverseFunctions
using LinearAlgebra

include("maps.jl")
include("terms.jl")
include("queries.jl")
include("substitution.jl")
include("eval.jl")
include("relations.jl")
include("theories.jl")
include("optimize.jl")
include("bridge.jl")

# Re-export domain-independent core, binders, reductions, separation, and staging from `SymbolicCodegen`
export SymTerm, SymSort, sortof, tosym
export SORT_POINT, SORT_MAP, SORT_PREDICATE, SORT_POTENTIAL, SORT_LOGPOTENTIAL
export SORT_MEASURE, SORT_KERNEL, SORT_QUERY, SORT_REDUCTION
export Variable, variable, var_id, var_name
export Lambda, @λ, Apply, OpaqueMap, LetTerm
export SymCall, GetIndex, symgetindex, symview, GetField, symfield, TupleTerm, NamedTupleTerm, IfTerm
export trace_call, untraced, SymbolicComparisonError
export symeq, symgt, symge, symlt, symle, symand, symor, symin
export freevars, substitute, symrename, beta_reduce, alphacanonicalize, alphaequiv
export AbstractMonoid, SumMonoid, ProdMonoid, MaxMonoid, MinMonoid, LogSumExpMonoid, AllTrueMonoid
export WelfordMonoid, WelfordCovMonoid, SumLogMonoid, ProductMonoid, GuardedProductMonoid
export Reduction, Sum, Prod, Maximum, Minimum, LogSumExp, AllTrue, SumLog, WelfordSummary, WelfordCovSummary
export GuardedReduction, GroupedTable, GroupBuild, GroupedSum, ScatterWelfordBuild, Tabulate
export eval_scalar
export Stage, STAGE_COMPILE, STAGE_MODEL_ARGS, STAGE_CONDITION, STAGE_BLOCK, STAGE_EVAL, STAGE_LOOP
export StageEnv, stageof, available_variables, expr_stage, is_available_at, Workload
export EGraphStageAnalysis, analyze_egraph_stages, eclass_available_at, extract_stage_witness, extract_workload_optimal
export is_finite_domain, domain_length_expr, fold_scalar_constants, simplify_reductions, interchange_nested_sum
export SeparatedTerm, separated_to_expr, separate, group_by_known_covariates, desugar_linear_ops, realize_contractions
export l2_qr_design, l2_qr_project, l2_qr_eval_ssq
export fuse_residual_sums, scoped_cse_and_licm, fuse_stage_bindings
export LoopScheduleInfo, StagedPlan, local_schedule, compile_staged
export BoundStagedCallable, StagedRunner, bind_stages!
export emit_julia_expr, emit_eval_stage_expr

# MeasureTheory-specific symbolic terms, queries, relations, optimizer, and bridge
export LogMonomialPotential, QuadraticPotential1D
export KwArg, kw, ZeroMeasure, LebesgueTerm, CountingTerm, DiracTerm, Dist, HalfTerm
export Scale, Weight, LogWeight, RestrictTerm, Superpose
export Product, NamedProduct, Power, IndexedProduct, SymPushforward, SymBind, Joint, Scan
export Mass, LogMass, Integral, Marginal, Disintegrate, Conditioned
export Normalize, NormalizeAndMass, LogDensity, LogDensityRel
export marginal, disintegrate, condition_measure, normalize_measure, integral
export materialize
export RefRelation, REL_EQUIVALENT, REL_DOMINATED, REL_SINGULAR, REL_UNKNOWN
export is_probability, reference_relation, is_dominated_by, is_mutually_singular
export AbstractObjective, SimplicityObjective, CollapsedSamplingObjective, GenerativeTraceObjective, DensityObjective
export DEFAULT_THEORY_NAMES, optimize, simplify, samplingplan, densityplan, explain
export expand_dist_logdensity, expand_measure_logdensity, expand_measure_logdensity_rel, expand_logdensity
export compile_measure_logdensity

end # module Symbolic
