module Symbolic

using ..MeasureTheory
using MeasureBase
using ConstructionBase
using DensityInterface
using InverseFunctions
using LinearAlgebra

include("variables.jl")
include("binders.jl")
include("maps.jl")
include("terms.jl")
include("queries.jl")
include("substitution.jl")
include("eval.jl")
include("relations.jl")
include("theories.jl")
include("optimize.jl")

export SymTerm, SymSort, sortof, tosym
export SORT_POINT, SORT_MAP, SORT_PREDICATE, SORT_POTENTIAL, SORT_LOGPOTENTIAL
export SORT_MEASURE, SORT_KERNEL, SORT_QUERY
export Variable, variable, var_id, var_name
export Lambda, @λ, Apply, OpaqueMap
export SymCall, GetIndex, symgetindex, symview, GetField, symfield, TupleTerm, NamedTupleTerm, IfTerm
export LogMonomialPotential, QuadraticPotential1D
export KwArg, kw, ZeroMeasure, LebesgueTerm, CountingTerm, DiracTerm, Dist, HalfTerm
export Scale, Weight, LogWeight, RestrictTerm, Superpose
export Product, NamedProduct, Power, IndexedProduct, SymPushforward, SymBind, Joint, Scan
export Mass, LogMass, Integral, Marginal, Disintegrate, Conditioned
export Normalize, NormalizeAndMass, LogDensity, LogDensityRel
export marginal, disintegrate, condition_measure, normalize_measure, normalize_and_mass, integral
export freevars, substitute, symrename, beta_reduce, alphacanonicalize, alphaequiv
export materialize
export RefRelation, REL_EQUIVALENT, REL_DOMINATED, REL_SINGULAR, REL_UNKNOWN
export is_probability, reference_relation, is_dominated_by, is_mutually_singular
export AbstractObjective, SimplicityObjective, CollapsedSamplingObjective, GenerativeTraceObjective, DensityObjective
export DEFAULT_THEORY_NAMES, optimize, simplify, samplingplan, densityplan, explain

end # module Symbolic
