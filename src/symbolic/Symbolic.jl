# Measures as symbolic terms: what can be known about them without numbers, and plans for their
# log-densities.
#
#   terms.jl         measures and questions about them as terms, and lifting measures to terms
#   eval.jl          the value of each term
#   relations.jl     mass, reference measures and singularity
#   conjugacy.jl     known marginals and posteriors
#   gaussian.jl      elimination of affine Gaussian blocks
#   potentials.jl    adding log likelihoods and integrating them against priors
#   simplify.jl      simplification, by type of term
#   theories.jl      rules for the e-graph
#   mixtures.jl      finite latent states and sums of measures
#   integrals.jl     integrals, changes of variables and moments
#   optimize.jl      choosing the best form of a term
#   assumptions.jl   semantic equivalence modes, shared preconditions and rule contracts
#   families.jl      formulas for log-densities of parametric families
#   bridge.jl        log-densities of measures as sums over data
#   precompile.jl    what to compile ahead of time

module Symbolic

using ..MeasureTheory
using ..SymbolicCodegen
using ..SymbolicCodegen: RuleContract, _call, _canonical, _is, _offer, fold_float_arithmetic,
    is_known_nonnegative_finite, is_known_positive_finite, rebuild, term_graph, wide_term
using MeasureBase
using MeasureBase: AbstractMeasure
import DensityInterface
import InverseFunctions
import LinearAlgebra
import TermInterface as TI
using LogExpFunctions: log1pexp, logaddexp, logistic, xlog1py, xlogy
using Metatheory: RewriteRule, SaturationParams, @theory, extract!, saturate!, v_isexpr, v_children, v_head, get_constant
using SpecialFunctions: logbeta, loggamma

include("terms.jl")
include("eval.jl")
include("relations.jl")
include("conjugacy.jl")
include("gaussian.jl")
include("potentials.jl")
include("simplify.jl")
include("theories.jl")
include("mixtures.jl")
include("integrals.jl")
include("optimize.jl")
include("assumptions.jl")
include("families.jl")
include("bridge.jl")

for name in names(SymbolicCodegen)
    name === :SymbolicCodegen || @eval export $name
end

export KwArg, kw, ZeroMeasure, LebesgueTerm, CountingTerm, DiracTerm, Dist, HalfTerm
export Scale, Weight, LogWeight, RestrictTerm, Superpose
export LogMonomialPotential, LogLinearPotential, QuadraticPotential
export Product, NamedProduct, Power, IndexedProduct, SymPushforward, SymBind, Joint, Scan
export Mass, LogMass, Integral, Marginal, Disintegrate, Conditioned
export Normalize, NormalizeAndMass, LogDensity, LogDensityRel
export marginal, condition_measure, normalize_measure
export materialize
export RefRelation, REL_EQUIVALENT, REL_DOMINATED, REL_SINGULAR, REL_UNKNOWN
export SemanticEquivalence, EQUIV_TRACE, EQUIV_ROOTED_DENSITY, EQUIV_MEASURE, objective_equivalence
export is_probability, reference_relation, is_dominated_by, is_mutually_singular
export AbstractObjective, SimplicityObjective, CollapsedSamplingObjective, GenerativeTraceObjective, DensityObjective
export DEFAULT_THEORY_NAMES, optimize, simplify, samplingplan, densityplan
export expand_logdensity, compile_measure_logdensity

include("precompile.jl")

end # module Symbolic
