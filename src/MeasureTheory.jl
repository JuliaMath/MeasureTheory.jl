module MeasureTheory

using Random
using MeasureBase
using Reexport
@reexport using MeasureBase

import Base

using KeywordCalls
using ConstructionBase
using SpecialFunctions

import LogExpFunctions
using LogExpFunctions: logistic, logit, log1mexp
import ChangesOfVariables
import InverseFunctions
import MappedArrays
using InverseFunctions: inverse
export inverse

using MeasureBase:
    insupportof,
    instance,
    marginals,
    testvalue,
    logdensity_def,
    logdensity_rel_def,
    basemeasure,
    paramsof,
    paramnames,
    ∫,
    𝒹,
    ∫exp,
    smf,
    csmf,
    logsmf,
    logcsmf,
    invsmf,
    invcsmf,
    invlogsmf,
    invlogcsmf,
    massof,
    mspace_flatsize,
    mspace_elsize,
    mspace_ndims,
    rand_impl,
    batched_logdensityof_impl,
    preferred_stdmeasure,
    transport_to_std,
    transport_from_std,
    stdconvert,
    batched_rand_impl,
    get_rng,
    get_precision,
    StdMeasure,
    StdUniform,
    StdExponential,
    StdLogistic,
    StdNormal,
    _nan_outside,
    BoundedInts,
    CountingBase,
    GenContext,
    weightedmeasure,
    restrict,
    likelihoodof,
    Returns,
    proxy,
    @useproxy,
    basemeasure_depth,
    LebesgueBase,
    logtwo,
    logπ,
    log2π,
    invπ,
    invsqrt2,
    Φ,
    Φinv

import Statistics
using Statistics: mean, var, std, cov
export mean, var, std, cov

using StaticArraysCore

import PrettyPrinting
const Pretty = PrettyPrinting

import IfElse
using IfElse

using Static
using ConstantRNGs
using DensityInterface

export as

_xlogx(x::Number) = LogExpFunctions.xlogx(x)
_xlogx(x) = x * log(x)

_xlogy(x::Number, y::Number) = LogExpFunctions.xlogy(x, y)
_xlogy(x, y) = x * log(y)

_xlog1py(x::Number, y::Number) = LogExpFunctions.xlog1py(x, y)
_xlog1py(x, y) = x * log(1 + y)

_log1pexp(x::Real) = LogExpFunctions.log1pexp(x)
_log1pexp(x) = log(1 + exp(x))

"""
    as(μ::AbstractMeasure)
    as(args...; kwargs...)

Return a `TransformVariables.AbstractTransform` mapping unconstrained Euclidean
space `ℝ^d` onto the open interior of the support of continuous measure `μ`
(for example `as(Gamma(2, 3)) == asℝ₊`, `as(Beta(2, 3)) == as𝕀`,
`as(Dirichlet(3, 1.0)) == TransformVariables.UnitSimplex(3)`,
`as(LKJCholesky(3, 2.0)) == CorrCholesky(3)`,
`as(Sorted(Normal(), 4)) == Ordered(asℝ, 4)`).

Non-measure arguments forward directly to `TransformVariables.as(args...; kwargs...)`.
Implemented in `MeasureTheoryTransformVariablesExt`; load `TransformVariables`
(`import TransformVariables as TV`) to activate.
See [`asparams`](@ref) for transformations into the parameter space of a measure.
"""
function as end

include("utils.jl")
include("stdtransports.jl")
include("const.jl")
include("combinators/for.jl")

include("macros.jl")
include("combinators/affine.jl")
include("combinators/convolve.jl")
include("combinators/weighted.jl")
include("combinators/transforms.jl")
include("combinators/chain.jl")

include("distributions.jl")
include("smart-constructors.jl")

include("scalefree.jl")

include("parameterized/summarized.jl")
include("parameterized/scatter.jl")
include("parameterized/scales.jl")
include("parameterized/probabilities.jl")
include("parameterized/cdfs.jl")
include("parameterized/integer-cdfs.jl")
include("parameterized/incomplete-gamma-beta.jl")
include("parameterized/normal.jl")
include("parameterized/studentt.jl")
include("parameterized/cauchy.jl")
include("parameterized/laplace.jl")
include("parameterized/uniform.jl")
include("parameterized/beta.jl")
include("parameterized/betaprime.jl")
include("parameterized/dirichlet.jl")
include("parameterized/gumbel.jl")
include("parameterized/exponential.jl")
include("parameterized/mvnormal.jl")
include("parameterized/mvstudentt.jl")
include("parameterized/affine-multivariate.jl")
include("parameterized/inverse-gamma.jl")
include("parameterized/bernoulli.jl")
include("parameterized/categorical.jl")
include("parameterized/poisson.jl")
include("parameterized/binomial.jl")
include("parameterized/multinomial.jl")
include("parameterized/dirichlet-multinomial.jl")
include("parameterized/weights.jl")
include("parameterized/count-vectors.jl")
include("parameterized/lkj-cholesky.jl")
include("parameterized/negativebinomial.jl")
include("parameterized/betabinomial.jl")
include("parameterized/gamma.jl")
include("parameterized/snedecorf.jl")
include("parameterized/inverse-gaussian.jl")
include("parameterized/scaled-invchisq.jl")
include("parameterized/normal-invchisq.jl")
include("parameterized/compound-normal.jl")
include("parameterized/logistic.jl")
include("parameterized/lognormal.jl")
include("parameterized/logitnormal.jl")
include("parameterized/weibull.jl")
include("parameterized/chisq.jl")
include("parameterized/pareto.jl")
include("parameterized/skewnormal.jl")
include("parameterized/kumaraswamy.jl")
include("parameterized/loglogistic.jl")
include("parameterized/rayleigh.jl")
include("parameterized/frechet.jl")
include("parameterized/vonmises.jl")
include("parameterized/arcsine.jl")
include("parameterized/triangular.jl")
include("parameterized/generalized-normal.jl")
include("parameterized/geometric.jl")
include("parameterized/discrete-uniform.jl")
include("parameterized/hypergeometric.jl")
include("parameterized/skellam.jl")
include("parameterized/discrete-laplace.jl")

include("samplers.jl")

include("combinators/ifelse.jl")
include("combinators/decorators.jl")
include("combinators/sorted.jl")
include("combinators/orderstatistic.jl")

include("transforms/corrcholesky.jl")
include("transforms/ordered.jl")
include("transforms/psdmatrix.jl")

include("parameterized/wishart.jl")
include("parameterized/extension-accessors.jl")

include("parameterized.jl")
include("parameterized/pairwise/normal_normal.jl")
include("parameterized/pairwise/convolutions.jl")

include("nonparametrics/sequences.jl")
include("nonparametrics/iid.jl")
include("nonparametrics/counts.jl")
include("nonparametrics/suffstats.jl")
include("nonparametrics/sticks.jl")
include("nonparametrics/processes.jl")
include("equality.jl")

end # module
