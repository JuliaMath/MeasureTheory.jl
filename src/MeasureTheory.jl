module MeasureTheory

using Random

using MeasureBase
using MLStyle
import TransformVariables
const TV = TransformVariables

using TransformVariables: asℝ₊, as𝕀, asℝ, transform

import Base

export TV
export transform

export AbstractMeasure
export Dirac
export Lebesgue
export ℝ
export ⊙
export TrivialMeasure
export Likelihood
export testvalue
export basekernel

using KeywordCalls
using ConstructionBase
using SpecialFunctions

import LogExpFunctions
using LogExpFunctions: logistic
import ChangesOfVariables
import InverseFunctions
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
    invsmf,
    massof,
    mspace_flatsize,
    mspace_elsize,
    mspace_ndims,
    rand_impl,
    batched_logdensityof_impl,
    preferred_stdmeasure,
    transport_to_std,
    transport_from_std,
    BoundedInts,
    CountingBase,
    GenContext,
    get_rng,
    get_precision,
    weightedmeasure,
    restrict

import Statistics
using Statistics: mean, var, std, cov
export mean, var, std, cov

using MeasureBase: likelihoodof
export likelihoodof

using StaticArraysCore

import PrettyPrinting

const Pretty = PrettyPrinting

using Reexport
@reexport using MeasureBase
import IfElse
using IfElse

using Static

export as
export insupportof

using MeasureBase:
    Returns, proxy, @useproxy, basemeasure_depth, LebesgueBase, logtwo, logπ, log2π, invπ
using ConstantRNGs

using DensityInterface

_xlogx(x::Number) = LogExpFunctions.xlogx(x)
_xlogx(x) = x * log(x)

_xlogy(x::Number, y::Number) = LogExpFunctions.xlogy(x, y)
_xlogy(x, y) = x * log(y)

_xlog1py(x::Number, y::Number) = LogExpFunctions.xlog1py(x, y)
_xlog1py(x, y) = x * log(1 + y)

_log1pexp(x::Real) = LogExpFunctions.log1pexp(x)
_log1pexp(x) = log(1 + exp(x))

using MeasureBase: Φ, Φinv
as(args...; kwargs...) = TV.as(args...; kwargs...)

include("consts.jl")
include("utils.jl")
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
include("parameterized/inverse-gamma.jl")
include("parameterized/bernoulli.jl")
include("parameterized/categorical.jl")
include("parameterized/poisson.jl")
include("parameterized/binomial.jl")
include("parameterized/multinomial.jl")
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

include("combinators/ifelse.jl")
include("combinators/decorators.jl")
include("combinators/orderstatistic.jl")

include("transforms/corrcholesky.jl")
include("transforms/ordered.jl")
include("transforms/psdmatrix.jl")

include("parameterized/mvstudentt.jl")
include("parameterized/dirichlet-multinomial.jl")
include("parameterized/wishart.jl")

include("parameterized.jl")
include("parameterized/pairwise/normal_normal.jl")
include("parameterized/pairwise/convolutions.jl")

include("nonparametrics/sequences.jl")
include("nonparametrics/iid.jl")
include("nonparametrics/counts.jl")
include("nonparametrics/suffstats.jl")
include("nonparametrics/sticks.jl")
include("nonparametrics/processes.jl")

end # module
