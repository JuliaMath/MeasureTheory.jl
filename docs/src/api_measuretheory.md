```@meta
CurrentModule = MeasureTheory
```

# MeasureTheory API

## Parameterized Distributions API

```@autodocs
Modules = [MeasureTheory]
Pages = [
    "parameterized/arcsine.jl",
    "parameterized/bernoulli.jl",
    "parameterized/beta.jl",
    "parameterized/betabinomial.jl",
    "parameterized/betaprime.jl",
    "parameterized/binomial.jl",
    "parameterized/categorical.jl",
    "parameterized/cauchy.jl",
    "parameterized/chisq.jl",
    "parameterized/compound-normal.jl",
    "parameterized/dirichlet.jl",
    "parameterized/dirichlet-multinomial.jl",
    "parameterized/discrete-laplace.jl",
    "parameterized/discrete-uniform.jl",
    "parameterized/exponential.jl",
    "parameterized/frechet.jl",
    "parameterized/gamma.jl",
    "parameterized/generalized-normal.jl",
    "parameterized/geometric.jl",
    "parameterized/gumbel.jl",
    "parameterized/hypergeometric.jl",
    "parameterized/inverse-gamma.jl",
    "parameterized/inverse-gaussian.jl",
    "parameterized/kumaraswamy.jl",
    "parameterized/laplace.jl",
    "parameterized/lkj-cholesky.jl",
    "parameterized/logistic.jl",
    "parameterized/logitnormal.jl",
    "parameterized/loglogistic.jl",
    "parameterized/lognormal.jl",
    "parameterized/multinomial.jl",
    "parameterized/mvnormal.jl",
    "parameterized/mvstudentt.jl",
    "parameterized/negativebinomial.jl",
    "parameterized/normal.jl",
    "parameterized/normal-invchisq.jl",
    "parameterized/pareto.jl",
    "parameterized/poisson.jl",
    "parameterized/rayleigh.jl",
    "parameterized/scaled-invchisq.jl",
    "parameterized/skellam.jl",
    "parameterized/skewnormal.jl",
    "parameterized/snedecorf.jl",
    "parameterized/studentt.jl",
    "parameterized/triangular.jl",
    "parameterized/uniform.jl",
    "parameterized/vonmises.jl",
    "parameterized/weibull.jl",
    "parameterized/wishart.jl",
    "scalefree.jl",
    "distributions.jl",
]
```

## Combinators & Decorators API

```@autodocs
Modules = [MeasureTheory]
Pages = [
    "combinators/for.jl",
    "combinators/affine.jl",
    "combinators/affine-transform.jl",
    "combinators/subspace-lebesgue.jl",
    "combinators/convolve.jl",
    "combinators/weighted.jl",
    "combinators/ifelse.jl",
    "combinators/decorators.jl",
    "combinators/sorted.jl",
    "combinators/orderstatistic.jl",
]
```

## Transforms API

```@autodocs
Modules = [MeasureTheory]
Pages = [
    "MeasureTheory.jl",
    "const.jl",
    "combinators/transforms.jl",
    "transforms/corrcholesky.jl",
    "transforms/ordered.jl",
    "transforms/psdmatrix.jl",
    "parameterized.jl",
]
```

## Sequential & Projective Processes API

```@autodocs
Modules = [MeasureTheory]
Pages = ["combinators/chain.jl"]
```

## Bayesian Nonparametrics & Sufficient Statistics API

```@autodocs
Modules = [MeasureTheory]
Pages = [
    "nonparametrics/sequences.jl",
    "nonparametrics/iid.jl",
    "nonparametrics/counts.jl",
    "nonparametrics/suffstats.jl",
    "nonparametrics/sticks.jl",
    "nonparametrics/processes.jl",
]
```

## Declaring New Families

See [Adding a New Measure](@ref) for an example.

```@autodocs
Modules = [MeasureTheory]
Pages = ["macros.jl"]
```

```@docs
@delegate
cdfrule
fromsource
tosource
foldedtails
fromfolded
tails
fromtails
Level
quantile_guess
skew_step
pmf_ratio
tologit
solve_logit
support_ends
valid_params
is_variate
describe_variate
locationof
scaleof
with_scale
with_prob
standard_moments
standard_folded_mean
sampler
```

## Implementation notes

These internal helpers explain how the families share computations. Their signatures may change between releases.

### Array parameters and draws

```@autodocs
Modules = [MeasureTheory]
Pages = [
    "parameterized/summarized.jl",
    "parameterized/scatter.jl",
    "parameterized/weights.jl",
    "samplers.jl",
]
```

### Numerical routines

```@autodocs
Modules = [MeasureTheory]
Pages = [
    "parameterized/incomplete-gamma-beta.jl",
    "parameterized/pairwise/convolutions.jl",
    "utils.jl",
]
```

```@docs
_numtype
_fits_space
_loggamma_curvature
_first_integer
_exact_quantile
```
