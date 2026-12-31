```@meta
CurrentModule = MeasureTheory
```

# MeasureTheory.jl

With MeasureTheory, you build statistical models by combining small pieces. Then you can evaluate them, draw from them, and differentiate them.

Here is a first model, for the time that customers spend on hold. Most of them get through within a few minutes, but 30% don't have to wait at all:

```jldoctest home
julia> using MeasureTheory

julia> hold = Gamma(k = 2, σ = 1.5) |> zero_inflate(0.3);
```

There's a positive probability for exactly zero, and a density for everything above. The same function gives you either one:

```jldoctest home
julia> densityof(hold, 0), densityof(hold, 2.5)
(0.3, 0.146903246651437)
```

A power describes independent draws, so this is the log-density of five waiting times:

```jldoctest home
julia> logdensityof(hold^5, [0.0, 2.5, 4.1, 0.0, 1.8])
-8.595696718630519
```

If you don't know the parameters, write a function of them. With data, it becomes a likelihood, and with a prior, that becomes a posterior:

```jldoctest home
julia> model(θ) = (Gamma(k = 2, σ = θ.σ) |> zero_inflate(θ.p))^5;

julia> ℓ = likelihoodof(model, [0.0, 2.5, 4.1, 0.0, 1.8]);

julia> prior = productmeasure((p = Beta(2.0, 2.0), σ = Exponential(2.0)));

julia> posterior = mintegrate(ℓ, prior);

julia> logdensityof(posterior, (p = 0.3, σ = 1.5))
-9.807732178227077
```

From here, you can pass `logdensityof(posterior)` to an optimizer or a sampler.

## Installation

The experimental `cas` branch requires Julia 1.13 or later and the unreleased Metatheory 3. For an isolated environment, start Julia with `julia --project=.` in an empty directory, press `]` and run

```
pkg> add https://github.com/JuliaSymbolics/Metatheory.jl#ale/3.0
pkg> add https://github.com/JuliaMath/MeasureTheory.jl#cas
```

Examples that use additional packages require those packages in your environment. For example, run `add ForwardDiff` to follow [the rain gauge example](@ref "Example: A Rain Gauge"). See [Working with other packages](@ref) for the available extensions.

## Upgrading from 0.19

Version 0.20 uses MeasureBase 0.15. The following changes affect common model code.

| In 0.19 | In 0.20 |
|:---|:---|
| `prior ⊙ ℓ` for a likelihood `ℓ` | `mintegrate(ℓ, prior)` gives the unnormalized posterior. The operator `ν ⊙ f` now pulls a measure back along a function. |
| `params(d)` | `paramsof(d)` retrieves the parameters of a family. |
| `insupport(d, x)` | `insupportof(d, x)` tests whether the value is in the support. |
| `Chain(transition, initial)` for a trajectory | Use `markov_chain(transition, initial)` for a replayable infinite path. Add `n` for a finite trajectory of `n` values, including the initial one. See [Markov chains](@ref). |
| `TV` and `transform` from MeasureTheory | Install TransformVariables, then use `import TransformVariables as TV` and `TV.transform(t, z)`. |

If you used `NegativeBinomial(r, p)`, check whether you relied on its density or on its old sampler. In 0.19 the two used opposite conventions for `p`. Both now use the probability of the event being counted, as in the old density. To reproduce the old sampler's distribution, use `NegativeBinomial(r, 1 - p)`.

```jldoctest home
julia> mean(NegativeBinomial(2.0, 0.75))
6.0

julia> paramsof(Normal(1.0, 2.0))
(μ = 1.0, σ = 2.0)
```

## Why measures?

A measure assigns a size to sets of possible values. A probability distribution is a measure with a total size of 1. MeasureTheory works with both, because on the way to a distribution, you often meet something more general:

- **Things without a total of 1.** The `posterior` above is one of them. To normalize it, you'd need an integral that's hard to compute, and an optimizer or sampler doesn't need it. Some priors, like [`Lebesgue`](@ref), even have an infinite total mass:

  ```jldoctest home
  julia> massof(Lebesgue()) == Inf
  true

  julia> logdensityof(3 * Normal(), 0.0) - logdensityof(Normal(), 0.0) ≈ log(3)
  true
  ```

- **Things that are neither discrete nor continuous**, like `hold`. As measures, they're nothing special.

- **Densities relative to something else.** Every density is relative to another measure, usually length or a count. You can choose a different one. [`logdensity_rel`](@ref) compares two measures directly, and doesn't compute the parts that they have in common:

  ```jldoctest home
  julia> logdensity_rel(Normal(1.0, 2.0), Normal(0.0, 2.0), 3.0)
  0.625
  ```

Our paper [Applied Measure Theory for Probabilistic Modeling](https://doi.org/10.21105/jcon.00092) has the background.

## What you can do with a measure

| Function | Result |
|:---|:---|
| `logdensityof(μ, x)`, `densityof(μ, x)` | log-density and density at `x` |
| `logdensity_rel(μ, ν, x)` | log-density relative to another measure |
| `rand(μ)`, `rand(μ^n)` | one draw, or `n` of them |
| `mean(μ)`, `var(μ)`, `std(μ)` | moments, if they have a formula |
| `smf(μ, x)` | [Stieltjes measure function](@ref smf) at `x` (usually the CDF for a probability distribution) |
| `smf(μ, a, b)` | mass of `(a, b]` for `a ≤ b` |
| `csmf(μ, x)` | mass above `x` for a finite measure |
| `invsmf(μ, p)` | generalized inverse of `smf` (the quantile for a CDF) |
| `insupportof(μ, x)` | is `x` possible? |
| `massof(μ)` | total mass |

If `x` isn't possible, its density is zero, and the log-density is `-Inf`. If it isn't even the right kind of value, like a vector for `Normal()`, that's an error.

## Where to go next

**To see a whole analysis**, read [the rain gauge example](@ref "Example: A Rain Gauge"). It fits a model, adds a prior, and then adapts it to a broken instrument.

**To build your own models:**

- [Parameterized Distributions](@ref) lists the families that are available.
- [Parameter Names](@ref) explains what `σ`, `λ` or `ϕ` mean, and how to use other ones.
- [Combining Measures](@ref) is about products, mixtures, truncation, sums, and more.
- [Sequences and Processes](@ref) has Markov chains, autoregressive models and Gaussian processes.
- [Affine Transformations](@ref) covers shifts and scales, and multivariate normal distributions.
- [Adding a New Measure](@ref) shows how to define a family of your own.

**To fit them:**

- [Conjugate Updates](@ref) have exact answers.
- [Transforms](@ref) take you from real numbers to parameters, for samplers and optimizers.
- [Bayesian Nonparametrics](@ref) is for models that grow with the data, for example with an unknown number of clusters.

## Working with other packages

Some features become available when you load another package:

| Package | What it adds |
|:---|:---|
| [ForwardDiff](https://github.com/JuliaDiff/ForwardDiff.jl) | automatic differentiation of densities, cumulative probabilities and quantiles |
| [TransformVariables](https://github.com/tpapp/TransformVariables.jl) | [`as`](@ref) and [`asparams`](@ref), see [Transforms](@ref) |
| [Distributions](https://github.com/JuliaStats/Distributions.jl) | [`distproxy`](@ref) converts a measure to a distribution |
| [InfiniteArrays](https://github.com/JuliaArrays/InfiniteArrays.jl) | infinite sequences with `μ^ℵ₀` |

Distributions and TransformVariables export some of the same names as MeasureTheory. To avoid conflicts, load them with `import Distributions as Dists` and `import TransformVariables as TV`.

MeasureTheory is built on [MeasureBase](https://github.com/JuliaMath/MeasureBase.jl), which defines the interface and the basic combinators. You don't need to load it separately.
