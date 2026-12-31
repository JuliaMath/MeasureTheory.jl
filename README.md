# MeasureTheory

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaMath.github.io/MeasureTheory.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaMath.github.io/MeasureTheory.jl/dev)
[![Build Status](https://github.com/JuliaMath/MeasureTheory.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/JuliaMath/MeasureTheory.jl/actions/workflows/ci.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaMath/MeasureTheory.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaMath/MeasureTheory.jl)
[![DOI](https://proceedings.juliacon.org/papers/10.21105/jcon.00092/status.svg)](https://doi.org/10.21105/jcon.00092)

Build statistical models in Julia by combining small pieces, then evaluate, simulate, and differentiate them.

## An example that grows

Suppose 60% of days are dry, and the rain on a wet day follows a gamma distribution:

```julia-repl
julia> using MeasureTheory

julia> rain = zero_inflate(Gamma(k = 2, σ = 3.0), 0.6);
```

Our rain gauge overflows at 10 mm, so on very wet days it just reads 10:

```julia-repl
julia> gauge = rain |> censor(0, 10);
```

Readings of exactly 0 or 10 now have a positive probability, and anything in between has a density. The same function handles both:

```julia-repl
julia> densityof(gauge, 0)
0.6

julia> densityof(gauge, 10)
0.061834921801904155

julia> densityof(gauge, 4.2)
0.046031433269099864
```

A week of independent readings is a power of that measure:

```julia-repl
julia> week = [0.0, 4.2, 0.0, 10.0, 0.0, 1.3, 0.0];

julia> logdensityof(gauge^7, week)
-11.189504653475293
```

If the gauge also fails on 10% of days, that's one more piece:

```julia-repl
julia> reading = gauge |> missing_at_random(0.1);

julia> logdensityof(reading^7, [0.0, 4.2, missing, 10.0, 0.0, 1.3, 0.0])
-13.613427216650306

julia> simulated = rand(reading^7);
```

To fit the model, make it a function of its parameters. Together with the data, that gives a likelihood. Install ForwardDiff to differentiate its log-density.

```julia-repl
julia> model((p, σ)) = (zero_inflate(Gamma(k = 2, σ = σ), p) |> censor(0, 10))^7;

julia> ℓ = likelihoodof(model, week);

julia> using ForwardDiff

julia> ForwardDiff.gradient(logdensityof(ℓ), [0.6, 3.0])
2-element Vector{Float64}:
 -0.8333333333333333
  0.13247863247863312
```

The [rain gauge page](https://juliamath.github.io/MeasureTheory.jl/dev/rain-gauge/) in the docs goes on to fit this model, add a prior, and use the result.

## Closed forms when they exist

Suppose we have three measurements from a normal distribution with unknown mean and variance. What can we predict about the next one?

Start with a [conjugate prior](https://juliamath.github.io/MeasureTheory.jl/dev/conjugate/). The `|` operator updates it with the data, giving us the posterior distribution `post` over the mean and variance.

```julia-repl
julia> prior = NormalInvChiSq(μ = 0.0, σ² = 1.0, κ = 1.0, ν = 2.0);

julia> post = prior | suffstat(iid(Normal()), [1.2, 0.7, 2.1])
NormalInvChiSq(μ = 1.0, σ² = 0.868, κ = 4.0, ν = 5.0)
```

`post ▷ Normal` gives the distribution of the next measurement. Imagine drawing parameters from `post`, then taking one more measurement from the corresponding normal distribution. Here MeasureTheory averages over `post` exactly and returns a Student's *t* distribution.

```julia-repl
julia> predictive = post ▷ Normal
StudentT(ν = 5.0, μ = 1.0, σ = 1.04163)
```

You can also write `mbind(Normal, post)`. To type `▷` in the Julia REPL, enter `\triangleright` and press Tab.

## What else is there?

- [Distributions](https://juliamath.github.io/MeasureTheory.jl/dev/distributions/), many with a choice of parameters: `Normal` takes a standard deviation `σ`, a precision `τ`, `logσ` and others
- [Ways to combine them](https://juliamath.github.io/MeasureTheory.jl/dev/combinators/): products, mixtures, truncation, order statistics, convolutions
- [Processes](https://juliamath.github.io/MeasureTheory.jl/dev/processes/), including Markov chains and autoregressive sequences
- [Bayesian nonparametrics](https://juliamath.github.io/MeasureTheory.jl/dev/nonparametrics/), such as Dirichlet and Pitman-Yor processes
- [Transforms](https://juliamath.github.io/MeasureTheory.jl/dev/vartransform/) between measures, and between parameters and unconstrained space
- [Faster log-densities](docs/src/staging.md) on this branch. Fit a growth model, reuse summaries across evaluations, and check the result against the original model.

## Why measures?

Real models are full of things that a single normalized density can't describe: improper priors, unnormalized posteriors, and values that are sometimes continuous and sometimes stuck at a point, like the gauge above. All of these are measures, so one small set of tools covers them. Our [JuliaCon paper](https://doi.org/10.21105/jcon.00092) explains the ideas.

## Installation

The experimental `cas` branch requires Julia 1.13 or later and the unreleased Metatheory 3. For an isolated environment, start Julia with `julia --project=.` in an empty directory, press `]` and run

```
pkg> add https://github.com/JuliaSymbolics/Metatheory.jl#ale/3.0
pkg> add https://github.com/JuliaMath/MeasureTheory.jl#cas
```

The gradient example also needs `add ForwardDiff`. See [the manual](https://juliamath.github.io/MeasureTheory.jl/dev/) for the other optional packages and [the upgrade guide](https://juliamath.github.io/MeasureTheory.jl/dev/#Upgrading-from-0.19) for changes since 0.19.

## Getting help

Ask questions in [#measuretheory on Zulip](https://julialang.zulipchat.com/#narrow/stream/259730-measuretheory.2Ejl), in `#measuretheory` on the [Julia Slack](https://julialang.org/slack/), or on [Discourse](https://discourse.julialang.org). Please report bugs in the [issue tracker](https://github.com/JuliaMath/MeasureTheory.jl/issues). We follow the [Julia community standards](https://julialang.org/community/standards/).

## Citing

If you use MeasureTheory in your research, please cite [the paper](https://doi.org/10.21105/jcon.00092). [`CITATION.bib`](CITATION.bib) has the BibTeX entry.

## Acknowledgments

Early development of MeasureTheory was supported by [Informative Prior](https://informativeprior.com/) and [PlantingSpace](https://planting.space).

## Stargazers over time

[![Stargazers over time](https://api.star-history.com/svg?repos=JuliaMath/MeasureTheory.jl&type=Date)](https://star-history.com/#JuliaMath/MeasureTheory.jl&Date)
