```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# MeasureTheory.jl

`MeasureTheory.jl` is a Julia library for constructing, transforming, and reasoning about measures, probability distributions, and stochastic processes. Built on [`MeasureBase.jl`](https://github.com/JuliaMath/MeasureBase.jl), it provides composable primitives for Bayesian inference, probabilistic programming, and statistical computing.

## Why Measures Instead of Just Distributions?

A probability distribution (as in `Distributions.jl`) carries the invariant that its total mass integrates or sums to `1`. Statistical models almost always produce a normalized probability distribution *at the end*, yet enforcing normalization at every intermediate step introduces both mathematical friction and runtime overhead:

- **Unnormalized densities and improper priors**: Bayesian models routinely combine improper reference priors ([`Lebesgue`](@ref), [`ScaleFree`](@ref)), likelihood factors ([`Likelihood`](@ref)), and weighted components (`weightedmeasure`) whose normalization constant is intractable or unnecessary during MCMC and optimization.
- **Explicit base measures**: Every measure defines its kernel log-density `logdensity_def(μ, x)` relative to an explicit reference [`basemeasure`](@ref)`(μ)`. Constant normalization terms live in `basemeasure(μ)` so inner-loop evaluations can omit them when taking density ratios, while `logdensityof(μ, x)` (from `DensityInterface.jl`) evaluates the root-relative log-density—accumulating all base-measure weights down to `rootmeasure(μ)` (`LebesgueBase()`, `CountingBase()`, `Lebesgue(StdSimplex(k))`, `SubspaceLebesgue`, etc., coinciding with the conventional log-PDF or log-PMF when `μ` is a probability measure on canonical Lebesgue or counting root)—and `logdensity_rel(μ, ν, x)` computes exact Radon-Nikodym log-derivatives $\log \frac{d\mu}{d\nu}(x)$.
- **Mixed continuous and discrete measures**: Real-world data often mixes continuous densities with point masses or missingness—such as zero-inflated outcomes ([`zero_inflate`](@ref)), boundary-clamped sensors ([`censor`](@ref)), and dropout ([`missing_at_random`](@ref)). `MeasureTheory.jl` represents these cleanly via `MeasureJoin` reference measures without ad-hoc case splitting.
- **Multiple compile-time parameterizations**: Distributions encode their active parameter names in the type (`Normal(μ = 0.0, σ = 2.0)` vs. `Normal(μ = 0.0, τ = 0.25)` vs. `Normal(μ = 0.0, logσ = log(2.0))`), dispatching directly to the most accurate and efficient formula for that parameterization.

## Installation

From the Julia Pkg REPL (`]`):

```julia
pkg> add MeasureTheory
```

To keep the core package lightweight, optional ecosystem integrations are provided as Julia package extensions activated automatically when the corresponding package is loaded:
- `import TransformVariables as TV`: variate and parameter space bijections ([`as`](@ref), [`asparams`](@ref), [`tvtransform`](@ref), [`CorrCholesky`](@ref), [`Ordered`](@ref), [`PSDMatrix`](@ref); using `import` avoids colliding with `MeasureTheory`'s exported `as` and `inverse`).
- `import Distributions as Dists`: [`distproxy`](@ref) conversion to `Distributions.jl` and `iid(::Distribution, dims...)` (using `import` avoids colliding with distribution names such as `Normal` or `Beta`).
- `using ForwardDiff`: exact analytical `ForwardDiff.Dual` rules across special functions, cumulative mass functions, and transports.
- `using InfiniteArrays`: `ℵ₀`-sized array axes and `μ^ℵ₀` power syntax for lazy infinite nonparametric sequences:

```julia
using MeasureTheory, InfiniteArrays
```

## Quickstart

```jldoctest
julia> using MeasureTheory

julia> d_sd = Normal(μ = 1.5, σ = 2.0)
Normal(μ = 1.5, σ = 2.0)

julia> d_prec = Normal(μ = 1.5, τ = 0.25)
Normal(μ = 1.5, τ = 0.25)

julia> densityof(d_sd, 1.5)
0.19947114020071635

julia> logdensityof(d_sd, 2.5) ≈ logdensityof(d_prec, 2.5)
true

julia> round(logdensity_rel(Normal(1.0, 1.0), Normal(0.0, 1.0), 0.5); digits = 4)
0.0
```

### Composing Products, Indexing with `For`, and Mixed Decorators

```jldoctest
julia> model = For(1:3) do j
           zero_inflate(Exponential(λ = j), 0.2)
       end;

julia> insupportof(model, [0.0, 0.5, 0.0])
true

julia> round(logdensityof(zero_inflate(Normal(), 0.25), 0.0); digits = 6) == round(log(0.25); digits = 6)
true
```

### Conjugate Conditioning (`|`) and Marginalization (`▷`)

`MeasureTheory.jl` integrates sufficient statistics, Bayesian conditioning (`|`), and analytical marginalization (`▷` / `mbind`):

```jldoctest
julia> prior = NormalInvChiSq(μ = 0.0, σ² = 1.0, κ = 1.0, ν = 2.0);

julia> s = suffstat(iid(Normal()), [1.2, 0.7, 2.1]);

julia> post = prior | s
NormalInvChiSq(μ = 1.0, σ² = 0.868, κ = 4.0, ν = 5.0)

julia> post ▷ Normal
StudentT(ν = 5.0, μ = 1.0, σ = 1.04163)
```

### Bayesian Nonparametrics

Stick-breaking processes, Dirichlet and Pitman-Yor processes, and marginalized infinite mixtures work with the same measure interface:

```jldoctest
julia> dp = DirichletProcess(2.0);

julia> round(expected_distinct(dp, 10); digits = 4)
4.0398

julia> pred = (StickBreaking(2.0) | getcounts([1, 2, 1, 1])) ▷ StickBreakingDiscrete;

julia> exp(logdensityof(pred, 1)) ≈ 4 / 7
true
```

## Documentation Guide

- **Manual**
  - [Standardized Metavariables](@ref): Consistent parameter naming conventions (`μ`, `σ`, `λ`, `ϕ`, `ν`, `p`/`logitp`/`probitp`) across distribution families.
  - [Parameterized Distributions](@ref): Flexible parameterizations, `@kwalias` aliases, single-parameter `Beta` specializations, multivariate/matrix families, and batched evaluation.
  - [Combinators & Decorators](@ref): `For`, power and product measures, `Sorted` order statistics, mixtures, outlier contamination, zero-inflation, `MissingAtRandom`, `truncated` vs. `censor`, and closed-form `convolve`.
  - [Sequential & Projective Processes](@ref): `MarkovChain`, `Autoregressive`, `interpolate_kernels`, and Kolmogorov-consistent infinite processes (`InfiniteIID`, `InfiniteGaussianProcess`, `project_finite`).
  - [Bayesian Nonparametrics & Sufficient Statistics](@ref): Unit power-law `Beta(α = α)`, lazy infinite sequences, `iid` cylinder measures, `StickBreaking` ($\mathrm{GEM}(\alpha, d)$), sample-and-search `StickBreakingDiscrete`, marginalized predictives, `DirichletProcess`, `PitmanYorProcess`, `MixtureProcess`, and online sufficient statistics.
- **Tutorials & Theory**
  - [Affine Transformations](@ref): Cholesky scale `(μ, σ)` vs. Cholesky precision `(μ, λ)`, `AffineTransform`, `AffinePushfwd`, and affine subspace embeddings (`SubspaceLebesgue`).
  - [Variate & Parameter Transforms](@ref): Measure-to-measure `transport_to` maps and `TransformVariables.jl` bijections (`as`, `asparams`, `tvtransform`).
  - [Adding a New Measure](@ref): Implementing custom `ParameterizedMeasure` and `PrimitiveMeasure` types and testing against the `MeasureBase.Interface` suite.
- **Reference & Background**
  - [MeasureTheory API](@ref) and [MeasureBase API](@ref)
  - Background paper: [Applied Measure Theory for Probabilistic Modeling (JuliaCon Proceedings, 2022)](https://doi.org/10.21105/jcon.00092)
