```@meta
CurrentModule = MeasureTheory
```

# Parameterized Distributions

This page shows what you can do with a family like `Normal` or `Gamma`, how to choose its parameters, and lists all families.

## An example: batteries

A certain battery lasts five years on average, with a standard deviation of two years. Lifetimes can't be negative, so let's use a [`Gamma`](@ref). One way to give its parameters is the mean `μ`, and the variance relative to the squared mean, `ϕ`:

```jldoctest batteries
julia> using MeasureTheory, Statistics

julia> battery = Gamma(μ = 5.0, ϕ = (2 / 5)^2);

julia> mean(battery), std(battery)
(5.0, 2.0000000000000004)
```

What fraction of batteries fail within the two-year warranty? How long does it take for 90% to fail?

[`smf`](@ref) evaluates the _Stieltjes measure function_, which generalizes the cumulative distribution function (CDF). For this `Gamma` distribution, the CDF `smf(battery, t)` gives the probability of failure by year `t`. [`invsmf`](@ref) gives the corresponding quantile.

```jldoctest batteries
julia> smf(battery, 2)
0.03241820847864817

julia> invsmf(battery, 0.9)
7.672805801492002
```

For `a ≤ b`, `smf(μ, a, b)` gives the mass of the interval `(a, b]`. It excludes `a` and includes `b`, which matters when either endpoint has positive mass. Here we use it to find the probability of failure between years four and six. We use [`csmf`](@ref) to find the probability of lasting more than ten years.

```jldoctest batteries
julia> smf(battery, 4, 6)
0.3824159079848647

julia> csmf(battery, 10)
0.018592856552042406
```

The density and draws work as for all measures. `battery^1000` is the measure of 1000 independent lifetimes:

```jldoctest batteries
julia> densityof(battery, 5)
0.19683140063936067

julia> lifetimes = rand(battery^1000);

julia> logdensityof(battery^1000, lifetimes) ≈ sum(logdensityof(battery), lifetimes)
true
```

## Choosing the parameters

Most families accept several sets of parameters. For `Gamma`, you can pair the shape `k` with either a scale `σ` or its reciprocal, the rate `λ`.

```jldoctest batteries
julia> shape_and_rate = Gamma(k = 6.25, λ = 1.25);

julia> shape_and_scale = Gamma(6.25, 0.8)
Gamma(k = 6.25, σ = 0.8)

julia> smf(shape_and_rate, 2) ≈ smf(shape_and_scale, 2) ≈ smf(battery, 2)
true
```

Which ones are best depends on the model:

- A scale, as in `Normal(μ, σ)`, is easy to understand, because it has the same unit as the data.
- A precision, as in `Normal(μ = μ, τ = τ)`, has a `Gamma` as its [conjugate prior](@ref "Conjugate Updates").
- A log-scale `logσ`, a log-rate `logλ`, or log-odds `logitp` can be any real number. These often let a regression or optimizer work directly on the scale of its output.
- Without parameters, as in `Normal()`, there's nothing to multiply or divide by, so it's a bit faster.

Julia uses the parameter names to choose the formula for a family. [Parameter Names](@ref) explains the usual conventions and the exceptions. Many families accept longer names too.

```jldoctest batteries
julia> Normal(mean = 1.0, var = 4.0) === Normal(μ = 1.0, σ² = 4.0)
true

julia> StudentT(df = 4, location = 1.0, scale = 2.0) === StudentT(ν = 4, μ = 1.0, σ = 2.0)
true
```

### Valid inputs

Keep the parameters in the domain given by the family's docstring. A successful constructor call alone doesn't guarantee that the parameters are valid. Some checks happen on construction, such as the factorization of a covariance matrix. Others happen when you draw. Outside the parameter domain, a density or CDF can throw an error or return an unreliable value, even a finite one. For optimization, use [Transforms](@ref) to keep parameters in their domains.

For a valid distribution, a point outside the support has zero density. For instance, a negative lifetime is impossible under `battery`.

```jldoctest batteries
julia> insupportof(battery, -1.0), logdensityof(battery, -1.0)
(false, -Inf)
```

## Very small probabilities

Far out in a tail, a probability can be so close to 1 that a `Float64` can't hold the difference, or so small that it's rounded to 0. Using a tail or its logarithm directly avoids many such losses. The functions `smf`, `csmf`, `logsmf` and `logcsmf` have corresponding inverses `invsmf`, `invcsmf`, `invlogsmf` and `invlogcsmf`.

```jldoctest batteries
julia> 1 - smf(battery, 40)
9.992007221626409e-16

julia> csmf(battery, 40)
9.663083144681934e-16

julia> logcsmf(battery, 1000)
-1217.7781796661031

julia> invlogcsmf(battery, -1000)
824.9700568034732
```

For continuous families that use the incomplete gamma or beta functions, such as `Gamma`, `Beta` and `StudentT`, parts of the CDF and quantile calculation use `Float64`. A `BigFloat` result can therefore have only double precision.

MeasureTheory doesn't implement `smf` for [`VonMises`](@ref) or [`Skellam`](@ref).

## Vectors

The parameters of [`MvNormal`](@ref) can be the covariance matrix `Σ`, its inverse `Λ`, or a factor `σ` or `λ` with `Σ == σ * σ'` and `Λ == λ' * λ`. With a factor, there's less to compute. `Σ` and `Λ` can also be `Cholesky` factorizations. For a matrix, that's computed once, when you make the measure:

```jldoctest batteries
julia> using LinearAlgebra

julia> S = [2.0 0.6; 0.6 0.9];

julia> d = MvNormal(μ = [1.0, -1.0], Σ = S);

julia> logdensityof(d, [1.7, -0.2])
-2.3844347343144117

julia> d2 = MvNormal(μ = [1.0, -1.0], σ = cholesky(S).L);

julia> logdensityof(d2, [1.7, -0.2]) ≈ logdensityof(d, [1.7, -0.2])
true
```

[`MvStudentT`](@ref), [`Wishart`](@ref) and [`InverseWishart`](@ref) accept the same matrix keywords. In every family `Σ == σ * σ'`, but only in `MvNormal` is it the covariance. For example, the covariance of a multivariate Student's t with `ν > 2` is `ν / (ν - 2) * Σ`.

!!! warning "Matrix or factor?"
    The positional forms `MvNormal(μ, σ)` and `MvStudentT(ν, μ, σ)` take a **factor**. The forms `Wishart(ν, Σ)` and `InverseWishart(ν, Σ)` take a **matrix**. In Distributions.jl, `MvNormal(μ, Σ)` takes a covariance matrix. To pass that same matrix here, write `MvNormal(μ = μ, Σ = Σ)`.

For a common mean, equal variances and the same positive correlation between all pairs, [`CompoundNormal`](@ref) works without a matrix. In `CompoundNormal(μ, τ, σ, n)` the `n` coordinates share a random shift with standard deviation `τ`. Each also has independent noise with standard deviation `σ`. The variance of one coordinate is `τ^2 + σ^2` and the covariance of two different coordinates is `τ^2`.

### Reusing array parameters

Keep array parameters unchanged while you use a measure. To avoid repeating work, constructors can store a reference to the original array along with a summary such as a Cholesky factor or a sum of weights. Changing the array can make the summary stale. If you'll reuse a buffer, pass a copy, as in `Categorical(copy(weights))`. Construct a new measure when the parameters change.

## Many points at once

`logdensities(d, X)` computes the log-densities of an array of points. It can reuse computations that are common to all points.

```jldoctest batteries
julia> logdensities(battery, [1.0, 5.0, 10.0])
3-element Vector{Float64}:
 -5.074956791276417
 -1.6254077509973914
 -4.236385053057679
```

For a measure of vectors, each column of a matrix is a point:

```jldoctest batteries
julia> X = [1.2 1.7 0.1; -0.7 -0.2 0.4];

julia> logdensities(d, X)
3-element Vector{Float64}:
 -2.0701986232033005
 -2.3844347343144117
 -4.15943473431441
```

## Improper measures

A prior doesn't have to be a probability distribution:

- `Lebesgue(ℝ)` is flat on the real numbers. Its log-density is zero everywhere.
- [`ScaleFree`](@ref)`()` has the density `1 / σ` for `σ > 0`. It says nothing about the unit of `σ`.

This is a usual prior for the mean and the standard deviation, if you don't want to prefer any values:

```jldoctest batteries
julia> prior = productmeasure((μ = Lebesgue(ℝ), σ = ScaleFree()));

julia> logdensityof(prior, (μ = 12.0, σ = 2.0)) ≈ -log(2.0)
true
```

Lebesgue measure on the real line has infinite mass. For this measure, `smf` uses `F(x) = x`. The same interval `(4, 6]` that gave a probability for the battery now gives a length.

```jldoctest batteries
julia> smf(Lebesgue(ℝ), 4, 6)
2
```

In general, the mass of `(a, b]` is `F(b) - F(a)`. Adding a constant to `F` leaves every interval mass unchanged. For a probability measure on the real line, the CDF is the choice of `F` that tends to zero as `x` tends to `-∞`.

`Dirac(x)` puts all its mass at a single point, `x`.

## Distributions.jl

You can also use the distributions of [Distributions.jl](https://github.com/JuliaStats/Distributions.jl). `asmeasure(dist)` makes a measure from any of them, and [`distproxy`](@ref)`(d)` gives the distribution for a measure:

```jldoctest batteries
julia> import Distributions as Dists

julia> distproxy(battery)
Gamma distribution
Parameters:
  α = 6.249999999999999
  θ = 0.8000000000000002

julia> d = asmeasure(Dists.Normal(1.0, 2.0));

julia> logdensityof(d, 0.5) ≈ logdensityof(Normal(1.0, 2.0), 0.5)
true
```

## All families

These tables list the standard keyword forms, such as `Normal(μ = 1.0, τ = 4.0)`. Follow a family's link for positional arguments, aliases and older forms such as `InverseGamma(shape = 2.0)`. For `StickBreakingDiscrete` and `StickBreakingPredictive`, see [Bayesian Nonparametrics](@ref).

### Continuous

| Measure | Support | Parameters |
|:---|:---|:---|
| [`Normal`](@ref) | $\mathbb{R}$ | `()`, `(μ)`, `(σ)`, `(λ)`, `(σ²)`, `(τ)`, `(μ, σ)`, `(μ, λ)`, `(μ, σ²)`, `(μ, τ)`, `(μ, logσ)` |
| [`StudentT`](@ref) | $\mathbb{R}$ | `(ν)`, `(ν, μ)`, `(ν, σ)`, `(ν, λ)`, `(ν, μ, σ)`, `(ν, μ, λ)` |
| [`Cauchy`](@ref) | $\mathbb{R}$ | `()`, `(μ)`, `(σ)`, `(λ)`, `(μ, σ)`, `(μ, λ)` |
| [`Laplace`](@ref) | $\mathbb{R}$ | `()`, `(μ)`, `(σ)`, `(λ)`, `(μ, σ)`, `(μ, λ)` |
| [`Logistic`](@ref) | $\mathbb{R}$ | `()`, `(μ)`, `(σ)`, `(λ)`, `(μ, σ)`, `(μ, λ)` |
| [`GeneralizedNormal`](@ref) | $\mathbb{R}$ | `(β)`, `(β, μ)`, `(β, σ)`, `(β, λ)`, `(μ, σ, β)`, `(μ, λ, β)` |
| [`SkewNormal`](@ref) | $\mathbb{R}$ | `()`, `(α)`, `(μ, α)`, `(σ, α)`, `(λ, α)`, `(μ, σ, α)`, `(μ, λ, α)` |
| [`Gumbel`](@ref) | $\mathbb{R}$ | `()`, `(μ)`, `(β)`, `(μ, β)` |
| [`Uniform`](@ref) | $[a, b]$, by default $[0, 1]$ | `()`, `(a, b)` |
| [`Arcsine`](@ref) | $(a, b)$, by default $(0, 1)$ | `()`, `(a, b)` |
| [`TriangularDist`](@ref) | $(a, b)$ plus the mode $c$, by default $(0, 1)$ | `()`, `(a, b)`, `(a, b, c)` |
| [`Kumaraswamy`](@ref) | $(0, 1)$ | `(α, β)` |
| [`LogitNormal`](@ref) | $(0, 1)$ | `()`, `(μ_logit)`, `(σ_logit)`, `(μ_logit, σ_logit)`, `(μ_logit, λ_logit)`, `(μ_logit, σ²_logit)`, `(μ_logit, τ_logit)`, `(μ_logit, logσ_logit)` |
| [`Beta`](@ref) | $[0, 1]$ | `()`, `(α)`, `(β)`, `(α, β)`, `(μ, ν)`, `(logitμ, ν)` |
| [`BetaPrime`](@ref) | $(0, \infty)$ | `(α, β)`, `(μ, ν)` |
| [`Gamma`](@ref) | $(0, \infty)$ | `()`, `(k)`, `(k, σ)`, `(k, λ)`, `(k, logσ)`, `(k, logλ)`, `(μ, ϕ)` |
| [`InverseGamma`](@ref) | $(0, \infty)$ | `()`, `(k)`, `(k, σ)`, `(k, λ)`, `(k, logσ)`, `(k, logλ)`, `(μ, ϕ)` |
| [`ChiSq`](@ref) | $(0, \infty)$ | `(ν)` |
| [`InvChiSq`](@ref) | $(0, \infty)$ | `(ν)` |
| [`Chi`](@ref) | $(0, \infty)$ | `(ν)` |
| [`ScaledInvChiSq`](@ref) | $(0, \infty)$ | `(ν, s²)` |
| [`Exponential`](@ref) | $[0, \infty)$ | `()`, `(β)`, `(λ)`, `(logβ)`, `(logλ)` |
| [`Weibull`](@ref) | $(0, \infty)$ | `()`, `(k)`, `(k, σ)`, `(k, λ)`, `(k, logσ)`, `(k, logλ)` |
| [`Rayleigh`](@ref) | $(0, \infty)$ | `()`, `(σ)`, `(λ)` |
| [`LogNormal`](@ref) | $(0, \infty)$ | `()`, `(μ_log)`, `(σ_log)`, `(μ_log, σ_log)`, `(μ_log, λ_log)`, `(μ_log, σ²_log)`, `(μ_log, τ_log)`, `(μ_log, logσ_log)`, `(μ, ϕ)` |
| [`LogLogistic`](@ref) | $(0, \infty)$ | `()`, `(k)`, `(k, σ)`, `(k, λ)` |
| [`InverseGaussian`](@ref) | $(0, \infty)$ | `()`, `(μ)`, `(μ, λ)`, `(μ, ϕ)` |
| [`Pareto`](@ref) | $[a, \infty)$, by default $[1, \infty)$ | `()`, `(k)`, `(k, a)` |
| [`Lomax`](@ref) | $[0, \infty)$ | `()`, `(k)`, `(k, σ)`, `(k, λ)` |
| [`Frechet`](@ref) | $(\mu, \infty)$, by default $(0, \infty)$ | `()`, `(k)`, `(k, σ)`, `(k, λ)`, `(k, μ, σ)` |
| [`SnedecorF`](@ref) | $(0, \infty)$ | `(ν1, ν2)` |
| [`VonMises`](@ref) | $[\mu - \pi, \mu + \pi]$ | `()`, `(κ)`, `(μ, κ)` |

For `TriangularDist(a, b, c)` an endpoint has zero density unless it is the mode `c`. For `VonMises`, `var` is the circular variance, a dimensionless measure of dispersion between 0 and 1. Its square root is `std`.

The measures `HalfNormal`, `HalfStudentT`, `HalfCauchy`, `HalfLaplace`, `HalfLogistic` and `HalfGeneralizedNormal` are these families folded at zero, on $[0, \infty)$. They accept the same parameters, except `μ`. `Fisk` is another name for [`LogLogistic`](@ref).

### Discrete

In `Geometric(p)` and `NegativeBinomial(r, p)`, `p` is the probability of the event you count. A larger `p` gives a larger expected count. Distributions.jl uses the probability of stopping, so its corresponding parameter is `1 - p`.

| Measure | Support | Parameters |
|:---|:---|:---|
| [`Bernoulli`](@ref) | `false`, `true` | `()`, `(p)`, `(logitp)`, `(probitp)` |
| [`Binomial`](@ref) | $0, …, n$ | `()`, `(n, p)`, `(n, logitp)`, `(n, probitp)` |
| [`BetaBinomial`](@ref) | $0, …, n$ | `(n, α, β)`, `(n, μ, ν)`, `(n, logitμ, ν)` |
| [`Categorical`](@ref) | $1, …, K$ | `(p)`, `(logp)` |
| [`DiscreteUniform`](@ref) | $a, …, b$, by default $1, …, b$ | `(b)`, `(a, b)` |
| [`Geometric`](@ref) | $0, 1, 2, …$ | `()`, `(p)`, `(logitp)`, `(probitp)`, `(μ)`, `(logμ)` |
| [`Poisson`](@ref) | $0, 1, 2, …$ | `()`, `(λ)`, `(logλ)` |
| [`NegativeBinomial`](@ref) | $0, 1, 2, …$ | `(r, p)`, `(r, logitp)`, `(r, λ)`, `(r, logλ)` |
| [`Hypergeometric`](@ref) | $\max(0, n - n_f), …, \min(n, n_s)$ | `(ns, nf, n)`, `(N, K, n)` |
| [`Skellam`](@ref) | $\mathbb{Z}$ | `(λ1, λ2)`, `(logλ1, logλ2)` |
| [`DiscreteLaplace`](@ref) | $\mathbb{Z}$ | `()`, `(σ)`, `(λ)`, `(p)`, `(logitp)`, `(μ, σ)`, `(μ, λ)`, `(μ, p)`, `(μ, logitp)` |

There are a few more ways to make a [`Categorical`](@ref): `Categorical(K)` has `K` equal weights, and `Categorical(sticks::StickSequence)` has infinitely many categories.

### Vectors and matrices

| Measure | Variates | Parameters |
|:---|:---|:---|
| [`MvNormal`](@ref) | $\mathbb{R}^m$ | `(μ)`, `(σ)`, `(λ)`, `(Σ)`, `(Λ)`, `(μ, σ)`, `(μ, λ)`, `(μ, Σ)`, `(μ, Λ)` |
| [`MvStudentT`](@ref) | $\mathbb{R}^m$ | `(ν, μ)`, `(ν, σ)`, `(ν, λ)`, `(ν, Σ)`, `(ν, Λ)`, `(ν, μ, σ)`, `(ν, μ, λ)`, `(ν, μ, Σ)`, `(ν, μ, Λ)` |
| [`CompoundNormal`](@ref) | $\mathbb{R}^n$ | `(τ, σ, n)`, `(μ, τ, σ, n)` |
| [`Dirichlet`](@ref) | `StdSimplex(k)` | `(α)`, `(logα)`, `(μ, ν)` |
| [`Multinomial`](@ref) | counts with total $n$ | `(n, p)`, `(n, logp)` |
| [`DirichletMultinomial`](@ref) | counts with total $n$ | `(n, α)`, `(n, logα)`, `(n, μ, ν)` |
| [`LKJCholesky`](@ref) | $k \times k$ `Cholesky` | `(k, η)`, `(k, logη)` |
| [`Wishart`](@ref) | $p \times p$ positive definite matrices | `(ν, Σ)`, `(ν, σ)`, `(ν, Λ)`, `(ν, λ)` |
| [`InverseWishart`](@ref) | $p \times p$ positive definite matrices | `(ν, Σ)`, `(ν, σ)`, `(ν, Λ)`, `(ν, λ)` |
| [`NormalInvChiSq`](@ref) | `(; μ, σ)` | `(μ, σ², κ, ν)` |

[`NormalInvChiSq`](@ref) is the conjugate prior for the two parameters of `Normal(μ, σ)`.

### The parameterizations of `Beta`

With only one shape, `Beta` needs the name, because the two mean different things:

| Constructor | Density on ``[0, 1]`` | Notes |
|:---|:---|:---|
| `Beta()` | ``1`` | The same as `Uniform()` |
| `Beta(α = α)` | ``\alpha x^{\alpha - 1}`` | A power law, with the CDF ``x^\alpha`` |
| `Beta(β = β)` | ``\beta (1 - x)^{\beta - 1}`` | Its mirror image |
| `Beta(α, β)` | ``x^{\alpha-1}(1-x)^{\beta-1} / B(\alpha,\beta)`` | The general case |
| `Beta(μ = μ, ν = ν)` | with ``\alpha = \mu\nu`` and ``\beta = (1-\mu)\nu`` | The mean ``\mu`` and the concentration ``\nu`` |
| `Beta(logitμ = l, ν = ν)` | with ``\mu = 1 / (1 + e^{-l})`` | For regression, and accurate for a mean close to 0 or 1 |

The forms with a single shape need no special functions, so they're faster, and their conjugate prior is a `Gamma`.
