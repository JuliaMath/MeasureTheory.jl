```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# Parameterized Distributions

## Multiple Parameterizations

Most families accept more than one set of parameters, because the best one depends on the model:

- A scale, as in `Normal(μ, σ)`, is what most people think in.
- A precision, as in `Normal(μ = μ, τ = τ)`, has a `Gamma` conjugate prior.
- A log-scale `logσ`, a log-rate `logλ`, or a log-odds `logitp` can be any real number, which is useful for regression and optimization. It's also accurate where `exp(logλ)` or `1 - logistic(logitp)` would be rounded.
- Without parameters, as in `Normal()`, there's nothing to multiply or divide by.

The names of the parameters are part of the measure's type, so the compiler picks the formulas for them, and nothing is converted when the measure is made. [Standardized Metavariables](@ref) explains the names, which mean the same thing in every family.

```jldoctest
julia> d1 = Normal(2.0, 3.0)
Normal(μ = 2.0, σ = 3.0)

julia> d2 = Normal(μ = 2.0, σ² = 9.0)
Normal(μ = 2.0, σ² = 9.0)

julia> d3 = Normal(μ = 2.0, logσ = log(3.0))
Normal(μ = 2.0, logσ = 1.09861)

julia> logdensityof(d1, 0.5) ≈ logdensityof(d2, 0.5) ≈ logdensityof(d3, 0.5)
true
```

Longer names work too:

```jldoctest
julia> Normal(mean = 1.0, var = 4.0) === Normal(μ = 1.0, σ² = 4.0)
true

julia> Beta(alpha = 2.0, beta = 5.0) === Beta(α = 2.0, β = 5.0)
true

julia> StudentT(df = 4, location = 1.0, scale = 2.0) === StudentT(ν = 4, μ = 1.0, σ = 2.0)
true
```

### The Parameterizations of `Beta`

[`Beta`](@ref) has six of them. With only one shape, the name is required:

| Constructor | Density on $[0, 1]$ | Notes |
|:---|:---|:---|
| `Beta()` | $1$ | The same as `Uniform()` |
| `Beta(α = α)` | $\alpha x^{\alpha - 1}$ | A power law, with the CDF $x^\alpha$ |
| `Beta(β = β)` | $\beta (1 - x)^{\beta - 1}$ | Its mirror image |
| `Beta(α, β)` | $x^{\alpha-1}(1-x)^{\beta-1} / B(\alpha,\beta)$ | The general case |
| `Beta(μ = μ, ν = ν)` | with $\alpha = \mu\nu$ and $\beta = (1-\mu)\nu$ | The mean $\mu$ and the concentration $\nu$ |
| `Beta(logitμ = l, ν = ν)` | with $\mu = 1 / (1 + e^{-l})$ | For regression, and accurate for a mean close to 0 or 1 |

The forms with a single shape need no special functions, and have a `Gamma` conjugate prior. [Bayesian Nonparametrics & Sufficient Statistics](@ref) builds on them.

```jldoctest
julia> b_unit = Beta(α = 3.0)
Beta(α = 3.0,)

julia> logdensityof(b_unit, 0.5) ≈ logdensityof(Beta(3.0, 1.0), 0.5)
true

julia> smf(b_unit, 0.5) ≈ 0.5^3
true
```

## Summary of Built-in Distributions

These are all of the parameter sets that each family accepts by keyword, such as `Normal(μ = 1.0, τ = 4.0)`. The docstrings list the positional forms, the shorter names of parameters, and what they mean.

### Univariate Continuous Distributions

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
| [`TriangularDist`](@ref) | $[a, b]$, by default $[0, 1]$ | `()`, `(a, b)`, `(a, b, c)` |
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

The measures `HalfNormal`, `HalfStudentT`, `HalfCauchy`, `HalfLaplace`, `HalfLogistic` and `HalfGeneralizedNormal` are these families folded at zero, on $[0, \infty)$. They accept the same parameters, except `μ`. `Fisk` is another name for [`LogLogistic`](@ref).

### Univariate Discrete Distributions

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

### Multivariate, Matrix & Joint Conjugate Distributions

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

For [`MvNormal`](@ref), [`MvStudentT`](@ref), [`Wishart`](@ref) and [`InverseWishart`](@ref), `Σ` is a covariance or scatter matrix, `Λ` is its inverse, and `σ` and `λ` are factors with `Σ == σ * σ'` and `Λ == λ' * λ`. `Σ` and `Λ` can be matrices or `Cholesky` factorizations. A matrix is factorized once, when the measure is made.

!!! warning "The second argument of `MvNormal(μ, σ)`"
    Without a keyword, the second argument is the factor `σ`, as in `Normal(μ, σ)`. `Distributions.MvNormal(μ, Σ)` takes a covariance matrix there. To give one, write `MvNormal(μ = μ, Σ = Σ)`.

```jldoctest
julia> S = [2.0 0.5; 0.5 1.0];

julia> using LinearAlgebra

julia> x = [1.0, 2.0];

julia> logdensityof(MvNormal(Σ = S), x) ≈ logdensityof(MvNormal(σ = cholesky(S).L), x)
true
```

[`CompoundNormal`](@ref) has equal correlations, $\mathcal{N}(\mu\mathbf{1}, \sigma^2 I + \tau^2 \mathbf{1}\mathbf{1}^\top)$, with a density that takes $O(n)$ time. [`NormalInvChiSq`](@ref) is the conjugate prior for `Normal(μ, σ)`.

### Improper Measures

A model can have a prior that isn't a probability distribution:

- `Lebesgue(ℝ)` is flat on the real numbers. Its log-density is zero everywhere.
- [`ScaleFree`](@ref)`()` has density $1/\sigma$ on $(0, \infty)$, which says nothing about the unit of $\sigma$.

```jldoctest
julia> prior = productmeasure((μ = Lebesgue(ℝ), σ = ScaleFree()));

julia> logdensityof(prior, (μ = 12.0, σ = 2.0)) ≈ -log(2.0)
true
```

`Dirac(x)` is the opposite: all of its mass is at the point `x`.

## Many Points at Once

`logdensities(d, X)` computes the log-densities of an array of points, and does the work that's the same for all of them only once. For a measure of vectors, such as [`MvNormal`](@ref), [`Dirichlet`](@ref), or [`CompoundNormal`](@ref), each column of `X` is a point:

```jldoctest
julia> d = CompoundNormal(μ = 1.0, τ = 2.0, σ = 0.5, n = 4);

julia> X = [1.0 0.0; 1.5 0.5; 0.5 1.0; 1.0 1.5];

julia> logdensities(d, X) ≈ [logdensityof(d, X[:, 1]), logdensityof(d, X[:, 2])]
true
```

`rand(d^1000)` is the counterpart for draws.

## Probabilities and Quantiles

For a measure on the real numbers, `smf(d, x)` is the cumulative distribution function, and `invsmf(d, p)` the quantile function. The complement `csmf`, the logs `logsmf` and `logcsmf`, and their inverses `invcsmf`, `invlogsmf` and `invlogcsmf` are accurate where the plain probability would be rounded to 0 or 1:

```jldoctest
julia> d = Gamma(k = 2.0, λ = 3.0);

julia> smf(d, 1.0)
0.8008517265285442

julia> 1 - smf(d, 300.0), logcsmf(d, 300.0)
(0.0, -893.1964947423917)

julia> invlogcsmf(d, logcsmf(d, 300.0)) ≈ 300
true
```

`smf(d, a, b)` is the mass of the interval from `a` to `b`. Two families have none of these functions: [`VonMises`](@ref) and [`Skellam`](@ref).

## Distributions.jl

After `import Distributions as Dists`, measures and distributions can be converted to each other. `asmeasure(dist)` is a measure for any distribution, and [`distproxy`](@ref)`(d)` is the distribution for a measure, if Distributions.jl has one:

```jldoctest
julia> import Distributions as Dists

julia> distproxy(Gamma(k = 2.0, λ = 4.0)) == Dists.Gamma(2.0, 1 / 4.0)
true

julia> logdensityof(asmeasure(Dists.Normal(1.0, 2.0)), 0.5) ≈ logdensityof(Normal(1.0, 2.0), 0.5)
true
```
