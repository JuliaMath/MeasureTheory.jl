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

The battery has a warranty of two years. How many of them fail before that? And after how many years have 90% failed? `smf` is the cumulative distribution function (CDF), and `invsmf` is its inverse, the quantile function:

```jldoctest batteries
julia> smf(battery, 2)
0.03241820847864817

julia> invsmf(battery, 0.9)
7.672805801492002
```

With three arguments, `smf` gives the probability of an interval, here from four to six years. `csmf` is the complement of `smf`. This is the probability to last for more than ten years:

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

Most families accept several sets of parameters. For a `Gamma`, there are also the shape `k`, the scale `σ`, and the rate `λ`:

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
- A log-scale `logσ`, a log-rate `logλ`, or log-odds `logitp` can be any real number. That's useful for regression and for optimization, and there's no rounding if the parameter itself would be extremely small or large.
- Without parameters, as in `Normal()`, there's nothing to multiply or divide by, so it's a bit faster.

The names of the parameters are a part of the measure's type, so Julia compiles the right formulas for them, and nothing has to be converted when you make the measure. The same name means the same thing in every family. [Parameter Names](@ref) explains all of them. Longer names work too:

```jldoctest batteries
julia> Normal(mean = 1.0, var = 4.0) === Normal(μ = 1.0, σ² = 4.0)
true

julia> StudentT(df = 4, location = 1.0, scale = 2.0) === StudentT(ν = 4, μ = 1.0, σ = 2.0)
true
```

For a vector of free real numbers instead of these parameters, see [Transforms](@ref).

## Very small probabilities

Far out in a tail, a probability can be so close to 1 that a `Float64` can't hold the difference, or so small that it's rounded to 0. The functions with `log` in their names still work there. There are four CDFs, `smf`, `csmf`, `logsmf` and `logcsmf`, and their inverses are `invsmf`, `invcsmf`, `invlogsmf` and `invlogcsmf`:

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

Two families have no CDF: [`VonMises`](@ref) and [`Skellam`](@ref).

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

[`MvStudentT`](@ref), [`Wishart`](@ref) and [`InverseWishart`](@ref) have the same choices.

!!! warning "The second argument is a factor"
    Without a keyword, the second argument is the factor `σ`, as in `Normal(μ, σ)`. In Distributions.jl, `MvNormal(μ, Σ)` takes a covariance matrix. For that, write `MvNormal(μ = μ, Σ = Σ)`.

If all elements have the same variance and the same correlation, use [`CompoundNormal`](@ref). It doesn't need a matrix, so it's fast for long vectors.

## Many points at once

`logdensities(d, X)` computes the log-densities of an array of points. It's faster than one point at a time, because it computes what's the same for all points only once:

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

`Dirac(x)` is the opposite: it always gives `x`.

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

These are the sets of parameters that each family accepts by keyword, such as `Normal(μ = 1.0, τ = 4.0)`. The docstrings say what they mean, and which ones you can give without a name.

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

### Discrete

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
