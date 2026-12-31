```@meta
CurrentModule = MeasureTheory
```

# Parameter Names

Most families can be written in more than one way. A normal distribution can have a standard deviation, a variance, or a precision. In MeasureTheory, you choose by using the name of the parameter:

```jldoctest names
julia> using MeasureTheory

julia> logdensityof(Normal(μ = 1.0, σ = 0.5), 1.7)
-1.2057913526447273

julia> logdensityof(Normal(μ = 1.0, σ² = 0.25), 1.7)
-1.2057913526447273

julia> logdensityof(Normal(μ = 1.0, τ = 4.0), 1.7)
-1.2057913526447273
```

The names are part of the type, so choosing between them takes no time when your code runs. And parameters aren't converted when you create a measure. Each version has a formula of its own, so `Normal(μ = m, logσ = s)` for example never has to compute a logarithm.

If you leave out a parameter, you get the usual default, like `Normal(σ = 2.0)` with mean zero.

## What the names mean

A name means the same thing in every family:

| Name | Meaning | Examples |
|:---|:---|:---|
| `μ` | location, or the mean (see below) | `Normal(μ, σ)`, `Gamma(μ = 2.0, ϕ = 0.5)` |
| `σ` | scale: `σ * x` for a draw `x` with scale 1 | `Normal(μ, σ)`, `Gamma(k, σ)`, `Weibull(k, σ)` |
| `λ` | rate, `1 / σ`. For counts, the expected number | `Gamma(k = 2.0, λ = 3.0)`, `Poisson(λ)` |
| `σ²`, `τ` | variance, and its inverse, the precision | `Normal(μ = 0.0, τ = 4.0)` |
| `Σ`, `Λ` | covariance matrix, and its inverse | `MvNormal(μ = m, Σ = S)` |
| `ϕ` | dispersion: how much the variance grows with the mean | `Gamma(μ = 2.0, ϕ = 0.5)` |
| `k` | shape of a positive measure | `Gamma(k, σ)`, `Weibull(k, σ)`, `Pareto(k, a)` |
| `α`, `β` | the two shapes of a beta distribution, and similar | `Beta(α, β)`, `Dirichlet(α)` |
| `ν` | degrees of freedom, or a number of (imagined) observations | `StudentT(ν)`, `Beta(μ = 0.3, ν = 20.0)` |
| `p` | probability | `Bernoulli(p)`, `Binomial(n, p)` |
| `n` | number of trials | `Binomial(n, p)`, `Multinomial(n, p)` |
| `r` | number of failures to wait for | `NegativeBinomial(r, p)` |
| `a`, `b` | the ends of an interval | `Uniform(a, b)` |
| `η` | how close to independent a random correlation matrix is | `LKJCholesky(k, η)` |

Parameters often come from a linear model, or from a sampler that works with any real numbers. So there are also transformed ones:

| Name | Meaning | Examples |
|:---|:---|:---|
| `logσ`, `logλ`, `logμ` | logarithm | `Normal(μ = 1.0, logσ = -0.7)`, `Poisson(logλ = 1.2)` |
| `logitp`, `logitμ` | log-odds, `log(p / (1 - p))` | `Bernoulli(logitp = -0.4)` |
| `probitp` | normal quantile of a probability | `Bernoulli(probitp = 0.3)` |
| `logp` | log-probabilities, which don't need to add up to 1 | `Categorical(logp = x)` |

If you prefer to type words, many names have an alias, like `mean`, `std`, `rate`, `shape` or `df`:

```jldoctest names
julia> Normal(mean = 1.0, std = 0.5)
Normal(μ = 1.0, σ = 0.5)

julia> StudentT(df = 4.0, location = 1.0, scale = 2.0)
StudentT(ν = 4.0, μ = 1.0, σ = 2.0)
```

The docstring of each family lists all of its parameters.

## Choosing by the mean

In a regression, the inputs usually determine the mean of the output. For this, several families take a mean `μ` as one of their parameters.

**Positive values.** `Gamma`, `InverseGamma` and `LogNormal` all take a mean `μ` and a dispersion `ϕ`, and have the variance `ϕ * μ^2`. So you can swap one for another, and only the shape changes:

```jldoctest names
julia> using Statistics

julia> families = [Gamma, InverseGamma, LogNormal];

julia> [mean(family(μ = 10.0, ϕ = 0.25)) for family in families]
3-element Vector{Float64}:
 10.0
 10.0
 10.0

julia> [std(family(μ = 10.0, ϕ = 0.25)) for family in families]
3-element Vector{Float64}:
 5.0
 5.0
 5.0

julia> [1 - smf(family(μ = 10.0, ϕ = 0.25), 30.0) for family in families]
3-element Vector{Float64}:
 0.002291791207791438
 0.00730195847446069
 0.005205322013129066
```

The last line shows the probability of a value above 30, which is where they differ. (There's also `InverseGaussian(μ, ϕ)`. Its variance is `ϕ * μ^3`.)

**Proportions.** `Beta`, `BetaBinomial`, `Dirichlet` and `DirichletMultinomial` take a mean proportion `μ` and a number of observations `ν`. A larger `ν` means less variation. `Beta(μ = 0.3, ν = 20.0)` is the same as `Beta(6.0, 14.0)`, as if we had seen 6 successes and 14 failures.

**Counts.** `Poisson(λ)` has the mean `λ`, and so does `NegativeBinomial(r = r, λ = λ)`, but with a larger variance. For `Geometric(μ = μ)`, the mean is `μ`.

## If you're used to another package

Some names are used differently elsewhere, and the packages don't agree with each other either. These are the cases to look out for:

- **`Gamma(k, σ)`**: the second parameter is a scale, as in Distributions.jl. In Stan it's a rate, which is `Gamma(k = k, λ = λ)` here. There's no `β` for this family, because books don't agree on what it means.
- **`NegativeBinomial(r, p)` and `Geometric(p)`**: `p` is the probability of the event that's counted, so more `p` means higher counts, as for `Binomial`. In Distributions.jl it's the probability of stopping. To convert, use `1 - p`.
- **`Normal(μ = m, λ = l)`**: `λ` is `1 / σ`. For the precision `1 / σ^2`, use `τ`.
- **`MvNormal(m, s)`**: the second parameter is a factor `σ` of the covariance matrix, with `σ * σ' == Σ`. For the covariance matrix itself, use `MvNormal(μ = m, Σ = S)`. More about this in [Affine Transformations](@ref).
- **`LogNormal`**: elsewhere, `LogNormal(μ, σ)` has the mean and standard deviation of the _logarithm_. To avoid confusion, that's written as `LogNormal(μ_log = m, σ_log = s)` here, and `LogNormal(μ = m, ϕ = f)` uses the mean itself.
