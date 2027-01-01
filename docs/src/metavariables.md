```@meta
CurrentModule = MeasureTheory
```

# Parameter Names

Most families can be written in more than one way. A normal distribution can have a standard deviation, a variance, or a precision. Choose the form you want by naming the parameter.

```jldoctest names
julia> using MeasureTheory

julia> logdensityof(Normal(μ = 1.0, σ = 0.5), 1.7)
-1.2057913526447273

julia> logdensityof(Normal(μ = 1.0, σ² = 0.25), 1.7)
-1.2057913526447273

julia> logdensityof(Normal(μ = 1.0, τ = 4.0), 1.7)
-1.2057913526447273
```

The parameter names are part of the type. Julia can choose a formula when it compiles your code. For example, the log-density of `Normal(μ = m, logσ = s)` uses `s` directly for the log of the scale.

Some parameters have defaults. For example, `Normal(σ = 2.0)` has mean zero. The [table of families](@ref "All families") lists the sets of keywords that each constructor accepts.

## What the names mean

Many families share a convention. A few use a familiar letter for a different quantity. In particular, `τ` is a precision in `Normal` and a standard deviation in `CompoundNormal`. Their standard deviations follow different formulas.

```jldoctest names
julia> using Statistics

julia> std(Normal(μ = 0.0, τ = 2.0)) ≈ 1 / sqrt(2)
true

julia> std(CompoundNormal(0.0, 2.0, 1.0, 3))[1] ≈ sqrt(2^2 + 1^2)
true
```

### Location and scale

| Name | Meaning | Where to watch for a different use |
|:---|:---|:---|
| `μ` | Location, as in `Normal(μ, σ)` | For some families you can [choose the mean](@ref "Choosing by the mean") directly. In `VonMises` it's the mean direction. |
| `σ` | Scale, as in `Gamma(k, σ)` or `Weibull(k, σ)` | For vectors it can be a matrix factor. |
| `λ` | Rate or inverse scale, `1 / σ` | In `Poisson` and `NegativeBinomial` it's the mean count. In `InverseGaussian(μ, λ)` it's the shape, with variance `μ^3 / λ`. |
| `σ²`, `τ` | Variance and precision in `Normal` | In `NormalInvChiSq`, `σ²` is a prior scale squared. In `CompoundNormal`, `τ` is the standard deviation of the shared random effect. |
| `Σ`, `Λ` | `σ * σ'` and its inverse, for a matrix factor `σ` | In `MvNormal`, `Σ` is the covariance. In `MvStudentT`, the covariance is `ν / (ν - 2) * Σ` for `ν > 2`. In `Wishart`, the mean is `ν * Σ`. |
| `ϕ` | Dispersion | Variance is `ϕ * μ^2` in `Gamma`, `InverseGamma` and `LogNormal`, and `ϕ * μ^3` in `InverseGaussian`. |
| `s²` | Scale squared | `ScaledInvChiSq(ν, s²)` |

### Shape, counts and bounds

| Name | Meaning |
|:---|:---|
| `k` | Shape of a positive distribution, as in `Gamma(k, σ)`. In `LKJCholesky(k, η)` it's the matrix dimension. |
| `α`, `β` | Shapes in `Beta`. The `α` of `Dirichlet` is a vector of concentrations, and the `α` of `SkewNormal` is the slant. The `β` of `Exponential` and `Gumbel` is a scale, and the `β` of `GeneralizedNormal` controls the tails. |
| `ν` | Degrees of freedom in `StudentT`, `MvStudentT` and `Wishart`. In `Beta(μ = m, ν = v)` it's the total concentration. |
| `ν1`, `ν2` | Numerator and denominator degrees of freedom in `SnedecorF` |
| `κ` | Concentration in `VonMises`, or the prior sample size for the mean in `NormalInvChiSq` |
| `η` | Concentration in `LKJCholesky`. Larger values favor correlations closer to zero. |
| `p` | Probability of the counted event. In `Categorical` and `Multinomial`, a vector of weights. |
| `n` | Number of trials in `Binomial` and `Multinomial`, draws in `Hypergeometric`, or coordinates in `CompoundNormal` |
| `r` | Stopping parameter in `NegativeBinomial`. For integer `r`, count successes before the `r`th failure. |
| `ns`, `nf` or `N`, `K` | Population successes and failures in `Hypergeometric`, or population size and successes |
| `λ1`, `λ2` | Means of the two Poisson counts whose difference has a `Skellam` distribution |
| `a`, `b`, `c` | Lower and upper bounds of an interval and, in `TriangularDist`, the mode `c`. In `Pareto(k, a)`, `a` is both the scale and the lower bound. |

### Transformed parameters

A prefix transforms a parameter. A suffix identifies the variable whose distribution you're describing. For instance, `logσ` is the logarithm of a scale, while `σ_log` is the standard deviation of the logarithm of the observation.

| Name | Meaning | Examples |
|:---|:---|:---|
| `logσ`, `logλ`, `logμ`, `logβ`, `logα`, `logη`, `logλ1`, `logλ2` | Natural logarithm of a positive parameter, element by element for a vector | `Normal(μ = 1.0, logσ = -0.7)`, `Poisson(logλ = 1.2)` |
| `logitp`, `logitμ` | Log-odds, `log(p / (1 - p))` | `Bernoulli(logitp = -0.4)` |
| `probitp` | Standard normal quantile of a probability | `Bernoulli(probitp = 0.3)` |
| `logp` | Log-weights, normalized by the family | `Categorical(logp = x)` |
| `_log`, `_logit` | Parameters of a normal distribution for `log(X)` or `log(X / (1 - X))` | `LogNormal(μ_log = 1.0, σ_log = 0.5)`, `LogitNormal(μ_logit = 0.0)` |

Many parameters also have aliases such as `mean`, `std`, `rate`, `shape` or `df`.

```jldoctest names
julia> Normal(mean = 1.0, std = 0.5)
Normal(μ = 1.0, σ = 0.5)

julia> StudentT(df = 4.0, location = 1.0, scale = 2.0)
StudentT(ν = 4.0, μ = 1.0, σ = 2.0)
```

The docstring of each family lists all of its parameters.

## Choosing by the mean

In a regression, the inputs usually determine the mean of the output. For this, several families take a mean `μ` as one of their parameters.

For positive values, `Gamma`, `InverseGamma` and `LogNormal` all take a mean `μ` and a dispersion `ϕ`. Their variance is `ϕ * μ^2`. This lets you compare their tails while keeping the same mean and variance.

```jldoctest names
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

The last line shows how the probabilities of a value above 30 differ.

For `InverseGaussian` use the keyword `ϕ` for dispersion. Its second positional argument is the shape `λ = 1 / ϕ`, so swapping these changes the variance.

```jldoctest names
julia> var(InverseGaussian(μ = 2.0, ϕ = 0.5))
4.0

julia> var(InverseGaussian(2.0, 0.5))
16.0
```

For proportions, `Beta`, `BetaBinomial`, `Dirichlet` and `DirichletMultinomial` accept a mean proportion (or vector of proportions) `μ` and a concentration `ν`. A larger `ν` means less variation. `Beta(μ = 0.3, ν = 20.0)` is the same as `Beta(6.0, 14.0)`, as if we had seen 6 successes and 14 failures.

For counts, `Poisson(λ)` has the mean `λ`, and so does `NegativeBinomial(r = r, λ = λ)`, but with a larger variance. For `Geometric(μ = μ)`, the mean is `μ`.

## If you're used to another package

When porting a model, check how the source package defines its arguments before copying their values.

| Source of the parameters | What to use in MeasureTheory |
|:---|:---|
| Gamma shape and scale, as in Distributions.jl | `Gamma(k, σ)` |
| Gamma shape and rate | `Gamma(k = k, λ = λ)` |
| `NegativeBinomial(r, p)` or `Geometric(p)` in Distributions.jl | `NegativeBinomial(r, 1 - p)` or `Geometric(1 - p)`, since the probability here is for the event being counted |
| Normal mean and precision `τ` | `Normal(μ = m, τ = τ)`. Use `λ` for the inverse standard deviation `sqrt(τ)`. |
| `MvNormal(m, S)` in Distributions.jl | `MvNormal(μ = m, Σ = S)` for the covariance. Use `MvNormal(m, s)` for a factor `s` with `s * s' == S`. See [Affine Transformations](@ref). |
| Mean and standard deviation of `log(X)` | `LogNormal(μ_log = m, σ_log = s)`. Use `LogNormal(μ = m, ϕ = f)` for the mean of `X` itself and its dispersion. |
