```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# Parameterized Distributions

Most parametric probability distributions in `MeasureTheory.jl` are subtypes of `MeasureBase.ParameterizedMeasure{N}`, where `N` is a compile-time tuple of parameter names (such as `(:μ, :σ)` or `(:k, :λ)`). See [Standardized Metavariables](@ref) for the cross-family parameter naming conventions.

## Multiple Parameterizations & Keyword Aliases

In statistical modeling, different parameterizations of the same distribution family shine in different contexts:
- Scale `(μ, σ)` is natural for forward simulation (`z -> σ * z + μ`).
- Precision factor `(μ, λ)` or precision `(μ, τ)` avoids divisions in quadratic forms and is conjugate to `Gamma` priors.
- Log-scale `(μ, logσ)` or logit/probit links (`logitp`, `probitp`, `logλ`) allow unconstrained optimization and HMC without separate link boilerplate.
- Parameter-free standard forms (`Normal()`, `Exponential()`, `Uniform()`, `Beta()`, `Cauchy()`, `Laplace()`, `Gumbel()`, `Gamma()`, `Poisson()`, `Bernoulli()`, `Binomial()`) eliminate unnecessary multiplications and log-determinants altogether.

Because the active parameter names `N` are part of the type `Dist{N,T}`, there is **zero runtime conversion overhead** at construction time—each parameterization dispatches directly to its specialized `logdensity_def`, `basemeasure`, `rand`, `smf`, and `transport_to_std` methods:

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

Common alternative names are mapped at compile time via `KeywordCalls.@kwalias`:

```jldoctest
julia> Normal(mean = 1.0, var = 4.0) === Normal(μ = 1.0, σ² = 4.0)
true

julia> Beta(alpha = 2.0, beta = 5.0) === Beta(α = 2.0, β = 5.0)
true

julia> StudentT(df = 4, location = 1.0, scale = 2.0) === StudentT(ν = 4, μ = 1.0, σ = 2.0)
true
```

### Zero-, Single-, and Mean-Concentration `Beta` Parameterizations

[`Beta`](@ref) provides six compile-time specializations (note that the single-parameter forms require an explicit keyword `α = ...` or `β = ...` so the active shape is unambiguous):

| Constructor | Equivalent | Density on $[0, 1]$ | Highlights |
|:---|:---|:---|:---|
| `Beta()` | $\mathrm{Beta}(1, 1)$ | $1$ | Zero-cost `LebesgueBase()` log-density, `StdUniform` transport |
| `Beta(α = α)` | $\mathrm{Beta}(\alpha, 1)$ | $\alpha x^{\alpha - 1}$ | *Unit power-law*: CDF $x^\alpha$, $\exp(-E/\alpha)$ draw, `Gamma` conjugacy |
| `Beta(β = β)` | $\mathrm{Beta}(1, \beta)$ | $\beta (1 - x)^{\beta - 1}$ | CCDF $(1 - x)^\beta$, $1 - \exp(-E/\beta)$ draw, `Gamma` conjugacy |
| `Beta(α, β)` | $\mathrm{Beta}(\alpha, \beta)$ | $\frac{x^{\alpha-1}(1-x)^{\beta-1}}{B(\alpha,\beta)}$ | Full two-parameter Beta distribution |
| `Beta(μ = μ, ν = ν)` | $\mathrm{Beta}(\mu\nu, (1-\mu)\nu)$ | Proportion / sample-size | Mean $\mu \in (0, 1)$ and concentration $\nu > 0$ |
| `Beta(logitμ = l, ν = ν)` | $\mathrm{Beta}(\sigma(l)\nu, \sigma(-l)\nu)$ | Logit-mean / concentration | Direct GLM link without underflow at extreme log-odds |

```jldoctest
julia> b_unit = Beta(α = 3.0)
Beta(α = 3.0,)

julia> logdensityof(b_unit, 0.5) ≈ logdensityof(Beta(3.0, 1.0), 0.5)
true

julia> smf(b_unit, 0.5) == 0.125
true
```

## Summary of Built-in Distributions

### Univariate Continuous Distributions

| Measure | Support | Supported Parameterizations |
|:---|:---|:---|
| [`Normal`](@ref) | $\mathbb{R}$ | `()`, `(μ,)`, `(σ,)`, `(μ, σ)`, `(λ,)`, `(μ, λ)`, `(σ²,)`, `(μ, σ²)`, `(τ,)`, `(μ, τ)`, `(μ, logσ)` |
| [`HalfNormal`](@ref) | $[0, \infty)$ | `()`, `(σ,)` and zero-centered `Normal` scale/precision forms |
| [`StudentT`](@ref) | $\mathbb{R}$ | `(ν,)`, `(ν, μ)`, `(ν, σ)`, `(ν, λ)`, `(ν, μ, σ)`, `(ν, μ, λ)` |
| [`HalfStudentT`](@ref) | $[0, \infty)$ | `(ν,)`, `(ν, σ)`, `(ν, λ)` |
| [`Cauchy`](@ref) | $\mathbb{R}$ | `()`, `(μ,)`, `(σ,)`, `(μ, σ)`, `(λ,)`, `(μ, λ)` |
| [`HalfCauchy`](@ref) | $[0, \infty)$ | `()`, `(σ,)`, `(λ,)` |
| [`Laplace`](@ref) | $\mathbb{R}$ | `()`, `(μ,)`, `(σ,)`, `(μ, σ)`, `(λ,)`, `(μ, λ)` |
| [`HalfLaplace`](@ref) | $[0, \infty)$ | `()`, `(σ,)`, `(λ,)` |
| [`Logistic`](@ref) | $\mathbb{R}$ | `()`, `(μ,)`, `(σ,)`, `(μ, σ)`, `(λ,)`, `(μ, λ)` |
| [`GeneralizedNormal`](@ref) | $\mathbb{R}$ | `(β,)`, `(β, μ)`, `(β, σ)`, `(β, λ)`, `(μ, σ, β)`, `(μ, λ, β)` |
| [`SkewNormal`](@ref) | $\mathbb{R}$ | `(α,)`, `(μ, σ, α)`, `(μ, λ, α)` |
| [`Uniform`](@ref) | $[0, 1]$ or $[a, b]$ ($a < b$) | `()`, `(a, b)` |
| [`TriangularDist`](@ref) | $[a, b]$ ($a < b$, $a \le c \le b$) | `()`, `(a, b)`, `(a, b, c)` |
| [`Arcsine`](@ref) | $[0, 1]$ or $[a, b]$ ($a < b$) | `()`, `(a, b)` |
| [`Kumaraswamy`](@ref) | $[0, 1]$ | `(α, β)` |
| [`LogitNormal`](@ref) | $(0, 1)$ | `()`, `(μ_logit, σ_logit)`, `(μ_logit, λ_logit)`, `(μ_logit, τ_logit)` |
| [`Beta`](@ref) | $[0, 1]$ | `()`, `(α,)`, `(β,)`, `(α, β)`, `(μ, ν)`, `(logitμ, ν)` |
| [`BetaPrime`](@ref) | $(0, \infty)$ | `(α, β)`, `(μ, ν)` |
| [`Gamma`](@ref) | $(0, \infty)$ | `()`, `(k,)`, `(k, σ)`, `(k, λ)`, `(k, logσ)`, `(k, logλ)`, `(μ, ϕ)` |
| [`InverseGamma`](@ref) | $(0, \infty)$ | `()`, `(k,)`, `(k, σ)`, `(k, λ)`, `(k, logσ)`, `(k, logλ)`, `(μ, ϕ)` (alias `shape` → `k`) |
| [`ChiSq`](@ref) | $(0, \infty)$ | `(ν,)` |
| [`InvChiSq`](@ref) | $(0, \infty)$ | `(ν,)` |
| [`Chi`](@ref) | $(0, \infty)$ | `(ν,)` |
| [`ScaledInvChiSq`](@ref) | $(0, \infty)$ | `(ν, s²)` |
| [`Exponential`](@ref) | $[0, \infty)$ | `()`, `(β,)`, `(logβ,)`, `(λ,)`, `(logλ,)` |
| [`Weibull`](@ref) | $[0, \infty)$ | `()`, `(k,)`, `(k, σ)`, `(k, λ)`, `(k, logσ)`, `(k, logλ)` |
| [`Rayleigh`](@ref) | $[0, \infty)$ | `()`, `(σ,)`, `(λ,)` |
| [`LogNormal`](@ref) | $(0, \infty)$ | `()`, `(μ, ϕ)`, `(μ_log, σ_log)`, `(μ_log, λ_log)`, `(μ_log, τ_log)` |
| [`LogLogistic`](@ref) | $[0, \infty)$ | `()`, `(k,)`, `(k, σ)`, `(k, λ)` (`Fisk` alias) |
| [`InverseGaussian`](@ref) | $(0, \infty)$ | `()`, `(μ, λ)`, `(μ, ϕ)` |
| [`Pareto`](@ref) / [`Lomax`](@ref) | $[a, \infty)$ / $[0, \infty)$ | `Pareto()`, `(k,)`, `(k, a)`; `Lomax(k, σ)` |
| [`Frechet`](@ref) | $(0, \infty)$ or $(\mu, \infty)$ | `()`, `(k,)`, `(k, σ)`, `(k, λ)`, `(k, μ, σ)` |
| [`Gumbel`](@ref) | $\mathbb{R}$ | `()`, `(μ,)`, `(β,)`, `(μ, β)` |
| [`SnedecorF`](@ref) | $(0, \infty)$ | `(ν1, ν2)` |
| [`VonMises`](@ref) | $[-\pi, \pi]$ (circular) | `()`, `(κ,)`, `(μ, κ)` |

### Univariate Discrete Distributions

| Measure | Support | Supported Parameterizations |
|:---|:---|:---|
| [`Bernoulli`](@ref) | `{false, true}` (`{0, 1}`) | `()`, `(p,)`, `(logitp,)`, `(probitp,)` |
| [`Binomial`](@ref) | `{0, ..., n}` | `()`, `Binomial(n)`, `(n, p)`, `(n, logitp)`, `(n, probitp)` |
| [`BetaBinomial`](@ref) | `{0, ..., n}` | `(n, α, β)`, `(n, μ, ν)`, `(n, logitμ, ν)` |
| [`Categorical`](@ref) | `{1, ..., K}` (or `{1, 2, ...}`) | `(p,)` (auto-normalized), `(logp,)`, `Categorical(K)`, `Categorical(sticks::StickSequence)` |
| [`DiscreteUniform`](@ref) | `{a, ..., b}` ($a \le b$) | `()`, `DiscreteUniform(b)`, `(a, b)` |
| [`Geometric`](@ref) | `{0, 1, 2, ...}` | `()`, `(p,)`, `(logitp,)`, `(probitp,)`, `(μ,)`, `(logμ,)` |
| [`Poisson`](@ref) | `{0, 1, 2, ...}` | `()`, `(λ,)`, `(logλ,)` |
| [`NegativeBinomial`](@ref) | `{0, 1, 2, ...}` | `NegativeBinomial(r)`, `(r, p)`, `(r, logitp)`, `(r, λ)`, `(r, logλ)` |
| [`Hypergeometric`](@ref) | $\{\max(0, n - n_f), \dots, \min(n, n_s)\}$ | `(ns, nf, n)`, `(N, K, n)` |
| [`Skellam`](@ref) | $\mathbb{Z}$ | `(λ1, λ2)`, `(logλ1, logλ2)` |
| [`DiscreteLaplace`](@ref) | $\mathbb{Z}$ | `()`, `(p,)`, `(logitp,)`, `(scale,)` |

### Multivariate, Matrix & Joint Conjugate Distributions

| Measure | Variate Space | Description & Parameterizations |
|:---|:---|:---|
| [`MvNormal`](@ref) | $\mathbb{R}^m$ | `(μ,)`, `(σ,)`, `(μ, σ)`, `(λ,)`, `(μ, λ)`, `(Σ,)`, `(μ, Σ)`, `(Λ,)`, `(μ, Λ)` (Cholesky factors, PSD matrices, or tall subspace embeddings) |
| [`MvStudentT`](@ref) | $\mathbb{R}^m$ | `(ν, μ, σ)`, `(ν, σ)`, `(ν, μ, λ)`, `(ν, λ)`, `(ν, μ, Σ)`, `(ν, Σ)`, `(ν, μ, Λ)`, `(ν, Λ)` |
| [`CompoundNormal`](@ref) | $\mathbb{R}^n$ | `(μ, τ, σ, n)`, `(τ, σ, n)` — $O(n)$ equicorrelated $\mathcal{N}(\mu\mathbf{1}, \sigma^2 I + \tau^2 \mathbf{1}\mathbf{1}^\top)$ |
| [`Dirichlet`](@ref) | `StdSimplex(k)` | `(α,)`, `(k, α)`, `(logα,)`, `(μ, ν)` |
| [`Multinomial`](@ref) | $\mathbb{Z}_{\ge 0}^k$ ($\sum x_j = n$) | `(n, p)`, `(n, logp)` |
| [`DirichletMultinomial`](@ref) | $\mathbb{Z}_{\ge 0}^k$ ($\sum x_j = n$) | `(n, α)`, `(n, logα)`, `(n, μ, ν)` |
| [`LKJCholesky`](@ref) | $k \times k$ `Cholesky` | `(k, η)`, `(k, logη)`, `LKJCholesky(k)` |
| [`Wishart`](@ref) | $p \times p$ SPD matrix | `(ν, S)` / `Σ` / `σ` / `Λ` / `λ` ($\nu > p - 1$) |
| [`InverseWishart`](@ref) | $p \times p$ SPD matrix | `(ν, Ψ)` / `Σ` / `σ` / `Λ` / `λ` ($\nu > p - 1$) |
| [`NormalInvChiSq`](@ref) | `(; μ, σ)` | `(μ, σ², κ, ν)` — joint conjugate prior for univariate `Normal` |

### Improper & Reference Measures

 Bayesian models frequently pair parametric likelihoods with improper priors:
- `LebesgueBase()` / `Lebesgue(ℝ)`: flat location prior on $\mathbb{R}$ (`logdensityof` is `0.0` everywhere finite, `massof == Inf`).
- [`ScaleFree`](@ref)`()`: Jeffreys scale-invariant prior $p(\sigma) \propto 1/\sigma$ on $(0, \infty)$ (`logdensityof(ScaleFree(), σ) == -log(σ)`).
- `Dirac(x)`: point mass $\delta_x$ concentrated at `x`.

```jldoctest
julia> prior = productmeasure((μ = Lebesgue(ℝ), σ = ScaleFree()));

julia> round(logdensityof(prior, (μ = 12.0, σ = 2.0)); digits = 6) == round(-log(2.0); digits = 6)
true
```

## Batched Evaluation & `CompoundNormal`

All built-in distributions integrate with `MeasureBase`'s bulk evaluation kernels (`logdensities`, `d^dims`, and batched `transports`). For `k`-dimensional vector measures such as [`MvNormal`](@ref), [`CompoundNormal`](@ref), [`Dirichlet`](@ref), and [`Multinomial`](@ref), batches of variates are stored as arrays of shape `(k, batch_dims...)`:

```jldoctest
julia> cn = CompoundNormal(μ = 1.0, τ = 2.0, σ = 0.5, n = 4);

julia> X = [1.0 0.0; 1.5 0.5; 0.5 1.0; 1.0 1.5];

julia> size(logdensities(cn, X))
(2,)

julia> logdensities(cn, X) ≈ [logdensityof(cn, X[:, 1]), logdensityof(cn, X[:, 2])]
true
```

## Cumulative Mass Functions & `Distributions.jl` Interoperability

Univariate measures implement `MeasureBase`'s cumulative mass interface—`smf` (CDF for probability measures), `csmf` (complementary CDF), `logsmf`, `logcsmf`, and quantile inverses `invsmf` / `invcsmf`:

```jldoctest
julia> d = Exponential(λ = 2.0);

julia> invsmf(d, smf(d, 0.75)) ≈ 0.75
true
```

To convert between `MeasureTheory.jl` and `Distributions.jl`, load `import Distributions as Dists` (activating `MeasureBaseDistributionsExt` and `MeasureTheoryDistributionsExt` without colliding with `MeasureTheory`'s exported distribution names):
- `asmeasure(dist)` wraps any `Distributions.Distribution` as an `AbstractMeasure`.
- [`distproxy`](@ref)`(μ)` returns the corresponding `Distributions.Distribution` for supported parametric measures.
