# Standardized Metavariables

```@meta
CurrentModule = MeasureTheory
```

`MeasureTheory.jl` supports multiple parameterizations for most distribution families (via `KeywordCalls.@kwstruct`), dispatched at zero runtime cost on the parameter-name tuple `N` in `Dist{N,T}`.

To make models readable, predictable, and composable across families, `MeasureTheory.jl` standardizes the mathematical meaning of parameter names (_metavariables_). When you see the same symbol in two different measures, it plays the same structural role.

---

## Quick Reference

| Symbol | Domain (`asparams`) | Standardized Interpretation | Representative Measures |
| :--- | :--- | :--- | :--- |
| `μ` | `asℝ`, `asℝ₊`, `as𝕀`, `UnitSimplex` | **Location** in affine families (`x = σ * z + μ`), or **mean** `E[X]` in mean-parameterized positive / bounded / count families | `Normal(μ, σ)`, `StudentT(ν, μ, σ)`, `Gamma(μ, ϕ)`, `InverseGamma(μ, ϕ)`, `LogNormal(μ = ..., ϕ = ...)`, `Beta(μ = ..., ν = ...)`, `Dirichlet(μ = ..., ν = ...)`, `Geometric(μ = ...)` |
| `logitμ`, `logμ` | `asℝ` | **Link-transformed mean**: `logit(μ)` for `μ ∈ (0, 1)`, `log(μ)` for `μ > 0` | `Beta(logitμ = ..., ν = ...)`, `BetaBinomial(n = ..., logitμ = ..., ν = ...)`, `Geometric(logμ = ...)` |
| `σ`, `logσ` | `asℝ₊` (`asℝ` for `logσ`, triangular/matrix for multivariate) | **Scale** parameter (`x = σ * z + μ`); std dev in `Normal`; lower Cholesky scale factor (`σ * σ' = Σ`) in multivariate families | `Normal(μ, σ)`, `Cauchy(μ, σ)`, `Laplace(μ, σ)`, `Gamma(k, σ)`, `InverseGamma(k, σ)`, `Weibull(k, σ)`, `MvNormal(μ, σ)` |
| `λ`, `logλ` | `asℝ₊` (`asℝ` for `logλ`, upper-triangular for multivariate) | **Inverse scale / rate** (`z = λ * (x - μ)` or `λ = 1 / σ`); upper Cholesky precision factor (`λ' * λ = Λ`); or **Poisson intensity** in Poisson / Gamma-Poisson count processes | `Normal(μ = ..., λ = ...)`, `Exponential(λ = ...)`, `Gamma(k = ..., λ = ...)`, `InverseGamma(k = ..., λ = ...)`, `Weibull(k = ..., λ = ...)`, `MvNormal(μ = ..., λ = ...)`, `Poisson(λ)`, `NegativeBinomial(r = ..., λ = ...)` |
| `σ²` | `asℝ₊` | **Variance** (`σ²`) | `Normal(μ = ..., σ² = ...)`, `NormalInvChiSq(μ, σ², κ, ν)` |
| `τ` | `asℝ₊` | **Variance precision** (`τ = 1 / σ²`) in `Normal` | `Normal(μ = ..., τ = ...)` |
| `Σ`, `Λ` | PSD `Cholesky` | **Covariance matrix** (`Σ`) and **precision matrix** (`Λ = Σ⁻¹`) | `MvNormal(μ = ..., Σ = ...)`, `MvNormal(μ = ..., Λ = ...)`, `MvStudentT(ν = ..., Σ = ...)`, `Wishart(ν, Σ)` |
| `ϕ` | `asℝ₊` | **GLM dispersion**: `Var(X) = ϕ * V(μ)` (e.g. `ϕ * μ²` for squared CV families, `ϕ * μ³` for `InverseGaussian`) | `Gamma(μ = ..., ϕ = ...)`, `InverseGamma(μ = ..., ϕ = ...)`, `LogNormal(μ = ..., ϕ = ...)`, `InverseGaussian(μ = ..., ϕ = ...)` |
| `ν` | `asℝ₊` | **Degrees of freedom** (aliases `df`, `nu`) or **sample-size / concentration** `ν = α + β` (aliases `df`, `nu`, `κ`, `kappa`) | `StudentT(ν)`, `ScaledInvChiSq(ν, s²)`, `ChiSq(ν)`, `Beta(μ = ..., ν = ...)`, `BetaBinomial(n = ..., μ = ..., ν = ...)`, `Dirichlet(μ = ..., ν = ...)`, `Wishart(ν, Σ)` |
| `ν1`, `ν2` | `asℝ₊` | **Numerator and denominator degrees of freedom** (aliases `df1`, `df2`) | `SnedecorF(ν1, ν2)` |
| `k` | `asℝ₊` (or `Int` dimension) | **Positive shape** parameter in lifetime/skewed families (aliases `shape`, `α`, `alpha`), or matrix dimension in `LKJCholesky(k, η)` | `Gamma(k, σ)`, `InverseGamma(k, σ)`, `Weibull(k, σ)`, `Pareto(k, a)`, `Lomax(k, σ)` |
| `α`, `β` | `asℝ₊` (vector `asℝ₊` for `Dirichlet`) | **Conjugate pseudo-counts / Beta shapes** (aliases `a`, `b`, `alpha`, `beta`); Note: `Exponential(β)` and `Gumbel(μ, β)` also use `β` for scale | `Beta(α, β)`, `BetaPrime(α, β)`, `BetaBinomial(n, α, β)`, `Dirichlet(α)`, `DirichletMultinomial(n, α)` |
| `p`, `logitp`, `probitp` | `as𝕀`, `asℝ`, `asℝ` | **Event probability** `p ∈ [0, 1]`, log-odds `log(p / (1 - p))`, and probit `Φ⁻¹(p)` (or simplex vector `UnitSimplex` in `Categorical` / `Multinomial`) | `Bernoulli`, `Binomial`, `NegativeBinomial`, `Geometric`, `Categorical`, `Multinomial` |
| `logp` | `as(Array, asℝ, ...)` | **Unnormalized log-weights / logits** normalized via `logsumexp` | `Categorical(logp = ...)`, `Multinomial(n = ..., logp = ...)` |
| `a`, `b` | `asℝ` (`a < b`) | **Interval endpoints** `[a, b]` (or Pareto minimum threshold `a > 0`) | `Uniform(a, b)`, `DiscreteUniform(a, b)`, `Arcsine(a, b)` |
| `n`, `r` | Fixed integer / `asℝ₊` | **Trial / sample count** `n`, and **rank / stopping count** `r` (`r > 0` real in `NegativeBinomial`, integer `1 ≤ r ≤ n` in `OrderStatistic(μ, n, r)`) | `Binomial(n, p)`, `Multinomial(n, p)`, `NegativeBinomial(r, p)`, `Sorted(μ, n)`, `OrderStatistic(μ, n, r)` |
| `η`, `logη` | `asℝ₊`, `asℝ` | **LKJ correlation concentration** (`det(R)^(η - 1)`; `η = 1` is uniform over correlation matrices) | `LKJCholesky(k, η)`, `LKJCholesky(k = ..., logη = ...)` |

---

## Consistent Mean Parameterizations Across Families

### 1. Positive Skewed Families: `(μ, ϕ)` with `E[X] = μ` and `Var(X) = ϕ * μ²`

In regression and prior elicitation on `(0, ∞)`, it is often natural to specify the **mean** `μ = E[X] > 0` and **squared coefficient of variation** `ϕ = CV² = Var(X) / μ² > 0` directly.

`Gamma`, `InverseGamma`, and `LogNormal` all share this exact `(μ, ϕ)` parameterization across the full positive orthant `(μ, ϕ) ∈ ℝ₊²`:

- `Gamma(μ = 10.0, ϕ = 0.25)` (`k = 1 / ϕ = 4`, `σ = μ * ϕ = 2.5`)
- `InverseGamma(μ = 10.0, ϕ = 0.25)` (`k = 2 + 1 / ϕ = 6`, `σ = μ * (1 + 1 / ϕ) = 50`)
- `LogNormal(μ = 10.0, ϕ = 0.25)` (`σ_log = sqrt(log(1 + ϕ))`, `μ_log = log(μ) - log(1 + ϕ) / 2`)

All three have `E[X] = 10` and `Var(X) = 25` (`CV = 0.5`), differing only in tail heaviness. (For `InverseGaussian(μ = ..., ϕ = ...)`, `ϕ` follows the canonical GLM cubic variance function `Var(X) = ϕ * μ³`.)

### 2. Proportion & Simplex Families: `(μ, ν)` (and `(logitμ, ν)`)

For distributions related to `Beta` and `Dirichlet`, `μ` denotes the mean proportion (or mean simplex vector) and `ν` (aliased to `df`, `nu`, `κ`, `kappa`) denotes the concentration / effective sample size:

- `Beta(μ = 0.3, ν = 20.0)` with `α = μ * ν = 6`, `β = (1 - μ) * ν = 14` (matching Stan's `beta_proportion(μ, κ)`)
- `BetaBinomial(n = 50, μ = 0.3, ν = 20.0)` with `E[Y] = n * μ = 15`
- `Dirichlet(μ = [0.2, 0.3, 0.5], ν = 20.0)` with `α = ν * μ = [4, 6, 10]`
- `DirichletMultinomial(n = 50, μ = [0.2, 0.3, 0.5], ν = 20.0)` with `E[Y] = n * μ`
- `BetaPrime(μ = 2.0, ν = 5.0)` with `α = μ * ν = 10`, `β = ν + 1 = 6`, so `E[X] = μ = 2`

---

## Key Differences from Stan and `Distributions.jl`

Because Stan, `Distributions.jl`, and Wikipedia occasionally conflict with one another, `MeasureTheory.jl` resolves each conflict in favor of internal consistency and the principle of least surprise:

1. **Scale (`σ` / `β`) vs Rate (`λ`) on Positive Continuous Measures:**
   - In **Stan**, `gamma(alpha, beta)`, `inv_gamma(alpha, beta)`, and `exponential(beta)` use `beta` for the *rate* (inverse scale).
   - In **`MeasureTheory.jl`** (aligning with `Distributions.jl` and [`AffinePushfwd`](@ref)), positional 2-argument constructors `Gamma(k, σ)`, `InverseGamma(k, σ)`, and `Weibull(k, σ)` use **`σ` for scale** (`x = σ * z`), while **`λ` is always rate** (`Gamma(k = ..., λ = ...)`, `Exponential(λ = ...)`). In `Exponential(β)` and `Gumbel(μ, β)`, `β` is likewise the scale parameter.

2. **`NegativeBinomial` and `Geometric` Probability `p` Direction:**
   - In **`Distributions.jl`**, `NegativeBinomial(r, p)` and `Geometric(p)` define `p` as the *stopping* probability, so the mean `r * (1 - p) / p` *decreases* as `p` increases.
   - In **`MeasureTheory.jl`**, `p` is the *counted-event* probability (`P(Y = k) = p^k * (1 - p)` for `Geometric(p)`), so `E[Y] = r * p / (1 - p) = r * exp(logit(p))` **increases monotonically** with `p`, `logitp`, and `probitp` — matching `Bernoulli`, `Binomial`, and GLM link intuition.
   - For mean-parameterized `Geometric`, `MeasureTheory.jl` uses **`Geometric(μ = ...)`** and **`Geometric(logμ = ...)`** (where `logμ = logit(p)`) and intentionally omits `λ` on `Geometric` so `λ` cannot be confused with an `Exponential(λ)` hazard rate.

3. **`Normal`: `λ` (Inverse Scale `1 / σ`) vs `τ` (Variance Precision `1 / σ²`):**
   - Because `Normal` participates in [`AffinePushfwd`](@ref) (`z = λ * (x - μ)`), `Normal(μ = ..., λ = ...)` has `λ = 1 / σ` (generalizing to the upper Cholesky precision factor `λ' * λ = Λ` in `MvNormal`), whereas variance precision `1 / σ²` is written **`τ`** (`Normal(μ = ..., τ = ...)`).

4. **`LogNormal` and `LogitNormal` Avoid Ambiguous Positional `(μ, σ)`:**
   - In `Distributions.jl` and Stan, `LogNormal(μ, σ)` uses `μ` for `E[log(X)]`, which is neither an affine location on `X` nor `E[X]`.
   - In **`MeasureTheory.jl`**, 0-argument `LogNormal()` (`exp ⋄ Normal()`) and `LogitNormal()` (`logistic ⋄ Normal()`) are positional, while parameterized forms use **explicit keywords**: either native `X`-space **`LogNormal(μ = ..., ϕ = ...)`** (where `μ = E[X]` and `ϕ = Var(X) / μ²`, matching `Gamma(μ, ϕ)`) or explicit transformed-space **`LogNormal(μ_log = ..., σ_log = ...)`** / **`LogitNormal(μ_logit = ..., σ_logit = ...)`** (or pushforwards `exp ⋄ Normal(μ, σ)` and `logistic ⋄ Normal(μ, σ)`).
