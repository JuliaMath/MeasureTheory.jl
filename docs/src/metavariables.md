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
| `μ` | `asℝ`, `asℝ₊`, `as𝕀`, `UnitSimplex` | **Location** in affine families (``x = \sigma z + \mu``), or **mean** ``\mathbb{E}[X]`` in mean-parameterized positive / bounded / count families | `Normal(μ, σ)`, `StudentT(ν, μ, σ)`, `Gamma(μ = ..., ϕ = ...)`, `InverseGamma(μ = ..., ϕ = ...)`, `LogNormal(μ = ..., ϕ = ...)`, `Beta(μ = ..., ν = ...)`, `Dirichlet(μ = ..., ν = ...)`, `Geometric(μ = ...)` |
| `logitμ`, `logμ` | `asℝ` | **Link-transformed mean**: ``\operatorname{logit}(\mu)`` for ``\mu \in (0, 1)``, ``\log(\mu)`` for ``\mu > 0`` | `Beta(logitμ = ..., ν = ...)`, `BetaBinomial(n = ..., logitμ = ..., ν = ...)`, `Geometric(logμ = ...)` |
| `σ`, `logσ` | `asℝ₊` (`asℝ` for `logσ`, triangular/matrix for multivariate) | **Scale** parameter (``x = \sigma z + \mu``); std dev in `Normal`; lower Cholesky scale factor (``\sigma \sigma^\top = \Sigma``) in multivariate families | `Normal(μ, σ)`, `Cauchy(μ, σ)`, `Laplace(μ, σ)`, `Gamma(k, σ)`, `InverseGamma(k, σ)`, `Weibull(k, σ)`, `MvNormal(μ, σ)` |
| `λ`, `logλ` | `asℝ₊` (`asℝ` for `logλ`, upper-triangular for multivariate) | **Inverse scale / rate** (``z = \lambda(x - \mu)`` or ``\lambda = 1/\sigma``); upper Cholesky precision factor (``\lambda^\top \lambda = \Lambda``); or **Poisson intensity** in Poisson / Gamma-Poisson count processes | `Normal(μ = ..., λ = ...)`, `Exponential(λ = ...)`, `Gamma(k = ..., λ = ...)`, `InverseGamma(k = ..., λ = ...)`, `Weibull(k = ..., λ = ...)`, `MvNormal(μ = ..., λ = ...)`, `Poisson(λ)`, `NegativeBinomial(r = ..., λ = ...)` |
| `σ²` | `asℝ₊` | **Variance** (``\sigma^2``) | `Normal(μ = ..., σ² = ...)`, `NormalInvChiSq(μ, σ², κ, ν)` |
| `τ` | `asℝ₊` | **Variance precision** (``\tau = 1 / \sigma^2``) in `Normal` | `Normal(μ = ..., τ = ...)` |
| `Σ`, `Λ` | [`PSDMatrix`](@ref)`(p)` (or `Cholesky`) | **Covariance matrix** (``\Sigma``) and **precision matrix** (``\Lambda = \Sigma^{-1}``) | `MvNormal(μ = ..., Σ = ...)`, `MvNormal(μ = ..., Λ = ...)`, `MvStudentT(ν = ..., Σ = ...)`, `Wishart(ν, Σ)`, `InverseWishart(ν, Ψ)` |
| `ϕ` | `asℝ₊` | **GLM dispersion**: ``\operatorname{Var}(X) = \phi\,V(\mu)`` (e.g. ``\phi \mu^2`` for squared CV families, ``\phi \mu^3`` for `InverseGaussian`) | `Gamma(μ = ..., ϕ = ...)`, `InverseGamma(μ = ..., ϕ = ...)`, `LogNormal(μ = ..., ϕ = ...)`, `InverseGaussian(μ = ..., ϕ = ...)` |
| `ν` | `asℝ₊` | **Degrees of freedom** (aliases `df`, `nu`) or **sample-size / concentration** ``\nu = \alpha + \beta`` (aliases `df`, `nu`, `κ`, `kappa`) | `StudentT(ν)`, `ScaledInvChiSq(ν, s²)`, `ChiSq(ν)`, `Beta(μ = ..., ν = ...)`, `BetaBinomial(n = ..., μ = ..., ν = ...)`, `Dirichlet(μ = ..., ν = ...)`, `Wishart(ν, Σ)` |
| `ν1`, `ν2` | `asℝ₊` | **Numerator and denominator degrees of freedom** (aliases `df1`, `df2`) | `SnedecorF(ν1, ν2)` |
| `κ` | `asℝ₊` (`≥ 0` in `VonMises`) | **Prior pseudo-sample size** in `NormalInvChiSq`, **circular concentration** in `VonMises(μ, κ)`, or alias for `ν` | `NormalInvChiSq(μ, σ², κ, ν)`, `VonMises(μ, κ)` |
| `k` | `asℝ₊` (or `Int` dimension) | **Positive shape** parameter in lifetime/skewed families (aliases `shape`, `α`, `alpha`), or matrix/simplex dimension in `LKJCholesky(k, η)` / `Dirichlet(k, α)` | `Gamma(k, σ)`, `InverseGamma(k, σ)`, `Weibull(k, σ)`, `Frechet(k, σ)`, `Pareto(k, a)`, `Lomax(k, σ)` |
| `α`, `β` | `asℝ₊` (vector `asℝ₊` for `Dirichlet`; `α ∈ ℝ` in `SkewNormal`) | **Conjugate pseudo-counts / Beta shapes** (aliases `a`, `b`, `alpha`, `beta`). Family-specific exceptions: `β` is scale in `Exponential(β)` / `Gumbel(μ, β)` and power shape in `GeneralizedNormal(μ, σ, β)`; `α ∈ ℝ` is slant/skewness in `SkewNormal(μ, σ, α)` | `Beta(α, β)`, `BetaPrime(α, β)`, `BetaBinomial(n, α, β)`, `Dirichlet(α)`, `DirichletMultinomial(n, α)` |
| `p`, `logitp`, `probitp` | `as𝕀`, `asℝ`, `asℝ` | **Event probability** ``p \in [0, 1]``, log-odds ``\log(p/(1-p))``, and probit ``\Phi^{-1}(p)`` (or simplex vector `UnitSimplex` in `Categorical` / `Multinomial`) | `Bernoulli`, `Binomial`, `NegativeBinomial`, `Geometric`, `DiscreteLaplace`, `Categorical`, `Multinomial` |
| `logp` | `as(Array, asℝ, ...)` | **Unnormalized log-weights / logits** normalized via `logsumexp` | `Categorical(logp = ...)`, `Multinomial(n = ..., logp = ...)` |
| `λ1`, `λ2`, `logλ1`, `logλ2` | `asℝ₊`, `asℝ` | **Independent Poisson rates** (and log-rates) of positive and negative count components | `Skellam(λ1, λ2)`, `Skellam(logλ1 = ..., logλ2 = ...)` |
| `a`, `b`, `c` | `asℝ` (`a < b`, `a ≤ c ≤ b`; `a > 0` in `Pareto`) | **Interval endpoints** ``[a, b]`` and **mode** `c` (or Pareto minimum threshold ``a > 0``) | `Uniform(a, b)`, `DiscreteUniform(a, b)`, `Arcsine(a, b)`, `TriangularDist(a, b, c)`, `Pareto(k, a)` |
| `n`, `r` | Fixed integer / `asℝ₊` | **Trial / sample count** `n`, and **rank / stopping count** `r` (`r > 0` real in `NegativeBinomial`, integer ``1 \le r \le n`` in `OrderStatistic(μ, n, r)`) | `Binomial(n, p)`, `Multinomial(n, p)`, `NegativeBinomial(r, p)`, `Sorted(μ, n)`, `OrderStatistic(μ, n, r)` |
| `ns`, `nf` / `N`, `K` | Fixed integers | **Population successes & failures** `(ns, nf, n)` or **population size & successes** `(N = ..., K = ..., n = ...)` | `Hypergeometric(ns, nf, n)`, `Hypergeometric(N = ..., K = ..., n = ...)` |
| `η`, `logη` | `asℝ₊`, `asℝ` | **LKJ correlation concentration** (``\det(R)^{\eta - 1}``; ``\eta = 1`` is uniform over correlation matrices) | `LKJCholesky(k, η)`, `LKJCholesky(k = ..., logη = ...)` |

---

## Consistent Mean Parameterizations Across Families

### 1. Positive Skewed Families: `(μ, ϕ)` with ``\mathbb{E}[X] = \mu`` and ``\operatorname{Var}(X) = \phi \mu^2``

In regression and prior elicitation on ``(0, \infty)``, it is often natural to specify the **mean** ``\mu = \mathbb{E}[X] > 0`` and **squared coefficient of variation** ``\phi = \operatorname{CV}^2 = \operatorname{Var}(X) / \mu^2 > 0`` directly.

`Gamma`, `InverseGamma`, and `LogNormal` all share this exact `(μ, ϕ)` parameterization across the full positive orthant ``(\mu, \phi) \in \mathbb{R}_+^2``:

- `Gamma(μ = 10.0, ϕ = 0.25)` (``k = 1/\phi = 4``, ``\sigma = \mu \phi = 2.5``)
- `InverseGamma(μ = 10.0, ϕ = 0.25)` (``k = 2 + 1/\phi = 6``, ``\sigma = \mu(1 + 1/\phi) = 50``)
- `LogNormal(μ = 10.0, ϕ = 0.25)` (``\sigma_{\log} = \sqrt{\log(1 + \phi)}``, ``\mu_{\log} = \log\mu - \tfrac{1}{2}\log(1 + \phi)``)

All three have ``\mathbb{E}[X] = 10`` and ``\operatorname{Var}(X) = 25`` (``\operatorname{CV} = 0.5``), differing only in tail heaviness! (For `InverseGaussian(μ = ..., ϕ = ...)`, ``\phi`` follows the canonical GLM cubic variance function ``\operatorname{Var}(X) = \phi \mu^3``.)

### 2. Proportion & Simplex Families: `(μ, ν)` (and `(logitμ, ν)`)

For distributions related to `Beta` and `Dirichlet`, `μ` denotes the mean proportion (or mean simplex vector) and `ν` (aliased to `df`, `nu`, `κ`, `kappa`) denotes the concentration / effective sample size:

- `Beta(μ = 0.3, ν = 20.0)` ``\iff \alpha = \mu \nu = 6,\; \beta = (1 - \mu)\nu = 14`` (matching Stan's `beta_proportion(μ, κ)`)
- `BetaBinomial(n = 50, μ = 0.3, ν = 20.0)` ``\implies \mathbb{E}[Y] = n \mu = 15``
- `Dirichlet(μ = [0.2, 0.3, 0.5], ν = 20.0)` ``\iff \alpha = \nu \mu = [4, 6, 10]``
- `DirichletMultinomial(n = 50, μ = [0.2, 0.3, 0.5], ν = 20.0)` ``\implies \mathbb{E}[Y] = n \mu``
- `BetaPrime(μ = 2.0, ν = 5.0)` ``\iff \alpha = \mu \nu = 10,\; \beta = \nu + 1 = 6 \implies \mathbb{E}[X] = \mu = 2``

---

## Key Differences from Stan and `Distributions.jl`

Because Stan, `Distributions.jl`, and Wikipedia occasionally conflict with one another, `MeasureTheory.jl` resolves each conflict in favor of internal consistency and the principle of least surprise:

1. **Scale (`σ` / `β`) vs Rate (`λ`) on Positive Continuous Measures:**
   - In **Stan**, `gamma(alpha, beta)` and `exponential(beta)` use `beta` for the *rate* (inverse scale), but in `inv_gamma(alpha, beta)` it's the *scale*.
   - In **`MeasureTheory.jl`** (aligning with `Distributions.jl` and [`AffinePushfwd`](@ref)), positional 2-argument constructors `Gamma(k, σ)`, `InverseGamma(k, σ)`, and `Weibull(k, σ)` use **`σ` for scale** (`x = σ * z`), while **`λ` is always rate** (`Gamma(k = ..., λ = ...)`, `Exponential(λ = ...)`). In `Exponential(β)` and `Gumbel(μ, β)`, `β` is likewise the scale parameter. `θ` is another name for `σ` in `Gamma` and `InverseGamma`, and so is `β` in `InverseGamma`. `Gamma` has no `β`, because books disagree about whether it's a rate or a scale there.

2. **`NegativeBinomial` and `Geometric` Probability `p` Direction:**
   - In **`Distributions.jl`**, `NegativeBinomial(r, p)` and `Geometric(p)` define `p` as the *stopping* probability, so the mean ``r(1 - p)/p`` *decreases* as `p` increases.
   - In **`MeasureTheory.jl`**, `p` is the *counted-event* probability (`P(Y = k) = p^k (1 - p)` for `Geometric(p)`), so ``\mathbb{E}[Y] = r p / (1 - p) = r e^{\operatorname{logit}(p)}`` **increases monotonically** with `p`, `logitp`, and `probitp` — matching `Bernoulli`, `Binomial`, and GLM link intuition.
   - For mean-parameterized `Geometric`, `MeasureTheory.jl` uses **`Geometric(μ = ...)`** and **`Geometric(logμ = ...)`** (where ``\log\mu = \operatorname{logit}(p)``) and intentionally omits `λ` on `Geometric` so `λ` cannot be confused with an `Exponential(λ)` hazard rate.

3. **`Normal`: `λ` (Inverse Scale ``1/\sigma``) vs `τ` (Variance Precision ``1/\sigma^2``):**
   - Because `Normal` participates in [`AffinePushfwd`](@ref) (`z = λ * (x - μ)`), `Normal(μ = ..., λ = ...)` has ``\lambda = 1/\sigma`` (generalizing to the upper Cholesky precision factor ``\lambda^\top \lambda = \Lambda`` in `MvNormal`), whereas variance precision ``1/\sigma^2`` is written **`τ`** (`Normal(μ = ..., τ = ...)`).

4. **`LogNormal` and `LogitNormal` Avoid Ambiguous Positional `(μ, σ)`:**
   - In `Distributions.jl` and Stan, `LogNormal(μ, σ)` uses `μ` for ``\mathbb{E}[\log X]``, which is neither an affine location on ``X`` nor ``\mathbb{E}[X]``.
   - In **`MeasureTheory.jl`**, 0-argument `LogNormal()` (`exp ⋄ Normal()`) and `LogitNormal()` (`logistic ⋄ Normal()`) are positional, while parameterized forms use **explicit keywords**: either native ``X``-space **`LogNormal(μ = ..., ϕ = ...)`** (where ``\mu = \mathbb{E}[X]`` and ``\phi = \operatorname{Var}(X)/\mu^2``, matching `Gamma(μ = ..., ϕ = ...)`) or explicit transformed-space **`LogNormal(μ_log = ..., σ_log = ...)`** / **`LogitNormal(μ_logit = ..., σ_logit = ...)`** (or pushforwards `exp ⋄ Normal(μ, σ)` and `logistic ⋄ Normal(μ, σ)`).
