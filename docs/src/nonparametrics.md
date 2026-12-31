```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# Bayesian Nonparametrics & Sufficient Statistics

This page is about models whose number of parameters grows with the data, such as mixtures with an unknown number of components. The tools for them are infinite sequences that are computed when they're needed, sufficient statistics that can add and remove a point in ``O(1)`` time, `prior | stat` for posteriors, and `prior ▷ likelihood` for marginal distributions.

---

## 1. The Unit Power-Law Specialization (`Beta(α = α)`)

Traditional stick breaking draws break proportions $B'_k \sim \mathrm{Beta}(1, \alpha)$ and multiplies the surviving mass by $1 - B'_k$. Notice that $B_k = 1 - B'_k \sim \mathrm{Beta}(\alpha, 1)$, which has the *unit power-law* density on $[0, 1]$:

$$f(x \mid \alpha) = \alpha x^{\alpha - 1}.$$

Working directly with `Beta(α = α)` (the compile-time `Beta{(:α,)}` specialization of [`Beta`](@ref)) unlocks several advantages:
- **Fast density & CDF**: $\log f(x \mid \alpha) = \log\alpha + (\alpha - 1)\log x$ and $F(x \mid \alpha) = x^\alpha$ without special functions.
- **Single-exponential sampling**: $X = \exp(-E / \alpha)$ for $E \sim \mathrm{Exponential}()$, avoiding two Gamma draws.
- **A `Gamma` conjugate prior**: With $\alpha \sim \mathrm{Gamma}(k, \lambda)$ and observations $x_1, \dots, x_n \stackrel{\text{iid}}{\sim} \mathrm{Beta}(\alpha = \alpha)$,

$$f(\alpha \mid x_{1:n}) \propto \alpha^{k - 1} e^{-\lambda \alpha} \prod_{i=1}^n \alpha x_i^{\alpha - 1} = \alpha^{(k + n) - 1} \exp\!\left(-(\lambda - \textstyle\sum_{i=1}^n \log x_i)\alpha\right),$$

so $(\alpha \mid x_{1:n}) \sim \mathrm{Gamma}(k + n,\; \lambda - \sum_{i=1}^n \log x_i)$. The prior can have any of the parameterizations of [`Gamma`](@ref), and the posterior has the same one:

```jldoctest
julia> s_beta = suffstat(iid(Beta(α = 2.0)), [0.5, 0.25, 0.8]);

julia> Gamma(k = 1.0, λ = 1.0) | s_beta
Gamma(k = 4.0, λ = 3.30259)
```

---

## 2. Lazy Infinite Sequences & `InfiniteArrays.jl`

Nonparametric objects—stick weights, cluster atoms, and infinite trajectories—are represented lazily as subtypes of [`AbstractInfiniteVector`](@ref):

- [`InfiniteFill`](@ref)`(val)`: constant infinite sequence `(val, val, ...)`.
- [`InfiniteVector`](@ref)`(f)`: memoized sequence extending on demand via `f(index)`.
- [`InfiniteSampleVector`](@ref)`(rng, measures)` and [`IIDSample`](@ref)`(rng, μ)`: lazy random draws backed by an independent forked `Xoshiro` stream so indexing `v[1:10]` is deterministic and never mutates the caller's RNG state afterward.
- [`BroadcastedInfiniteVector`](@ref): lazy broadcasting `f.(v)` (including `rand.(rng, measures)`), plus lazy composition `values[indices]` via [`InfiniteIndexed`](@ref).
- [`logprod`](@ref)`(x)`: computes $\sum_j \log x_j$ by accumulating floating-point significands and binary exponents separately to prevent intermediate product underflow.

Loading `InfiniteArrays.jl` activates `MeasureTheoryInfiniteArraysExt`, providing `length(v) == ℵ₀`, `axes(v) == (OneToInf(),)`, `AbstractVector(v)`, and power syntax `μ^ℵ₀ == iid(μ)`:

```jldoctest
julia> seq = InfiniteVector(k -> k^2);

julia> seq[1:5]
5-element Vector{Int64}:
  1
  4
  9
 16
 25
```

---

## 3. Countable Product Measure (`iid` / `IID`)

[`iid`](@ref) unifies countable cylinder-set product measures with finite power-measure sugar:

- `iid(μ)` constructs [`IID`](@ref)`(μ)`, whose draws `rand(rng, iid(μ))` are lazy [`IIDSample`](@ref) sequences and whose `logdensityof(iid(μ), xs)` is the density of the first `length(xs)` values. `xs` can also be a sufficient statistic, and then this takes $O(1)$ time.
- `iid(μ, n...)` and curried `iid(n...)` construct finite `PowerMeasure`s `μ^n`.

```jldoctest
julia> xs = [-1.0, 0.5, 2.0];

julia> d_inf = iid(Normal(1.0, 2.0));

julia> logdensityof(d_inf, xs) ≈ logdensityof(Normal(1.0, 2.0)^3, xs)
true

julia> logdensity_rel(d_inf, Normal(0.0, 2.0)^3, xs) ≈ logdensity_rel(Normal(1.0, 2.0)^3, Normal(0.0, 2.0)^3, xs)
true
```

---

## 4. Stick-Breaking Processes (`StickBreaking`, `StickCCDF`, `StickSequence`)

### The Remaining-Mass Recurrence

Storing stick weights $W_k$ directly and subtracting from `1.0` accumulates floating-point error. Instead, [`StickCCDF`](@ref) stores the monotone decreasing **remaining mass sequence** $R = (R_1, R_2, \dots)$, and [`StickSequence`](@ref) recovers the stick weights $W_k$ as adjacent differences in $O(1)$ time:

$$R_1 = 1, \qquad R_{k+1} = R_k B_k, \qquad W_k = R_k - R_{k+1},$$

where $B_k \sim \mathrm{Beta}(\alpha + k d,\; 1 - d)$ for concentration $\alpha$ and Pitman-Yor discount $0 \le d < 1$ ($\alpha > -d$). When $d = 0$, $B_k \sim \mathrm{Beta}(\alpha = \alpha)$ reduces to the standard Dirichlet process $\mathrm{GEM}(\alpha)$ stick-breaking distribution.

[`StickBreaking`](@ref)`(α, d = 0)` is the measure over such stick weight sequences:
- `rand(rng, StickBreaking(α, d))` returns a lazy [`StickSequence`](@ref).
- `logdensityof(StickBreaking(α, d), [w₁, ..., w_K])` is the log-density of the first $K$ weights, which must be positive and have a sum below 1. It includes the Jacobian of the change of variables, $-\sum_{k=1}^K \log R_k$.

```jldoctest
julia> sb = StickBreaking(2.0);

julia> w = [0.3, 0.2]; # R₁ = 1.0, R₂ = 0.7 (b₁ = 0.7), R₃ = 0.5 (b₂ = 0.5 / 0.7)

julia> expected = logdensityof(Beta(α = 2.0), 0.7) + logdensityof(Beta(α = 2.0), 0.5 / 0.7) - log(0.7);

julia> logdensityof(sb, w) ≈ expected
true
```

!!! warning "Sequences with a large discount are long"
    With $d = 0$, the remaining mass shrinks by a constant factor per stick, on average. With $d > 0$, it only shrinks like $k^{1 - 1/d}$: for $d = 0.9$, about 13% of the mass is left after a million sticks. A draw from such sticks can take a lot of memory, and is an error if it would need more than $2^{27}$ sticks. [`PitmanYorProcess`](@ref)`(α, d)` without a base measure doesn't need the sticks.

### Choosing a Stick (`StickBreakingDiscrete`)

Given `sticks::StickSequence`, [`StickBreakingDiscrete`](@ref)`(sticks)`—also constructed directly via `Categorical(sticks)`—is the discrete distribution $P(X = k \mid S) = W_k$ on $\{1, 2, \dots\}$.

Rather than flipping a coin at every stick $1, 2, \dots, k$, a draw takes a $U \sim \mathrm{Uniform}(0, 1)$ and searches for $X = \max\{k : R_k \ge U\}$, which takes $O(\log K)$ time. The sequence $R$ is extended only if $U$ is below its last value so far. `smf`, `invsmf` and the other functions of a CDF work the same way.

### The Stick-Breaking Posterior

Viewing each observation $X_i \sim \mathrm{StickBreakingDiscrete}(S)$ as a sequence of trials—passing stick $k$ whenever $X_i > k$ ($a_k = \#\{i : X_i > k\}$) and stopping at stick $k$ whenever $X_i = k$ ($b_k = \#\{i : X_i = k\}$)—yields the conjugate Beta update on every realized stick:

$$(B_k \mid X_{1:N}) \sim \mathrm{Beta}(\alpha + k d + a_k,\; 1 - d + b_k).$$

`StickBreaking` stores these `(dα, dβ)` increments in a finite prefix field so priors and posteriors share the exact same type:

```jldoctest
julia> counts = getcounts([1, 3, 1, 2]);

julia> sb_post = StickBreaking(2.0) | counts
StickBreaking(2.0, 0.0, [(2.0, 2.0), (1.0, 1.0), (0.0, 1.0)])
```

---

## 5. Marginalizing Over Stick Breaking (`▷` / `mbind`)

### Single-Observation Predictive (`StickBreakingPredictive`)

Integrating out $S \sim \mathrm{StickBreaking}$ via `sb ▷ StickBreakingDiscrete` (or `sb ▷ Categorical`) yields [`StickBreakingPredictive`](@ref). Writing $\alpha_k = \alpha + k d + \Delta\alpha_k$ and $\beta_k = 1 - d + \Delta\beta_k$ for the Beta parameters of the $k$-th survival fraction $B_k \sim \mathrm{Beta}(\alpha_k, \beta_k)$ (so $1 - B_k \sim \mathrm{Beta}(\beta_k, \alpha_k)$ is the broken-off fraction), the predictive probabilities have the closed form:

$$P(X = k) = \frac{\beta_k}{\alpha_k + \beta_k} \prod_{i=1}^{k-1} \frac{\alpha_i}{\alpha_i + \beta_i}.$$

When $d = 0$, the unobserved tail beyond the conditioned prefix is a geometric distribution with pass probability $\alpha / (\alpha + 1)$, enabling $O(1)$ tail density evaluation and $O(1)$ geometric-jump sampling. For an unconditioned prior ($d = 0$, empty prefix), independent draws from this marginalized predictive—`iid(StickBreaking(α) ▷ StickBreakingDiscrete)` (*fresh* sticks per draw)—have likelihood $\prod_{i=1}^N \alpha^{X_i - 1} / (\alpha + 1)^{X_i}$, summarized by [`StickBreakingPredictiveSuffStat`](@ref)`(N, ∑(X_i - 1))` with [`BetaPrime`](@ref) as the conjugate prior of $\alpha$:

```jldoctest
julia> fresh_pred = iid(StickBreaking(2.0) ▷ StickBreakingDiscrete);

julia> pstat = suffstat(fresh_pred, [1, 3, 2])
StickBreakingPredictiveSuffStat(3, 3)

julia> BetaPrime(1.0, 1.0) | pstat
BetaPrime(α = 4.0, β = 4.0)
```

### Joint Multi-Observation Predictive (`StickBreakingIIDPredictive`)

In contrast, when multiple observations $X_{1:N} \stackrel{\text{iid}}{\sim} \mathrm{StickBreakingDiscrete}(S)$ share a **single** latent stick sequence $S \sim \mathrm{StickBreaking}(\alpha, d)$, the stick Beta parameters update after each draw. Using the rising factorial $x^{\overline{m}} = \Gamma(x + m)/\Gamma(x)$, integrating out the shared $S$ via `sb ▷ (iid ∘ StickBreakingDiscrete)` produces [`StickBreakingIIDPredictive`](@ref):

$$P(X_{1:N}) = \prod_{k \ge 1} \frac{\alpha_k^{\overline{a_k}}\,\beta_k^{\overline{b_k}}}{(\alpha_k + \beta_k)^{\overline{a_k + b_k}}}.$$

Note the distinction between *shared* and *fresh* randomness: for $N \ge 2$ (under an unconditioned $d = 0$ prior), the rising-factorial denominator $(\alpha + 1)^{\overline{a_k + b_k}} = (\alpha + 1)(\alpha + 2)\cdots$ introduces shifted factors such as $(\alpha + 2)^{-1}$ (for example, $P(X_1 = 1, X_2 = 1 \mid \alpha) = \mathbb{E}[(1 - B_1)^2] = \frac{2}{(\alpha + 1)(\alpha + 2)}$), so `BetaPrime` is conjugate to `iid(StickBreaking(α) ▷ StickBreakingDiscrete)` (`StickBreakingPredictiveSuffStat`), *not* to `StickBreaking(α) ▷ (iid ∘ StickBreakingDiscrete)` (`StickBreakingDiscreteSuffStat`):

```jldoctest
julia> joint_pred = StickBreaking(2.0) ▷ (iid ∘ StickBreakingDiscrete);

julia> round(logdensityof(joint_pred, [1, 2, 1]); digits = 6)
-3.806662
```

---

## 6. Dirichlet, Pitman-Yor & Mixture Processes

[`DirichletProcess`](@ref) and [`PitmanYorProcess`](@ref) (along with [`ChineseRestaurant`](@ref)) support two complementary forms depending on whether a base measure $G_0$ is supplied:

### Partition / Chinese Restaurant Form (No Base Measure)

- `dp = DirichletProcess(α)` and `py = PitmanYorProcess(α, d)` define exchangeable partition measures over integer cluster assignments $(z_1, z_2, \dots)$.
- `rand(rng, dp)` returns a lazy [`InfiniteAssignment`](@ref) generated sequentially from the Chinese Restaurant / Pitman-Yor urn.
- `logdensityof(dp, z)` evaluates Pitman's **Exchangeable Partition Probability Function** ([`log_eppf`](@ref)) on canonical assignment prefixes (`z₁ = 1`, `1 ≤ z_i ≤ 1 + max_{j < i} z_j`).
- `dp | counts` (where `counts` is a [`CountVector`](@ref)) is the one-step conditional distribution over [`OldCat`](@ref)`(j)` ($P = (c_j - d)/(n + \alpha)$) and [`NewCat`](@ref) ($P = (\alpha + K d)/(n + \alpha)$).
- [`expected_distinct`](@ref)`(proc, n)` computes the expected number of occupied clusters in $n$ draws.

```jldoctest
julia> py = PitmanYorProcess(1.5, 0.25);

julia> round(logdensityof(py, [1, 1, 2, 1]); digits = 6) == round(log_eppf(py, [3, 1]); digits = 6)
true

julia> step = py | getcounts([1, 1, 2]);

julia> exp(logdensityof(step, OldCat(1))) + exp(logdensityof(step, OldCat(2))) + exp(logdensityof(step, NewCat)) ≈ 1.0
true
```

### Random Discrete Measure Form (With Base Measure $G_0$)

Passing a base measure `dp = DirichletProcess(α, G₀)` or `py = PitmanYorProcess(α, d, G₀)` defines a distribution over random discrete probability measures:

$$G = \sum_{k=1}^\infty W_k\,\delta_{\theta_k}, \qquad W \sim \mathrm{GEM}(\alpha, d),\quad \theta_k \stackrel{\text{iid}}{\sim} G_0.$$

Sampling `G = rand(rng, dp)` returns an [`AtomicMeasure`](@ref) pairing lazy `G.sticks` with lazy `G.atoms`, from which clustered parameters `θ = rand(rng, G)` can be drawn directly.

### Generative Infinite Mixtures (`MixtureProcess`)

[`MixtureProcess`](@ref)`(κ, prior, process)` combines an observation kernel `κ` (such as `θ -> Normal(θ.μ, θ.σ)`), a component parameter prior `G₀`, and a partition or stick-breaking process (`DirichletProcess(α)`, `PitmanYorProcess(α, d)`, or `StickBreaking(α, d)`). Drawing `mix = rand(rng, mp)` returns a lazy [`InfiniteMixtureSample`](@ref) exposing `mix.assignments`, `mix.components`, and `mix.samples` (and indexing `mix[1:n]` yields the first $n$ observations).

---

## 7. Online Sufficient Statistics & Conjugate Conditioning

A collapsed Gibbs sampler takes a point out of its cluster ([`delete`](@ref)) and puts it into another one ([`insert`](@ref)), so both need to be fast. They take $O(1)$ time. `merge` combines the statistics of two sets of data, and `prior | stat` is the posterior. A prior keeps its parameterization, so `Gamma(k, σ)` becomes another `Gamma(k, σ)`:

| Sufficient Statistic | Likelihood Family | Conjugate Prior(s) (`prior \| stat`) | Marginal Predictive |
|:---|:---|:---|:---|
| [`BetaAlphaSuffStat`](@ref) | `iid(Beta(α = α))` | [`Gamma`](@ref) | — |
| [`BetaBetaSuffStat`](@ref) | `iid(Beta(β = β))` | [`Gamma`](@ref) | — |
| [`NormalSuffStat`](@ref) | `iid(Normal(...))` (all 11 forms) | [`NormalInvChiSq`](@ref), `(μ = Lebesgue(), σ = ScaleFree())` | `post ▷ Normal` $\to$ [`StudentT`](@ref) |
| [`BernoulliSuffStat`](@ref) | `iid(Bernoulli(...))` | [`Beta`](@ref) | `post ▷ Bernoulli` |
| [`PoissonSuffStat`](@ref) | `iid(Poisson(...))` | [`Gamma`](@ref) | `post ▷ Poisson` $\to$ [`NegativeBinomial`](@ref) |
| [`CategoricalSuffStat`](@ref) | `iid(Categorical(...))` | [`Dirichlet`](@ref) | `post ▷ Categorical`, [`logpredictive`](@ref), [`log_dirichlet_multinomial`](@ref) |
| [`StickBreakingSuffStat`](@ref) | `StickBreaking(α)` prefix (`d = 0` only) | [`Gamma`](@ref) | — |
| [`StickBreakingDiscreteSuffStat`](@ref) | `iid(StickBreakingDiscrete(S))` (shared `S`) | `StickBreaking(α, d)` | `post ▷ StickBreakingDiscrete` |
| [`StickBreakingPredictiveSuffStat`](@ref) | `iid(StickBreaking(α) ▷ StickBreakingDiscrete)` (fresh sticks) | [`BetaPrime`](@ref)`(a, b)` | — |

```jldoctest
julia> s = suffstat(iid(Normal()), [1.0, 2.0, 3.0]);

julia> s2 = delete(insert(s, 10.0), 10.0);

julia> n_obs(s2) == 3 && mean(s2) ≈ 2.0 && var(s2) ≈ 1.0
true

julia> Beta(1.0, 1.0) | suffstat(iid(Bernoulli()), [true, false, true, true])
Beta(α = 4.0, β = 2.0)

julia> (Gamma(k = 2.0, λ = 1.0) | suffstat(iid(Poisson()), [3, 0, 4])) ▷ Poisson
NegativeBinomial(r = 9.0, p = 0.2)

julia> cs = suffstat(iid(Categorical(3)), [1, 2, 1, 3]);

julia> Dirichlet(3, 1.0) | cs
Dirichlet(α = [3.0, 2.0, 2.0],)

julia> (Dirichlet(3, 1.0) | cs) ▷ Categorical
Categorical(p = [0.428571, 0.285714, 0.285714],)
```
