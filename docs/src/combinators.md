```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# Combinators & Decorators

`MeasureTheory.jl` provides algebraic combinators and measure decorators that preserve exact reference-measure tracking, automatic differentiation (`ForwardDiff.Dual`), and batched evaluation.

## Product Measures, Power Measures, and `For`

### Power Measures (`^`) and `ProductMeasure`

Independent identically distributed arrays of fixed dimensions use `^`:

```jldoctest
julia> d = Normal(0.0, 2.0)^(2, 3);

julia> size(testvalue(d))
(2, 3)

julia> logdensityof(Normal()^3, [0.0, 1.0, -1.0]) ≈ sum(logdensityof.(Ref(Normal()), [0.0, 1.0, -1.0]))
true
```

Heterogeneous collections of measures combine via `productmeasure` over `Tuple`s, `NamedTuple`s, or arrays (or via the binary/vararg operator `μ₁ ⊗ μ₂` from `MeasureBase.MeasureOperators` for `Tuple` products):

```jldoctest
julia> prior = productmeasure((α = Normal(0.0, 5.0), σ = HalfCauchy(2.5)));

julia> insupportof(prior, (α = -1.2, σ = 0.8))
true
```

### Indexed Product Measures with `For`

[`For`](@ref) builds indexed product measures lazily (backed by `MappedArrays` or generators) without allocating an intermediate array of measure structs, and evaluates host scalar log-densities in a zero-allocation loop:

```jldoctest
julia> xs = [-1.0, 0.0, 1.0, 2.0];

julia> reg = For(xs) do x
           Normal(μ = 2.0 * x + 1.0, σ = 0.5)
       end;

julia> y = [-1.0, 1.0, 3.0, 5.0];

julia> logdensityof(reg, y) ≈ 4 * logdensityof(Normal(0.0, 0.5), 0.0)
true
```

Passing integer dimensions `For(f, m, n)` indexes over `CartesianIndices((m, n))`, producing `(m, n)`-shaped variates.

## Order Statistics (`Sorted`, `OrderStatistic`, and `Ordered`)

- [`Sorted`](@ref)`(μ, n)` represents the joint distribution of all `n` independent draws from a scalar probability measure `μ` sorted into non-decreasing order $x_1 \le x_2 \le \dots \le x_n$. It automatically accounts for the $n!$ permutation factor (as well as tie-multiplicity factorials $1 / \prod_r m_r!$ when `μ` has discrete atoms). When `μ` is continuous, `Sorted(μ, n)` pairs with [`Ordered`](@ref) via `as(Sorted(μ, n))` (when `TransformVariables` is loaded) and implements $O(n)$ Rényi exponential-spacings transport.
- [`OrderStatistic`](@ref)`(μ, n, r)` represents the marginal distribution of the single $r$-th smallest draw $X_{(r)}$ ($1 \le r \le n$), induced by pushing $\mathrm{Beta}(r, n - r + 1)$ through `invsmf(μ, u)` (working seamlessly for both continuous and discrete `μ`).

```jldoctest
julia> s = Sorted(Exponential(), 3);

julia> insupportof(s, [0.2, 0.7, 1.4])
true

julia> insupportof(s, [0.7, 0.2, 1.4])
false

julia> logdensityof(s, [0.2, 0.7, 1.4]) ≈ logdensityof(Exponential()^3, [0.2, 0.7, 1.4]) + log(6)
true

julia> med = OrderStatistic(Uniform(), 5, 3);

julia> logdensityof(med, 0.4) ≈ logdensityof(Beta(3, 3), 0.4)
true
```

## Mixtures, Contamination, Zero-Inflation, and Missing Data

Built on `MeasureBase.SuperpositionMeasure` and `MeasureJoin`, `MeasureTheory.jl` supports mixtures whose components need not even share the same root measure (for example, mixing a continuous `Normal` or `Gamma` density with a `Dirac(0.0)` point mass):

- [`mixture`](@ref)`(weights, components)`: non-negative linear combination $\sum_{k=1}^K w_k \mu_k$ ($w_k \ge 0$) over tuples or vectors.
- [`contaminate`](@ref)`(μ, ν, ε)` (or curried `μ |> contaminate(ν, ε)`): outlier-robust $(1 - \varepsilon)\mu + \varepsilon\nu$ ($0 \le \varepsilon \le 1$).
- [`zero_inflate`](@ref)`(μ, p)` (or curried `μ |> zero_inflate(p)`): $(1 - p)\mu + p\,\delta_0$ ($0 \le p \le 1$). Because `MeasureJoin(LebesgueBase(), Dirac(0.0))` decomposes the reference measure into an atomic stratum at `0` and a continuous stratum away from `0`, `logdensityof(zero_inflate(μ, p), 0.0)` evaluates purely against the atomic stratum ($\log p$) whenever `μ` is continuous—even if `μ`'s continuous Lebesgue density vanishes or diverges at `0`.
- [`missing_at_random`](@ref)`(μ, p)` / [`MissingAtRandom`](@ref)`(μ, p)`: yields `missing` with probability $p \in [0, 1]$ and draws from $\mu$ with probability $1 - p$.

```jldoctest
julia> m_mix = mixture((0.3, 0.7), (Normal(-2.0, 1.0), Normal(2.0, 1.0)));

julia> exp(logdensityof(m_mix, 0.0)) ≈ 0.3 * exp(logdensityof(Normal(-2.0, 1.0), 0.0)) + 0.7 * exp(logdensityof(Normal(2.0, 1.0), 0.0))
true

julia> zi = Gamma(2.0, 1.0) |> zero_inflate(0.25);

julia> logdensityof(zi, 0.0) ≈ log(0.25)
true

julia> logdensityof(zi, 1.5) ≈ log(0.75) + logdensityof(Gamma(2.0, 1.0), 1.5)
true

julia> mar = Normal(1.0, 2.0) |> missing_at_random(0.1);

julia> logdensityof(mar, missing) ≈ log(0.1)
true

julia> logdensityof(mar, 1.0) ≈ log(0.9) + logdensityof(Normal(1.0, 2.0), 1.0)
true
```

Similarly, `IfElse.ifelse(Bernoulli(p), μ_true, μ_false)` forms a two-branch superposition weighted by `Bernoulli(p)`.

## Interval Truncation vs. Boundary Censoring

`MeasureTheory.jl` distinguishes two operations on bounded intervals $[\text{lo}, \text{hi}]$ that are often conflated:

1. **[`truncated`](@ref)`(μ, lo, hi)`** ($lo \le hi$): Restricts `μ` to `[lo, hi]` and *renormalizes* by dividing by $\mu([\text{lo}, \text{hi}])$ (conditioning on the event $X \in [\text{lo}, \text{hi}]$).
2. **[`censor`](@ref)`(μ, a, b)`** ($a \le b$, returning [`CensoredMeasure`](@ref) for $a < b$): Pushes `μ` forward through `x -> clamp(x, a, b)`. For $a < b$, it accumulates the lower tail mass $\mu((-\infty, a])$ onto a point mass $\delta_{a}$ and the upper tail mass $\mu([b, \infty))$ onto $\delta_{b}$, while leaving the open interior $(a, b)$ unrenormalized (when $a = b$, all mass of `μ` collapses onto $\mu(\mathbb{R})\,\delta_a$):

$$\mathrm{censor}(\mu, a, b) = \mu((-\infty, a])\,\delta_a + \mu|_{(a, b)} + \mu([b, \infty))\,\delta_b.$$

Because the interior uses `OpenInterval(a, b)`, boundary mass is never double-counted even when `μ` itself is discrete or already has atoms at `a` or `b`!

```jldoctest
julia> t_norm = truncated(Normal(), -1.0, 1.0);

julia> c_norm = censor(Normal(), -1.0, 1.0);

julia> logdensityof(c_norm, 0.0) ≈ logdensityof(Normal(), 0.0)
true

julia> logdensityof(c_norm, -1.0) ≈ log(smf(Normal(), -1.0))
true

julia> logdensityof(t_norm, 0.0) > logdensityof(Normal(), 0.0)
true
```

## Convolutions (`convolve` and `Convolution`)

[`convolve`](@ref)`(μ, ν)` constructs the distribution of $X + Y$ for independent $X \sim \mu$ and $Y \sim \nu$. Whenever an exact closed-form family exists, `convolve` simplifies algebraically:

- `Normal` + `Normal` $\to$ `Normal`
- `MvNormal` + `MvNormal` $\to$ `MvNormal` (when the summed covariance is full rank)
- `CompoundNormal` + `CompoundNormal` (with matching length `n`) $\to$ `CompoundNormal`
- `ChiSq(ν₁)` + `ChiSq(ν₂)` $\to$ `ChiSq(ν₁ + ν₂)`
- `Poisson` + `Poisson` $\to$ `Poisson`
- `Skellam` + `Skellam` (and `Poisson` + `Skellam`) $\to$ `Skellam`
- `Gamma` / `Exponential` with matching scale or rate $\to$ `Gamma`
- `Binomial` / `Bernoulli` with matching success probability (`p`, `logitp`, or `probitp`) $\to$ `Binomial`
- `NegativeBinomial` / `Geometric` with matching count probability (or matching mean-to-dispersion ratio) $\to$ `NegativeBinomial`
- `Dirac(a)` + `ν` $\to$ affine shift `affine((μ = a,), ν)`

When no closed-form reduction applies, `convolve(μ, ν)` returns [`Convolution`](@ref)`(μ, ν)` supporting exact sampling, moments (`mean`, `var`, `std`, `cov`), and measure traits (without an analytical `logdensityof` evaluator):

```jldoctest
julia> convolve(Normal(1.0, 3.0), Normal(2.0, 4.0))
Normal(μ = 3.0, σ = 5.0)

julia> convolve(Exponential(λ = 2.0), Gamma(k = 3.0, λ = 2.0))
Gamma(k = 4.0, λ = 2.0)

julia> convolve(Binomial(n = 4, logitp = 0.5), Bernoulli(logitp = 0.5))
Binomial(n = 5, logitp = 0.5)
```

## Normalization, Conditioning, and `mbind` (`▷`)

- [`normalize_and_mass`](@ref)`(μ)` factors any finite measure into `(LinearAlgebra.normalize(μ), massof(μ))`.
- `Likelihood(k, y)` and `μ | c` (`MeasureBase.condition`) represent Bayesian observation conditioning.
- `μ ▷ κ` (`MeasureBase.mbind(κ, μ)`) represents hierarchical marginalization $\int \kappa(\theta)\,d\mu(\theta)$, returning closed-form marginals when conjugate rules exist (such as `NormalInvChiSq ▷ Normal -> StudentT`, `Dirichlet ▷ Categorical -> Categorical`, and `StickBreaking ▷ StickBreakingDiscrete -> StickBreakingPredictive`).
