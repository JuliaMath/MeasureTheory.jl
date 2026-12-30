```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# Sequential & Projective Processes

Beyond fixed-dimension distributions and independent `For` products, `MeasureTheory.jl` provides sequential trajectory measures and Kolmogorov-consistent projective infinite processes.

## First-Order Markov Chains

[`MarkovChain`](@ref) (and its `do`-block friendly constructor [`markov_chain`](@ref)) represents a length-$n$ trajectory $(x_1, \dots, x_n)$ where:

$$x_1 \sim \mu_0, \qquad x_t \mid x_{t-1} \sim K(x_{t-1}) \quad (t = 2, \dots, n).$$

Log-densities are evaluated by the chain rule relative to the trajectory reference measure (`LebesgueBase()^n` for scalar continuous kernels, `CountingBase()^n` for scalar discrete kernels, or an `OpaqueRoot` trajectory reference for multivariate/structured state spaces). When `TransformVariables` is loaded, `as(mc)` produces a vector bijection whenever the transition support is state-independent and matches the initial distribution's support:

```jldoctest
julia> mc = markov_chain(Normal(0.0, 1.0), 4) do x_prev
           Normal(0.8 * x_prev, 0.5)
       end;

julia> xs = [0.0, 0.4, 0.2, -0.1];

julia> expected = logdensityof(Normal(0.0, 1.0), 0.0) +
                  logdensityof(Normal(0.0, 0.5), 0.4) +
                  logdensityof(Normal(0.32, 0.5), 0.2) +
                  logdensityof(Normal(0.16, 0.5), -0.1);

julia> logdensityof(mc, xs) ≈ expected
true
```

## Autoregressive Sequences & Kernel Interpolation

When each step depends on the *entire growing history* rather than just the previous state, [`Autoregressive`](@ref) / [`autoregressive`](@ref)`(kernel, prefix, n)` models $n$ steps $(x_1, \dots, x_n)$ conditioned on an initial `prefix`:

$$x_t \mid \text{prefix}, x_{1:t-1} \sim K(\mathrm{vcat}(\text{prefix}, x_{1:t-1})).$$

Transition kernels can also be blended convexly with [`interpolate_kernels`](@ref)`(k1, k2, λ)`, where `λ` is either a scalar weight in `[0, 1]` or a context-dependent function `λ(ctx)`:

```jldoctest
julia> k_local = ctx -> Normal(last(ctx), 0.5);

julia> k_mean  = ctx -> Normal(sum(ctx) / length(ctx), 1.0);

julia> k_mix   = interpolate_kernels(k_local, k_mean, 0.75);

julia> ar = autoregressive(k_mix, [0.0, 1.0], 2);

julia> insupportof(ar, [0.8, 0.6])
true
```

## Projective Infinite Processes

Infinite-dimensional stochastic processes—such as an unindexed family of i.i.d. coordinates over $\mathbb{Z}$ or a Gaussian process over $\mathbb{R}$—lack a canonical $\sigma$-finite ambient reference measure analogous to finite-dimensional Lebesgue measure. By **Kakutani's dichotomy** (for countable product measures) and the **Feldman–Hájek theorem** (for Gaussian processes), two process laws are either mutually absolutely continuous or mutually singular ($P \perp Q$); while certain families (such as $\ell^2$-mean shifts of unit-variance Gaussian sequences) share a reference probability law, scale-varying families admit no common $\sigma$-finite dominating measure across parameters.

`MeasureTheory.jl` separates the two fundamental operations on projective processes cleanly:

1. **Lazy, extensionally consistent sampling (`rand`)**: Drawing from a projective process returns a memoized object that generates coordinates on demand and *remembers* every previously queried location.
2. **Finite-dimensional marginal projection ([`project_finite`](@ref))**: Projecting onto any finite vector of query coordinates `indices` returns `(; distinct_indices, measure, slot_map)`, deduplicating repeated coordinates so `measure` is a non-degenerate finite-dimensional `PowerMeasure` or `MvNormal` ready for `logdensityof` and automatic differentiation.

### `InfiniteIID` and `MemoizedSequence`

[`InfiniteIID`](@ref)`(base)` represents the projective product $\text{base}^{\otimes \mathbb{Z}}$. Sampling yields a [`MemoizedSequence`](@ref) indexable at arbitrary (including negative or non-contiguous) integer indices:

```jldoctest
julia> proc = InfiniteIID(Normal(0.0, 1.0));

julia> proj = project_finite(proc, [10, -5, 10]);

julia> proj.distinct_indices
2-element Vector{Int64}:
 10
 -5

julia> proj.slot_map
3-element Vector{Int64}:
 1
 2
 1

julia> logdensityof(proj.measure, [0.5, -0.5]) ≈ 2 * logdensityof(Normal(), 0.5)
true
```

### `InfiniteGaussianProcess` and `MemoizedGPRealization`

[`InfiniteGaussianProcess`](@ref)`(mean_fn, kernel_fn; jitter = 1e-10)` specifies a Gaussian process over $\mathbb{R}$ (where `jitter * I` adds diagonal covariance stabilization for numerical positive-definiteness during Cholesky factorization).
- Calling `f = rand(rng, gp)` returns a callable and indexable [`MemoizedGPRealization`](@ref): querying `f(x)` or `f[xs]` draws from the exact conditional Gaussian distribution given all previously realized pairs `(r.xs, r.fs)` and caches the draw so `f(x) == f(x)` always holds.
- Calling `project_finite(gp, xs)` builds the finite-dimensional [`MvNormal`](@ref) over the distinct coordinates in `xs`:

```jldoctest
julia> rbf(x, y) = exp(-0.5 * (x - y)^2);

julia> gp = InfiniteGaussianProcess(zero, rbf; jitter = 1e-8);

julia> proj = project_finite(gp, [0.0, 1.0, 0.0]);

julia> length(proj.distinct_indices)
2

julia> proj.slot_map
3-element Vector{Int64}:
 1
 2
 1

julia> round(logdensityof(proj.measure, [0.0, 0.0]); digits = 3)
-1.609
```
