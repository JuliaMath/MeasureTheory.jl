# Affine Transformations

It's very common for measures to use parameters `μ` and `σ`, for example as in `Normal(μ=3, σ=4)` or `StudentT(ν=1, μ=3, σ=4)`. In this context, `μ` and `σ` need not always refer to the mean and standard deviation (the `StudentT` measure specified above is equivalent to a [Cauchy](https://en.wikipedia.org/wiki/Cauchy_distribution) measure, so both mean and standard deviation are undefined).

In general, `μ` is a "location parameter", and `σ` is a "scale parameter". Together these parameters determine an affine transformation:

```math
f(z) = \sigma z + \mu
```

Starting with the above definition, we'll use `z` to represent an "un-transformed" variable, typically coming from a measure which has neither a location nor a scale parameter, for example `Normal()`.

Affine transformations are often ambiguously referred to as "linear transformations". In fact, an affine transformation is ["the composition of two functions: a translation and a linear map"](https://en.wikipedia.org/wiki/Affine_transformation#Representation) in the stricter algebraic sense: for a function `f` to be linear requires
`f(a * x + b * y) = a * f(x) + b * f(y)`
for scalars `a` and `b`. For an affine function
`f(z) = σ * z + μ`, where the linear map is defined by `σ` and the translation by `μ`,
linearity holds only if the translation component `μ` is equal to zero.


## Cholesky-based parameterizations

If the "un-transformed" `z` is univariate, things are relatively simple. But it's important our approach handle the multivariate case as well.

In the literature, it's common for a multivariate normal distribution to be parameterized by a mean `μ` and covariance matrix `Σ`. This is mathematically convenient, but leads to an `O(n³)` [Cholesky decomposition](https://en.wikipedia.org/wiki/Cholesky_decomposition), which becomes a significant bottleneck to compute as `n` gets large.

While `MeasureTheory.jl` includes a parameterization using `Σ` (passed as a `Cholesky` factorization), we prefer to work directly in terms of its lower Cholesky factor `σ`.

To see the relationship between our `σ` parameterization and the likely more familiar `Σ` parameterization, let `σ` be a lower-triangular matrix satisfying

```math
\sigma \sigma^\top = \Sigma
```

Then given a (multivariate) standard normal `z`, the covariance matrix of `σ * z + μ` is

```math
\mathbb{V}[\sigma z + \mu] = \Sigma
```

The one-dimensional case where we have

```math
\mathbb{V}[\sigma z + \mu] = \sigma^2
```

shows that the lower Cholesky factor of the covariance generalizes the concept of standard deviation, completing the link between `σ` and `Σ`.

## The "Cholesky precision" parameterization

The `(μ, σ)` parameterization is especially convenient for random sampling. Any variate `z ~ Normal()` determines an `x ~ Normal(μ, σ)` through the affine transformation

```math
x = \sigma z + \mu
```

The log-density transformation of a `Normal` with parameters `μ, σ` does not follow as directly. Starting with an `x`, we need to find `z` using

```math
z = \sigma^{-1}(x - \mu)
```

so the normalized log-density (`logdensityof`) is

```julia
logdensityof(d, x) == logdensityof(Normal()^length(x), d.σ \ (x - d.μ)) - first(logabsdet(d.σ))
```

Here `-log|det(σ)|` is the "log absolute Jacobian", required to account for the stretching of the space. (Internally, `AffinePushfwd` places `-logjac(d)` in `basemeasure(d)` so `logdensity_def` only evaluates the standardized quadratic form.)

The above requires solving a linear system, which adds some overhead. Even with the convenience of a lower-triangular system, it's still not quite as efficient as multiplication.

In addition to the covariance `Σ`, it's also common to parameterize a multivariate normal by its _precision matrix_, defined as the inverse of the covariance matrix, `Λ = Σ⁻¹`. Similar to our use of `σ` for the lower Cholesky factor of `Σ`, we'll use `λ` for the upper Cholesky factor of `Λ` (satisfying `λ' * λ = Λ`).

This parameterization enables more efficient calculation of the log-density using only multiplication and addition,

```julia
logdensityof(d, x) == logdensityof(Normal()^length(x), d.λ * (x - d.μ)) + first(logabsdet(d.λ))
```

## `AffineTransform`

Transforms like `z ↦ σ * z + μ` and `z ↦ λ \ z + μ` can be specified in `MeasureTheory.jl` using an `AffineTransform`. For example,

```julia
julia> f = AffineTransform((μ = 3.0, σ = 2.0))
AffineTransform(μ = 3.0, σ = 2.0)

julia> f(1.0)
5.0
```

In the univariate case this is relatively simple to invert. But if `σ` is a matrix, matrix inversion becomes necessary. This is not always desirable as lower-triangular matrices are costly to invert explicitly.

With multiple parameterizations of a given family of measures, we can work around these issues. The inverse transform of a `(μ, σ)` transform is expressed in terms of `(μ, λ)`, and vice-versa. So

```julia
julia> f⁻¹ = inverse(f)
AffineTransform(μ = -1.5, λ = 2.0)

julia> f(f⁻¹(4))
4.0

julia> f⁻¹(f(4))
4.0
```

## `AffinePushfwd`

Of particular interest (the whole point of all of this, really) is to have a natural way to work with affine transformations of measures. In accordance with the principle of "common things should have shorter names", we call this `AffinePushfwd`.

The structure of `AffinePushfwd` is relatively simple:

```julia
struct AffinePushfwd{N,M,T} <: MeasureBase.AbstractPushforward
    f::AffineTransform{N,T}
    parent::M
end
```

### Relationship to `MeasureBase` and `AffineMaps.jl`

`MeasureBase.jl` provides a package extension for `AffineMaps.jl` (`pushfwd(::AbstractAffineMap, μ)`). `MeasureTheory`'s `AffinePushfwd` complements it with features tailored to parameterized probability distributions (such as `Normal`, `Cauchy`, `StudentT`, `Laplace`, and `MvNormal`):

- **Direct `(μ, σ)` and `(μ, λ)` parameterizations**: Supports both scale (`σ`, e.g. lower Cholesky factor) and precision (`λ`, e.g. upper Cholesky precision factor), as well as `Cholesky` and `LU` `Factorization`s directly, without materializing explicit matrix inverses.
- **Lower-dimensional affine subspace embeddings**: Full-column-rank tall rectangular transforms `f : ℝⁿ → ℝᵐ` (`m > n`) automatically adapt their root measure to `SubspaceLebesgue` (intrinsic `n`-dimensional Euclidean volume on the image subspace), enabling support checks and Radon-Nikodym relative densities (`logdensity_rel`) between measures supported on the same affine subspace.
- **Batched evaluation and `MeasureBase` traits**: `AffinePushfwd` implements `getdof`, `fast_dof`, `Adapt`, and bulk batched kernels (`logdensities`, batched `rand(d^dims)`, and batched `transport_to`).
