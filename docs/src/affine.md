```@meta
CurrentModule = MeasureTheory
```

# Affine Transformations

Many measures have a location `μ` and a scale `σ`. If `z` is a draw from `Normal()`, then `σ * z + μ` is one from `Normal(μ, σ)`. Such a function, a scaling followed by a shift, is called _affine_.

This page describes how to use affine functions with any measure, what changes when `z` is a vector, and how to choose between the different ways to write the scale.

## Shifting and scaling a measure

Families like `Normal`, `StudentT`, `Cauchy`, `Laplace` and `Logistic` have `μ` and `σ` built in. [`affine`](@ref) does the same for every other measure:

```jldoctest affine
julia> using MeasureTheory

julia> d = affine((μ = 1.0, σ = 2.0), Gamma(k = 2.0));

julia> densityof(d, 4.0)
0.1673476201113224

julia> densityof(Gamma(k = 2.0), (4.0 - 1.0) / 2.0) / 2.0 ≈ densityof(d, 4.0)
true
```

To evaluate this density, first move the value back to the original measure. Then divide the density by 2, because the same probability is now spread over twice the length.

A point with positive probability keeps its mass. For example, add a 30% chance of getting zero and apply the same map. The point moves from 0 to 1. Elsewhere the continuous density still picks up the factor of one half.

```jldoctest affine
julia> original = zero_inflate(Gamma(k = 2.0), 0.3);

julia> shifted = affine((μ = 1.0, σ = 2.0), original);

julia> densityof(shifted, 1.0) ≈ 0.3
true

julia> densityof(shifted, 4.0) ≈ densityof(original, 1.5) / 2
true
```

For the original continuous example `d`, you can also compute cumulative probabilities and quantiles.

```jldoctest affine
julia> smf(d, 4.0), invsmf(d, 0.5)
(0.4421745996289254, 4.356693980033322)
```

In `StudentT(ν = 1.0, μ = 3.0, σ = 4.0)`, the parameters `μ` and `σ` aren't the mean and the standard deviation. This measure has neither. They're a location and a scale, and that's all that the names promise.

## Dividing instead of multiplying

The scale can also be written as its inverse, `λ`. Then the function is `z / λ + μ`:

```jldoctest affine
julia> by_scale, by_inverse = Normal(μ = 1.0, σ = 0.25), Normal(μ = 1.0, λ = 4.0);

julia> logdensityof(by_scale, 1.3) ≈ logdensityof(by_inverse, 1.3)
true
```

For a single number this hardly matters. For vectors, it decides how much work it takes to evaluate the density.

## Vectors

If `z` is a vector of independent standard normals, then `σ * z + μ` has a multivariate normal distribution. Now `μ` is a vector, and `σ` is a matrix:

```jldoctest affine
julia> d = MvNormal(μ = [1.0, 2.0], σ = [2.0 0.0; 1.0 1.5]);

julia> logdensityof(d, [2.0, 2.5])
-3.061489355077455
```

The covariance matrix of this measure is

```math
\Sigma = \sigma \sigma^\top,
```

so `σ` plays the role of the standard deviation in one dimension, where the variance is ``\sigma^2``. For a given `Σ`, a lower triangular `σ` with this property is called its Cholesky factor.

To get the density at `x`, the measure has to find the `z` that `x` came from. With `σ`, that takes solving a system of equations. With its inverse `λ`, it's a multiplication:

| Parameter | Meaning | `z` for a given `x` |
|:---|:---|:---|
| `σ` | ``\sigma \sigma^\top = \Sigma`` | `σ \ (x - μ)` |
| `λ` | ``\lambda^\top \lambda = \Sigma^{-1}`` | `λ * (x - μ)` |
| `Σ` | covariance | as for `σ`, after a Cholesky decomposition |
| `Λ` | precision, ``\Sigma^{-1}`` | as for `λ`, after a Cholesky decomposition |

If you have a covariance matrix, just pass it as `Σ`. Its Cholesky decomposition is computed once, when you create the measure:

```jldoctest affine
julia> Σ = [4.0 2.0; 2.0 3.25];

julia> logdensityof(MvNormal(μ = [1.0, 2.0], Σ = Σ), [2.0, 2.5])
-3.061489355077455
```

The decomposition takes time proportional to ``n^3``. So if the covariance is a parameter that you estimate, it's better to work with `σ` or `λ` directly. [`LKJCholesky`](@ref) is a prior for such a factor.

!!! warning "Coming from Distributions.jl?"
    The second argument of `MvNormal(μ, σ)` is the factor `σ`, just like the standard deviation in `Normal(μ, σ)`. For a covariance matrix, write `MvNormal(μ = μ, Σ = Σ)`.

## Example: a random walk

A random walk starts at zero, and takes a standard normal step each time. All its positions are correlated, so the covariance matrix has no zeros. But getting back to the steps is easy. They're the differences between neighbors, and as a matrix that's

```jldoctest affine
julia> using LinearAlgebra

julia> λ = Bidiagonal(ones(5), -ones(4), :L)
5×5 Bidiagonal{Float64, Vector{Float64}}:
  1.0    ⋅     ⋅     ⋅    ⋅
 -1.0   1.0    ⋅     ⋅    ⋅
   ⋅   -1.0   1.0    ⋅    ⋅
   ⋅     ⋅   -1.0   1.0   ⋅
   ⋅     ⋅     ⋅   -1.0  1.0
```

So a random walk is a multivariate normal with this `λ`:

```jldoctest affine
julia> walk = MvNormal(λ = λ);

julia> logdensityof(walk, [0.3, 0.1, 0.9, 1.4, 1.1])
-5.1496926660233635

julia> sum(logdensityof(Normal(), step) for step in (0.3, -0.2, 0.8, 0.5, -0.3))
-5.1496926660233635

julia> cov(walk)
5×5 Matrix{Float64}:
 1.0  1.0  1.0  1.0  1.0
 1.0  2.0  2.0  2.0  2.0
 1.0  2.0  3.0  3.0  3.0
 1.0  2.0  3.0  4.0  4.0
 1.0  2.0  3.0  4.0  5.0
```

The bidiagonal matrix stores just two diagonals. Multiplying by it takes time proportional to the length of the walk.

## More outputs than inputs

If `σ` has more rows than columns, the measure lives on a line or a plane inside of a larger space. Here, three measurements depend on only two random values:

```jldoctest affine
julia> flat = MvNormal(σ = [1.0 0.0; 1.0 1.0; 0.0 2.0]);

julia> insupportof(flat, [1.0, 2.0, 2.0]), insupportof(flat, [1.0, 2.0, 2.5])
(true, false)

julia> logdensityof(flat, [1.0, 2.0, 2.0])
-3.9364893550774553
```

A density in three dimensions can't describe this, because the plane has no volume. So this is a density with respect to the area on the plane ([`SubspaceLebesgue`](@ref)). Two measures on the same plane can be compared, but comparing this number with the density of an ordinary three-dimensional measure makes no sense, and [`logdensity_rel`](@ref) won't do it.

## The functions themselves

[`AffineTransform`](@ref) is the function behind all this. Its inverse is another affine function, where `σ` has become `λ`, so no matrix has to be inverted:

```jldoctest affine
julia> using InverseFunctions: inverse

julia> f = AffineTransform((μ = 3.0, σ = 2.0))
AffineTransform(μ = 3.0, σ = 2.0)

julia> inverse(f)
AffineTransform(μ = -1.5, λ = 2.0)

julia> f(1.0), inverse(f)(5.0)
(5.0, 1.0)
```

`affine((μ = 3.0, σ = 2.0), parent)` returns an [`AffinePushfwd`](@ref) with the fields `f`, a function like this one, and `parent`. Parameterized families with a location and a scale use the same code.
