```@meta
CurrentModule = MeasureTheory
```

# Transforms

Samplers and optimizers want to move freely through ``\mathbb{R}^n``. But a probability has to stay between 0 and 1, a standard deviation has to be positive, and a covariance matrix has to be positive definite. This page is about functions that get you from one to the other. There are two kinds:

- [`transport_to`](@ref) maps one measure to another. A standard normal draw becomes a draw from your prior.
- [`as`](@ref) only looks at the set of possible values, and maps ``\mathbb{R}^n`` onto it. This uses [TransformVariables.jl](https://github.com/tpapp/TransformVariables.jl).

To run the whole page, install the additional packages with `add ChangesOfVariables InverseFunctions ForwardDiff TransformVariables` at the Julia package prompt.

Our example is a prior for two parameters, a probability and a scale.

```jldoctest transforms
julia> using MeasureTheory

julia> prior = productmeasure((p = Beta(2.0, 2.0), σ = Exponential(5.0)));
```

## From one measure to another

`transport_to(ν, μ)` is a function that turns draws from `μ` into draws from `ν`. Here, it takes two standard normal values, and returns values for `p` and `σ`:

```jldoctest transforms
julia> f = transport_to(prior, StdNormal()^2);

julia> f([0.0, 0.0])
(p = 0.5, σ = 3.4657359027997265)

julia> f([1.0, -1.0])
(p = 0.7478680396182573, σ = 0.8637688951172493)
```

Zero is the median of a standard normal. In this example each coordinate uses an increasing transport, so the first result has the medians of both parameters. A transport preserves the distribution of draws. It can also reverse their order, as happens when a positive draw is mapped to its reciprocal.

The function has an inverse, and knows its log-Jacobian:

```jldoctest transforms
julia> using InverseFunctions, ChangesOfVariables

julia> inverse(f)((p = 0.3, σ = 2.0))
2-element Vector{Float64}:
 -0.7857738315244843
 -0.44079707962943687

julia> with_logabsdet_jacobian(f, [0.0, 0.0])
((p = 0.5, σ = 3.4657359027997265), 0.05924291847653551)
```

What is this good for? Suppose you want to sample from a posterior. You could tell your sampler about the prior, about the bounds of `p` and `σ`, and about their very different scales. Or you let it work with standard normals, and use `f` inside of the likelihood:

```jldoctest transforms
julia> data = (heads = [true, true, false], sizes = [1.2, 0.3, 2.6]);

julia> model(θ) = productmeasure((heads = Bernoulli(θ.p)^3, sizes = HalfNormal(θ.σ)^3));

julia> ℓ = likelihoodof(model, data);

julia> logposterior(z) = logdensityof(StdNormal()^2, z) + logdensityof(ℓ, f(z));

julia> logposterior([0.0, 0.0])
-8.668558618631403

julia> using ForwardDiff

julia> ForwardDiff.gradient(logposterior, [0.0, 0.0])
2-element Vector{Float64}:
  0.5319230405352435
 -2.6588410207446618
```

Now every `z` is valid, and all directions have the same scale. Nested sampling needs the same thing with `StdUniform()^2` in place of `StdNormal()^2`. `StdLogistic` and `StdExponential` are there too.

Targets can be scalar measures, products, powers, and [`For`](@ref), and also [`MvNormal`](@ref), [`MvStudentT`](@ref), [`CompoundNormal`](@ref), [`Dirichlet`](@ref), [`LKJCholesky`](@ref), [`NormalInvChiSq`](@ref) and [`Sorted`](@ref). They need to be continuous. To transform many points at once, use `transports(f, Z)` with a matrix `Z` that has one point in each column.

## From real numbers to possible values

If you load TransformVariables, `as(μ)` maps ``\mathbb{R}^n`` to the values that are possible under `μ`:

```jldoctest transforms
julia> import TransformVariables as TV

julia> t = as(prior)
[1:2] NamedTuple of transformations
  [1:1] :p → as𝕀
  [2:2] :σ → asℝ₊

julia> TV.transform(t, [0.0, 0.0])
(p = 0.5, σ = 1.0)

julia> TV.inverse(t, (p = 0.3, σ = 2.0))
2-element Vector{Float64}:
 -0.8472978603872036
  0.6931471805599453
```

We use `import` here, because both packages export a function called `as`.

To sample from `prior` with a method for ``\mathbb{R}^n``, the log-density needs a correction for how the transform stretches the space. TransformVariables does this for you:

```jldoctest transforms
julia> TV.transform_logdensity(t, logdensityof(prior), [0.0, 0.0])
-2.7902671654458264
```

Which transform you get depends on the measure:

| Measure | Transform | Dimension |
|:---|:---|:---|
| `Normal`, `StudentT`, `Laplace`, `Lebesgue()`, … | `asℝ` | 1 |
| `Gamma`, `Exponential`, `HalfNormal`, … | `asℝ₊` | 1 |
| `Beta`, `Uniform()` | `as𝕀` | 1 |
| `Uniform(a, b)`, `truncated(μ, a, b)` | `as(Real, a, b)` | 1 |
| Full-rank `MvNormal` or `MvStudentT` on all of ℝⁿ | array of `asℝ` | ``n`` |
| `Dirichlet` with length `k` | `UnitSimplex(k)` | ``k - 1`` |
| `Sorted(μ, n)` | [`Ordered`](@ref)`(as(μ), n)` | ``n`` |
| `LKJCholesky(k, η)` | [`CorrCholesky`](@ref)`(k)` | ``k (k - 1) / 2`` |
| `Wishart`, `InverseWishart` with size `p` | [`PSDMatrix`](@ref)`(p)` | ``p (p + 1) / 2`` |
| `Dirac(x)` | [`asConst`](@ref)`(x)` | 0 |
| `μ^n`, `For`, `productmeasure`, `markov_chain` | one transform for each value | the sum |

A tall factor in `MvNormal` or `MvStudentT` restricts the draws to a lower-dimensional affine subspace. For this case, apply the affine map to the coordinates of the standard variate as in [More outputs than inputs](@ref). For affine measures, `as(d)` requires an invertible map.

## Transforms for parameters

`as(μ)` is about the values of `μ`. [`asparams`](@ref) is about its parameters. That's useful for fitting a measure to data without a prior:

```jldoctest transforms
julia> t = asparams(Gamma{(:k, :σ)})
[1:2] NamedTuple of transformations
  [1:1] :k → asℝ₊
  [2:2] :σ → asℝ₊

julia> Gamma(TV.transform(t, [0.0, 1.0]))
Gamma(k = 1.0, σ = 2.71828)
```

This works for types like the one above, and also for measures. A parameter that can't change continuously, like the number of trials of a binomial distribution, keeps its value:

```jldoctest transforms
julia> t = asparams(Binomial(10, 0.4));

julia> Binomial(TV.transform(t, [0.0]))
Binomial(n = 10, p = 0.5)
```

You can also fix parameters yourself, with a named tuple as the second argument:

```jldoctest transforms
julia> t = asparams(Gamma{(:k, :σ)}, (k = 2.0,));

julia> TV.transform(t, [1.0])
(k = 2.0, σ = 2.718281828459045)
```

## A measure made from a transform

To use a transform from TransformVariables with [`pushfwd`](@ref), wrap it with [`tvtransform`](@ref). This gives us another way to write a log-normal distribution:

```jldoctest transforms
julia> positive = tvtransform(TV.asℝ₊);

julia> d = pushfwd(positive, Normal(0.0, 0.5));

julia> densityof(d, 2.0) ≈ densityof(LogNormal(μ_log = 0.0, σ_log = 0.5), 2.0)
true
```
