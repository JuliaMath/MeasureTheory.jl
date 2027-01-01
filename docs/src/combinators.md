```@meta
CurrentModule = MeasureTheory
```

# Combining Measures

The functions on this page build a measure from smaller ones. Whatever you build is a measure too, so you can keep going: a power of a censored mixture works just like a single `Normal`.

| To describe | Write |
|:---|:---|
| [independent draws from one measure](@ref independent) | `μ^n` or `μ^(m, n)` |
| [independent values of different kinds](@ref independent) | `productmeasure((a = μ, b = ν))` |
| [one measure for each data point](@ref for) | `For(f, xs)` |
| [a value from one of several measures](@ref mixtures) | `mixture(weights, measures)` |
| [occasional outliers](@ref mixtures) | `contaminate(μ, ν, ε)` |
| [extra zeros](@ref atoms) | `zero_inflate(μ, p)` |
| [missing values](@ref atoms) | `missing_at_random(μ, p)` |
| [an instrument with a limited range](@ref limits) | `censor(μ, lo, hi)` |
| [values that were only kept inside a range](@ref limits) | `truncated(μ, lo, hi)` |
| [a sample in increasing order](@ref order) | `Sorted(μ, n)` |
| [the `r`th smallest of `n` values](@ref order) | `OrderStatistic(μ, n, r)` |
| [the superposition of two measures](@ref sums) | `μ + ν` |
| [the distribution of a sum of independent draws](@ref sums) | `convolve(μ, ν)` |
| [a function of a random value](@ref functions) | `pushfwd(f, μ)` |
| [a parameter that is random itself](@ref marginals) | `prior ▷ model` |

The examples are about the response times of a web service, in milliseconds. A request that can be answered from the cache takes about 20 ms:

```jldoctest combinators
julia> using MeasureTheory, Statistics

julia> cached = Gamma(k = 4, σ = 5.0);

julia> mean(cached)
20.0
```

## [Independent values](@id independent)

A power of a measure describes independent draws from it. Its variates are arrays, and its log-density is the sum over the entries:

```jldoctest combinators
julia> logdensityof(cached^3, [12.0, 31.5, 18.2])
-10.519585987786357

julia> size(rand(cached^(2, 3)))
(2, 3)
```

If the values are of different kinds, use `productmeasure` with a named tuple. Tuples and arrays of measures work too.

```jldoctest combinators
julia> request = productmeasure((time = cached, failed = Bernoulli(0.01)));

julia> logdensityof(request, (time = 18.2, failed = false))
-3.175296672569709

julia> keys(rand(request))
(:time, :failed)
```

## [One measure for each data point](@id for)

In a regression, every observation has a measure of its own, which depends on some input. [`For`](@ref) takes a function from inputs to measures, and the inputs. Here, the time grows with the size of the response:

```jldoctest combinators
julia> kilobytes = [1.0, 5.0, 20.0, 50.0];

julia> transfer = For(kilobytes) do kb
           Normal(10 + 0.4kb, 2.0)
       end;

julia> mean(transfer)
4-element Vector{Float64}:
 10.4
 12.0
 18.0
 30.0

julia> logdensityof(transfer, [11.2, 9.8, 17.5, 33.0])
-8.289592855058471
```

With several arrays, as in `For(f, xs, ys)`, the function gets one element of each, like in `map`. With integers it gets indices, so `For((i, j) -> Normal(i - j, 1), 2, 3)` has 2×3 matrices as its variates.

`For` constructs each measure as needed. In this example the log-density can be evaluated in a single loop without allocating an array of measures.

To fit the line instead of assuming it, make the measure a function of its parameters. [`likelihoodof`](@ref) then turns the function and some data into a likelihood:

```jldoctest combinators
julia> line((a, b)) = For(kb -> Normal(a + b * kb, 2.0), kilobytes);

julia> ℓ = likelihoodof(line, [11.2, 9.8, 17.5, 33.0]);

julia> logdensityof(ℓ, (10.0, 0.4)), logdensityof(ℓ, (8.0, 0.5))
(-8.289592855058471, -7.452092855058471)
```

## [Mixtures and outliers](@id mixtures)

Some requests aren't in the cache, and have to go to the database. If that's 20% of them, then a request is described by a [`mixture`](@ref):

```jldoctest combinators
julia> database = Gamma(k = 3, σ = 50.0);

julia> any_request = mixture((0.8, 0.2), (cached, database));

julia> densityof(any_request, 20.0), densityof(any_request, 150.0)
(0.03147319278483774, 0.0008961672979964367)
```

A 50 ms response increases the probability of a database request from 20% to about 38%. Bayes' rule divides the database component's weighted density by the mixture density.

```jldoctest combinators
julia> 0.2 * densityof(database, 50.0) / densityof(any_request, 50.0)
0.3780055141188215
```

The weights have to add up to 1. To combine measures with any other weights, see [Weights and total mass](@ref).

[`contaminate`](@ref) is a mixture with a small weight on something wider. It keeps a single bad value from dominating a likelihood:

```jldoctest combinators
julia> clock = Normal(0.0, 0.5);

julia> robust = contaminate(clock, Normal(0.0, 10.0), 0.05);

julia> logdensityof(clock, 7.0), logdensityof(robust, 7.0)
(-98.22579135264472, -6.4622558997527095)
```

This function, like the ones in the next two sections, can also be used with `|>`, as in `clock |> contaminate(Normal(0.0, 10.0), 0.05)`.

## [Values with positive probability](@id atoms)

Mixtures can combine continuous measures with single points. [`zero_inflate`](@ref) adds an extra probability of getting exactly zero. For example, half of our requests may not wait for the database at all:

```jldoctest combinators
julia> waiting = database |> zero_inflate(0.5);

julia> densityof(waiting, 0), densityof(waiting, 100.0)
(0.5, 0.002706705664732253)
```

These two numbers mean different things. At zero, it's the probability of exactly zero. Everywhere else it's a probability per millisecond, as usual for a continuous measure. A likelihood can use both, because the same points have positive probability for every value of the parameters.

[`missing_at_random`](@ref) does the same with `missing`. You can pass data with gaps to such a measure as it is:

```jldoctest combinators
julia> logged = cached |> missing_at_random(0.1);

julia> logdensityof(logged^4, [12.0, missing, 31.5, 18.2])
-13.13825262775388
```

## [Limited ranges](@id limits)

There are two ways in which a limit can affect data, and it's important not to confuse them. Suppose we stop waiting for the database after 200 ms.

If the log then says `200`, we still know that there was a request, and that it took at least this long. That's [`censor`](@ref). All the probability beyond the limit ends up at the limit:

```jldoctest combinators
julia> stopped = database |> censor(0, 200);

julia> densityof(stopped, 200)
0.23810330555354428

julia> csmf(database, 200)
0.2381033055535443
```

For this response-time distribution, the Stieltjes measure function `smf(database, 200)` gives the probability of a response within 200 ms. Its complement `csmf(database, 200)` gives the probability of waiting longer.

But if the log only contains requests that were answered in time, we don't even know how many are missing. That's [`truncated`](@ref). The probability beyond the limit is gone, and the rest is scaled up so that the total is 1 again:

```jldoctest combinators
julia> answered = truncated(database, 0, 200);

julia> densityof(answered, 100) ≈ densityof(database, 100) / smf(database, 200)
true
```

Either limit can be infinite. Truncation needs a continuous measure with an interval probability. You can censor discrete measures too. At an upper limit `b`, censoring combines the mass already at `b` with the probability above `b`.

## [Order](@id order)

A web page needs six requests, and it's complete when the slowest one is. The `r`th smallest of `n` values is an [`OrderStatistic`](@ref). `invsmf` gives its quantiles, so we can compare the median time of a page with the median time of a request:

```jldoctest combinators
julia> page = OrderStatistic(cached, 6, 6);

julia> invsmf(cached, 0.5), invsmf(page, 0.5)
(18.360303744254477, 32.701876051749664)
```

[`Sorted`](@ref) describes all `n` values in increasing order. This is useful for parameters like the cut points of an ordinal regression, or the means of a mixture, where it says which component is which. Three distinct values can come in six different orders, which all give the same sorted values. At such a point the density is six times as high as for three independent draws. It is zero if the values are out of order.

```jldoctest combinators
julia> cuts = Sorted(Normal(), 3);

julia> densityof(cuts, [-1.0, 0.2, 0.9]) ≈ 6 * densityof(Normal()^3, [-1.0, 0.2, 0.9])
true

julia> densityof(cuts, [0.2, -1.0, 0.9])
0.0
```

For discrete draws, some values can tie. Only the distinct arrangements contribute. There are three ways to draw two zeros and a one.

```jldoctest combinators
julia> coin = Bernoulli(0.4);

julia> densityof(Sorted(coin, 3), [false, false, true]) ≈ 3 * 0.6^2 * 0.4
true
```

## [Adding measures and adding draws](@id sums)

`μ + ν` is the [superposition](@ref superpose) of two measures. It adds their masses on each set. If `μ` and `ν` are probability measures, `μ + ν` has total mass 2.

If `X` and `Y` are independent draws from those two distributions, [`convolve`](@ref) gives the distribution of `X + Y`. Its total mass is 1.

```jldoctest combinators
julia> μ, ν = Normal(1.0, 3.0), Normal(2.0, 4.0);

julia> μ + ν
SuperpositionMeasure((Normal(μ = 1.0, σ = 3.0), Normal(μ = 2.0, σ = 4.0)))

julia> convolve(μ, ν)
Normal(μ = 3.0, σ = 5.0)

julia> massof(μ + ν), massof(convolve(μ, ν))
(static(2.0), static(1.0))
```

`convolve` uses a closed form when it knows one.

```jldoctest combinators
julia> convolve(Exponential(λ = 2.0), Gamma(k = 3.0, λ = 2.0))
Gamma(k = 4.0, λ = 2.0)

julia> convolve(Poisson(2.5), Poisson(4.0))
Poisson(λ = 6.5,)
```

| `μ` | `ν` | `convolve(μ, ν)` | Condition |
|:---|:---|:---|:---|
| `Normal` | `Normal` | `Normal` | |
| `MvNormal` | `MvNormal` | `MvNormal` | the sum of the covariances has full rank |
| `CompoundNormal` | `CompoundNormal` | `CompoundNormal` | same length |
| `Gamma` or `Exponential` | `Gamma` or `Exponential` | `Gamma` | same scale or rate |
| `ChiSq` | `ChiSq` | `ChiSq` | |
| `Poisson` | `Poisson` | `Poisson` | |
| `Skellam` | `Skellam` or `Poisson` | `Skellam` | |
| `Binomial` or `Bernoulli` | `Binomial` or `Bernoulli` | `Binomial` | same probability |
| `NegativeBinomial` or `Geometric` | `NegativeBinomial` or `Geometric` | `NegativeBinomial` | same probability |
| `Dirac(a)` | any measure | `ν` shifted by `a` | |

For a sum without a closed form, you can still draw from it and compute moments when the components have them.

```jldoctest combinators
julia> total = convolve(cached, Uniform(1.0, 5.0));

julia> mean(total), std(total)
(23.0, 10.066445913694333)
```

## [Functions of a random value](@id functions)

If `x` is drawn from `μ`, then `pushfwd(f, μ)` is the measure of `f(x)`. Its density accounts for how much `f` stretches the space. The function needs an [inverse](https://github.com/JuliaMath/InverseFunctions.jl) and a [log-Jacobian](https://github.com/JuliaMath/ChangesOfVariables.jl), which the usual ones have:

```jldoctest combinators
julia> skewed = pushfwd(exp, Normal(3.0, 0.4));

julia> densityof(skewed, 20.0) ≈ densityof(Normal(3.0, 0.4), log(20.0)) / 20.0
true
```

For shifts and scales, also of vectors, see [Affine Transformations](@ref). Transforms that map one measure to another are described in [Transforms](@ref).

## [Random parameters](@id marginals)

If a parameter has a distribution of its own, `prior ▷ model` averages over it. The result describes the data alone:

```jldoctest combinators
julia> Gamma(k = 2.0, σ = 3.0) ▷ Poisson
NegativeBinomial(r = 2.0, p = 0.75)

julia> Beta(2.0, 5.0) ▷ Bernoulli
Bernoulli(p = 0.285714,)

julia> NormalInvChiSq(μ = 0.0, σ² = 2.5, κ = 1.0, ν = 4.0) ▷ Normal
StudentT(ν = 4.0, μ = 0.0, σ = 2.23607)
```

These conjugate pairs have closed forms, and so do `Dirichlet ▷ Categorical` and `StickBreaking ▷ StickBreakingDiscrete`. For other pairs you can still draw values, but there's no density. The opposite direction, from data back to the parameter, is described in [Conjugate Updates](@ref).

## Weights and total mass

Measures don't have to be probabilities. You can add them and multiply them by a number, and `massof` tells you the total mass, if it's known. [`normalize_and_mass`](@ref) splits a measure into a probability measure and its mass:

```jldoctest combinators
julia> μ = 3 * Normal() + 2 * Dirac(0.0);

julia> massof(μ), densityof(μ, 0.0)
(5.0, 2.0)

julia> normalize_and_mass(2 * Exponential())
(Exponential(), 2.0)
```

## Everything together

Here is a model for the log of our service. Requests come from the cache or from the database, we stop waiting after half a second, and 2% of the entries got lost. We don't know how many requests need the database, or how fast it is:

```jldoctest combinators
julia> entry((p, σ)) = mixture((1 - p, p), (cached, Gamma(k = 3, σ = σ))) |>
                       censor(0, 500) |>
                       missing_at_random(0.02);

julia> times = [14.0, 22.5, 500.0, missing, 18.9, 160.0, 9.1, 25.3, 212.0, 17.7];

julia> ℓ = likelihoodof(θ -> entry(θ)^10, times);

julia> logdensityof(ℓ, (0.2, 50.0)), logdensityof(ℓ, (0.3, 100.0))
(-47.40899497965441, -43.65516115301844)
```

Automatic differentiation works through all of it, so the best parameters are a few steps of Newton's method away:

```jldoctest combinators
julia> using ForwardDiff

julia> f = logdensityof(ℓ);

julia> θ = [0.3, 100.0];

julia> for _ in 1:10
           θ -= ForwardDiff.hessian(f, θ) \ ForwardDiff.gradient(f, θ)
       end

julia> θ
2-element Vector{Float64}:
   0.3342707679069595
 114.80507594856223
```

So about a third of the requests went to the database, where an answer took 3 × 115 = 345 ms on average. That's more than the longest time in the log apart from the one that we gave up on, because the model knows that this request would have taken longer. The [rain gauge example](@ref "Example: A Rain Gauge") continues from here, with standard errors and a prior.
