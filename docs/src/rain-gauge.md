```@meta
CurrentModule = MeasureTheory
```

# Example: A Rain Gauge

This example builds a small model of a rain gauge, fits it, adds a prior, and then adapts it when the gauge turns out to be unreliable. Each step adds one piece to what's already there.

## The model

Some days are dry. On the others, the rain follows a gamma distribution. The gauge overflows at 10 mm, so it never reads more than that:

```jldoctest rain
julia> using MeasureTheory

julia> gauge((p, σ)) = zero_inflate(Gamma(k = 2, σ = σ), p) |> censor(0, 10);
```

`p` is the probability of a dry day, and `σ` says how hard it rains. The result is neither discrete nor continuous. Readings of 0 and 10 have positive probabilities, and those in between have a density:

```jldoctest rain
julia> d = gauge((0.6, 3.0));

julia> densityof(d, 0), densityof(d, 10), densityof(d, 4.2)
(0.6, 0.061834921801904155, 0.046031433269099864)
```

## Four weeks of data

```jldoctest rain
julia> readings = [
           0.0, 9.7, 0.0, 1.7, 0.0, 0.0, 0.0,
           0.0, 0.0, 0.0, 2.6, 10.0, 0.0, 0.0,
           0.0, 0.0, 0.0, 7.5, 0.0, 0.0, 3.5,
           8.4, 0.0, 0.0, 8.8, 1.6, 0.0, 3.2,
       ];
```

A power of a measure describes independent draws from it. Here the measure depends on `θ = (p, σ)`, and [`likelihoodof`](@ref) turns such a function and some data into a likelihood:

```jldoctest rain
julia> ℓ = likelihoodof(θ -> gauge(θ)^28, readings);

julia> logdensityof(ℓ, (0.6, 3.0))
-42.70438323674051

julia> logdensityof(ℓ, (0.3, 3.0))
-49.584874607465295
```

So 60% dry days fit these readings much better than 30%.

## Fitting it

The log-likelihood is an ordinary function of `θ`, and ForwardDiff can differentiate it. A few steps of Newton's method find its maximum:

```jldoctest rain
julia> using ForwardDiff

julia> f = logdensityof(ℓ);

julia> θ = [0.5, 2.0];

julia> for _ in 1:10
           θ -= ForwardDiff.hessian(f, θ) \ ForwardDiff.gradient(f, θ)
       end

julia> θ
2-element Vector{Float64}:
 0.6428571428571429
 3.037240814073892
```

The estimate of `p` is 18/28, the fraction of dry days. The nine exact wet-day readings total 47 mm. The overflow contributes the probability of at least 10 mm, ``e^{-10/σ}(1+10/σ)``, to the likelihood. With shape 2, setting the derivative of the log-likelihood to zero gives ``18σ^2 + 133σ - 570 = 0``. Its positive root provides a check on the numerical fit.

```jldoctest rain
julia> θ[2] ≈ (sqrt(133^2 + 4 * 18 * 570) - 133) / 36
true
```

The curvature at the maximum gives approximate standard errors.

```jldoctest rain
julia> using LinearAlgebra

julia> sqrt.(diag(inv(-ForwardDiff.hessian(f, θ))))
2-element Vector{Float64}:
 0.09055224157805536
 0.7044641867320857
```

## Adding a prior

With a prior, the likelihood gives a posterior. [`mintegrate`](@ref) weights the prior by the likelihood:

```jldoctest rain
julia> prior = productmeasure((p = Beta(2.0, 2.0), σ = Exponential(5.0)));

julia> posterior = mintegrate(ℓ, prior);
```

This is a measure too, but its total mass isn't 1. That's no problem for a sampler, which only needs the log-density. With two parameters we don't even need one, and can add up the density over a grid:

```jldoctest rain
julia> ps, σs = 0.005:0.01:0.995, 0.05:0.1:19.95;

julia> w = [densityof(posterior, (p = p, σ = σ)) for p in ps, σ in σs];

julia> w ./= sum(w);

julia> round.((sum(w .* ps), sum(w .* σs')); digits = 4)
(0.625, 3.2687)
```

These approximate the posterior means of `p` and `σ`. A finer grid over a wider range lets you check the numerical error. You can also check the first mean by hand. Only the number of dry days says anything about `p`, so its posterior is `Beta(2 + 18, 2 + 10)`, with mean 20/32 = 0.625.

!!! note "If you've used version 0.19"
    Use `mintegrate(ℓ, prior)` for the posterior. The operator `⊙` now denotes a pullback. See [Upgrading from 0.19](@ref).

## A gauge that fails

Suppose we learn that the gauge fails on some days, and has no reading at all. That's one more piece at the end of the model, and nothing else changes:

```jldoctest rain
julia> failing((p, σ, q)) = gauge((p, σ)) |> missing_at_random(q);

julia> partial = [readings; missing; missing];

julia> ℓ₂ = likelihoodof(θ -> failing(θ)^30, partial);

julia> logdensityof(ℓ₂, (0.6, 3.0, 0.1))
-50.259647861147734
```

## What the gauge can't tell us

A full gauge hides how much it really rained. But given that a wet day had at least 10 mm, the model knows how the rest is distributed:

```jldoctest rain
julia> using Random, Statistics

julia> overflow = truncated(Gamma(k = 2, σ = θ[2]), 10, Inf);

julia> round(Int, mean(rand(Xoshiro(1), overflow^100_000)))
14
```

So on days when the gauge is full, we expect about 14 mm of rain.
