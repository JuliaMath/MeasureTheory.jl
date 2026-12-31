```@meta
CurrentModule = MeasureTheory
```

# Conjugate Updates

For some pairs of a prior and a model, the posterior has a simple formula, and stays in the same family as the prior. Such priors are called _conjugate_. With them, there's nothing to sample or to optimize. This page shows how to use them, when data arrives in pieces and when you want to compare models.

## Calls to a help desk

How many calls per hour does a help desk get? The number of calls in an hour is `Poisson(λ)`, and we don't know `λ`. Before seeing any data, we think that it's about 3, but 1 or 6 wouldn't surprise us:

```jldoctest conjugate
julia> using MeasureTheory, Statistics

julia> prior = Gamma(k = 3.0, λ = 1.0);

julia> mean(prior), std(prior)
(3.0, 1.7320508075688772)
```

(The `λ` in `Gamma` is a rate too, but a different one.) These are the calls in the first five hours:

```jldoctest conjugate
julia> calls = [3, 5, 2, 8, 4];
```

For the posterior, it isn't important which hour had which number. All that matters is the number of hours, and the total. [`suffstat`](@ref) collects such a summary, called a _sufficient statistic_, and `|` uses it to update the prior:

```jldoctest conjugate
julia> s = suffstat(iid(Poisson()), calls);

julia> post = prior | s
Gamma(k = 25.0, λ = 6.0)

julia> mean(post), std(post)
(4.166666666666667, 0.8333333333333334)
```

[`iid`](@ref) stands for independent draws from the same measure, without saying how many. The parameter of `Poisson()` doesn't matter here. It only says which summary we need.

## Predicting the next hour

`post ▷ Poisson` is the measure of the next count. It includes both the randomness of a Poisson count, and our uncertainty about `λ`:

```jldoctest conjugate
julia> next = post ▷ Poisson
NegativeBinomial(r = 25.0, p = 0.142857)

julia> 1 - smf(next, 8)
0.03774735868164292
```

So there's a chance of almost 4% to get more than 8 calls in the next hour. If we knew that `λ` was equal to its posterior mean, we'd underestimate that:

```jldoctest conjugate
julia> 1 - smf(Poisson(mean(post)), 8)
0.02674983851610213
```

## More data

When new data comes in, the posterior becomes the new prior. The result is the same as with all the data at once:

```jldoctest conjugate
julia> post | suffstat(iid(Poisson()), [4, 7])
Gamma(k = 36.0, λ = 8.0)

julia> prior | suffstat(iid(Poisson()), [calls; 4; 7])
Gamma(k = 36.0, λ = 8.0)
```

Summaries can also change without going back to the data. That's cheap, however much data there is. [`insert`](@ref) adds a value, [`delete`](@ref) removes one, and `merge` combines the summaries of two data sets, for example from two computers:

```jldoctest conjugate
julia> s2 = merge(s, suffstat(iid(Poisson()), [4, 7]));

julia> prior | s2
Gamma(k = 36.0, λ = 8.0)
```

With `delete`, we can check how well the model predicts each hour from the other ones (that's leave-one-out cross-validation):

```jldoctest conjugate
julia> sum(logdensityof((prior | delete(s, x)) ▷ Poisson, x) for x in calls)
-11.527917812241967
```

## Comparing models

In the afternoon, there seem to be more calls:

```jldoctest conjugate
julia> afternoon = [9, 7, 12];
```

Is that a coincidence, or does the afternoon have a rate of its own? To compare the two explanations, we need the probability of all the data under each of them, averaged over the prior. With a conjugate prior, that takes one line, because Bayes' rule holds for every value of `λ`:

```jldoctest conjugate
julia> function evidence(prior, xs; λ = 1.0)
           s = suffstat(iid(Poisson()), xs)
           joint = logdensityof(prior, λ) + logdensityof(iid(Poisson(λ)), s)
           return joint - logdensityof(prior | s, λ)
       end;

julia> evidence(prior, calls) ≈ evidence(prior, calls; λ = 5.0)
true

julia> one_rate = evidence(prior, [calls; afternoon]);

julia> two_rates = evidence(prior, calls) + evidence(prior, afternoon);

julia> exp(two_rates - one_rate)
2.923474881605803
```

The Bayes factor is about 2.92 in favor of separate morning and afternoon rates. With equal prior odds, the posterior odds are therefore about three to one for separate rates. This comparison allows the afternoon to be either busier or quieter. To ask which rate is higher, compare the two posterior rates under the separate-rate model.

This example also shows that you can pass a summary to `logdensityof`. The time this takes doesn't depend on the number of observations.

## Measurements

For normally distributed data with an unknown mean and an unknown variance, the conjugate prior is [`NormalInvChiSq`](@ref). It's a measure on both, where `μ` and `σ²` are typical values, and `κ` and `ν` say how many observations these are worth:

```jldoctest conjugate
julia> prior = NormalInvChiSq(μ = 10.0, σ² = 4.0, κ = 1.0, ν = 2.0);

julia> post = prior | suffstat(iid(Normal()), [11.2, 10.7, 12.1, 11.6])
NormalInvChiSq(μ = 11.12, σ² = 1.77133, κ = 5.0, ν = 6.0)

julia> post ▷ Normal
StudentT(ν = 6.0, μ = 11.12, σ = 1.45794)
```

## Which pairs there are

| Data | Prior | Prediction |
|:---|:---|:---|
| `iid(Bernoulli())` | `Beta` | `Bernoulli` |
| `iid(Poisson())` | `Gamma` | `NegativeBinomial` |
| `iid(Categorical(k))` | `Dirichlet` | `Categorical` |
| `iid(Normal())` | `NormalInvChiSq` | `StudentT` |
| `iid(Beta(α = 1.0))`, `iid(Beta(β = 1.0))` | `Gamma` | |
| `iid(StickBreakingDiscrete(fractions))` | `StickBreaking` | `StickBreakingPredictive` |
| `iid(StickBreaking(α) ▷ StickBreakingDiscrete)` | `BetaPrime` | |

In the last two rows, an observation is the index of a category. There can be infinitely many categories. The difference is what the observations share.

- If all observations use the same unknown fractions, update their distribution with `StickBreaking(α) | getcounts(xs)`. See [How common is each species?](@ref) for an example.
- If each observation uses fresh fractions from the same zero-discount `StickBreaking(α)`, the shared parameter is `α`. Its conjugate prior is `BetaPrime`. Each index `k` contributes `k - 1` passes and one stop.

```jldoctest conjugate
julia> s = suffstat(iid(StickBreaking(1.0) ▷ StickBreakingDiscrete), [1, 1, 2, 1, 3]);

julia> (BetaPrime(2.0, 4.0) | s) == BetaPrime(2.0 + 3, 4.0 + 5)
true
```

The value `1.0` selects the family for the summary. The counts in `s` depend only on the observed indices.

For any other model, write down the likelihood with [`likelihoodof`](@ref), as in [the rain gauge example](@ref "Example: A Rain Gauge").
