```@meta
CurrentModule = MeasureTheory
```

# Bayesian Nonparametrics

In most models, you know how many parameters there are. But sometimes, the data itself decides that: with more data, you find more topics, more kinds of customers, or more species. Models for this are called _nonparametric_, though in fact they have an infinite number of parameters, and you only need some of them at any time.

This page starts with the number of species in a moth trap, and ends with a model that sorts moths into species by the length of their wings.

## How many species?

A moth trap has a lamp, and each night a few moths fly into it. We don't know how many species live nearby. We number them in the order in which we find them, so the first moth is always species 1, and the next one is species 1 again, or species 2.

[`DirichletProcess`](@ref) is a measure on such lists of numbers. This is a catch of twelve moths:

```jldoctest moths
julia> using MeasureTheory, Random

julia> moths = DirichletProcess(1.5);

julia> rand(Xoshiro(3), moths)[1:12]
12-element Vector{Int64}:
 1
 2
 3
 3
 2
 2
 2
 2
 1
 2
 2
 2
```

The draw itself is an infinite sequence. Its elements are computed when you ask for them. For a given list, you can compute the probability:

```jldoctest moths
julia> seen = [1, 1, 2, 1, 3];

julia> densityof(moths, seen)
0.020779220779220786
```

Where does that number come from? The more often we've seen a species, the more likely it is to come again, but there's always a chance to find a new one. `moths | getcounts(seen)` is the measure of the next moth, given the ones in the trap. The next one can be of a known species ([`OldCat`](@ref)), or of a new one ([`NewCat`](@ref)):

```jldoctest moths
julia> next = moths | getcounts(seen);

julia> densityof(next, OldCat(1)) ≈ 3 / (5 + 1.5)
true

julia> densityof(next, NewCat) ≈ 1.5 / (5 + 1.5)
true
```

So the parameter `α = 1.5` works as if we'd already seen 1.5 moths of species that aren't in the list. The larger it is, the more species there are. [`expected_distinct`](@ref) gives their mean number after 10, 100 and 1000 moths:

```jldoctest moths
julia> [expected_distinct(moths, n) for n in (10, 100, 1000)]
3-element Vector{Float64}:
  3.542623733335808
  6.867951941039231
 10.308397270380148
```

## Rare species

With a Dirichlet process, new species soon become rare. In nature, there are often many species that you see only once. [`PitmanYorProcess`](@ref) has a second parameter for this, the discount `d` between 0 and 1. It moves some of the probability from the known species to new ones:

```jldoctest moths
julia> diverse = PitmanYorProcess(1.5, 0.5);

julia> [expected_distinct(diverse, n) for n in (10, 100, 1000)]
3-element Vector{Float64}:
  5.918586057904943
 23.752500033222407
 81.12739993921545
```

Which of the two describes a trap better? In this catch of 20 moths, there are 11 species, and 8 of them were seen only once:

```jldoctest moths
julia> week = [1, 1, 2, 3, 1, 4, 5, 1, 2, 6, 1, 7, 8, 1, 2, 9, 1, 3, 10, 11];

julia> densityof(diverse, week) / densityof(moths, week)
743.4124228395052
```

## How common is each species?

There's another way to describe the same process. Suppose that we knew what fraction of all moths belongs to each species. Then each moth would be an independent draw from these fractions. They're an infinite sequence with a sum of 1. Think of a stick with a length of 1: break off a piece for the first species, then a part of the rest for the second one, and so on. [`StickBreaking`](@ref) is the measure of the lengths of the pieces:

```jldoctest moths
julia> fractions = rand(Xoshiro(1), StickBreaking(1.5));

julia> round.(fractions[1:6]; digits = 3)
6-element Vector{Float64}:
 0.646
 0.142
 0.122
 0.011
 0.001
 0.074

julia> trap = StickBreakingDiscrete(fractions);

julia> rand(Xoshiro(1), trap^12)
12-element Vector{Int64}:
 1
 1
 2
 1
 4
 1
 2
 2
 2
 1
 1
 1
```

Here, the species are numbered by the order of the pieces, and not by when we find them.

This works like the other [conjugate priors](@ref "Conjugate Updates"): `|` gives the posterior after some observations, and `▷` predicts the next one, without knowing the fractions. The first number is again the most common species:

```jldoctest moths
julia> post = StickBreaking(1.5) | getcounts([1, 1, 2, 1, 3]);

julia> next = post ▷ StickBreakingDiscrete;

julia> densityof.(next, 1:4)
4-element Vector{Float64}:
 0.5333333333333333
 0.20740740740740743
 0.14814814814814817
 0.04444444444444445
```

`▷` can also give the measure of several moths together. In `StickBreaking(1.5) ▷ (iid ∘ StickBreakingDiscrete)`, we don't know the fractions, but they're the same for all moths. So after one moth of species 1, a second one becomes more likely:

```jldoctest moths
julia> one = StickBreaking(1.5) ▷ StickBreakingDiscrete;

julia> several = StickBreaking(1.5) ▷ (iid ∘ StickBreakingDiscrete);

julia> densityof(one, 1)^2
0.15999999999999998

julia> densityof(several, [1, 1])
0.22857142857142856
```

## Moths with a wing length

So far, a species was only a number. But each species also has properties of its own, such as a typical wing length. Let's say that these typical lengths are spread around 28 mm, and that moths of the same species differ by about 1 mm. [`MixtureProcess`](@ref) puts this together. It takes the measure of a moth given the properties of its species, the measure of these properties, and the process:

```jldoctest moths
julia> model = MixtureProcess(μ -> Normal(μ, 1.0), Normal(28.0, 6.0), moths);

julia> catch12 = rand(Xoshiro(3), model);

julia> catch12.assignments[1:6]
6-element Vector{Int64}:
 1
 2
 3
 3
 2
 2

julia> round.(catch12[1:6]; digits = 1)
6-element Vector{Float64}:
 31.3
 29.0
 32.2
 31.3
 29.8
 31.7
```

## Which moths belong together?

Now the other way around. Here are the wing lengths of 14 moths, in millimeters. We forgot to write down the species:

```jldoctest moths
julia> wings = [21.4, 34.9, 22.3, 20.8, 35.8, 27.9, 21.9,
                33.7, 28.6, 22.8, 21.1, 35.2, 27.2, 20.3];
```

How many species are there, and which moths belong together? We'll use the simplest algorithm for this, called _collapsed Gibbs sampling_. Take one moth out of its species, and then put it back into a random one, with the right probabilities. Repeat that for all moths, many times.

What we need to know about a species is only a summary of its moths. We don't know its mean and its variance, so we use a conjugate prior for both, and then `(prior | summary) ▷ Normal` is the measure of its next wing length:

```jldoctest moths
julia> prior = NormalInvChiSq(μ = 28.0, σ² = 1.0, κ = 0.03, ν = 10.0);

julia> no_moths = suffstat(iid(Normal()), Float64[]);

julia> function put_back!(rng, species, x, process)
           push!(species, no_moths)
           next = process | CountVector(n_obs.(species[1:(end - 1)]))
           logw = map(eachindex(species), species) do k, s
               choice = n_obs(s) == 0 ? NewCat : OldCat(k)
               logdensityof(next, choice) + logdensityof((prior | s) ▷ Normal, x)
           end
           w = exp.(logw .- maximum(logw))
           k = rand(rng, Categorical(w ./ sum(w)))
           species[k] = insert(species[k], x)
           n_obs(last(species)) == 0 && pop!(species)
           return k
       end;

julia> function take_out!(species, z, i, x)
           k = z[i]
           species[k] = delete(species[k], x)
           if n_obs(species[k]) == 0
               deleteat!(species, k)
               z[z .> k] .-= 1
           end
       end;
```

`next` is the measure from the beginning of this page, so that common species are more likely. The second term says how well the wing length fits. [`insert`](@ref) and [`delete`](@ref) update a summary without looking at the other moths, so this stays fast for large data.

We start with all moths in one species, and count how often there are 1, 2, 3, ... species in 20000 rounds:

```jldoctest moths
julia> function sort_moths(rng, xs, process; rounds)
           z = ones(Int, length(xs))
           species = [suffstat(iid(Normal()), xs)]
           number = zeros(length(xs))
           together = zeros(length(xs), length(xs))
           for _ in 1:rounds
               for (i, x) in pairs(xs)
                   take_out!(species, z, i, x)
                   z[i] = put_back!(rng, species, x, process)
               end
               number[length(species)] += 1 / rounds
               together .+= (z .== z') ./ rounds
           end
           return number, together
       end;

julia> few = DirichletProcess(0.5);

julia> number, together = sort_moths(Xoshiro(1), wings, few; rounds = 20000);

julia> round.(number[1:6]; digits = 2)
6-element Vector{Float64}:
 0.0
 0.0
 0.61
 0.31
 0.07
 0.01
```

There are probably three species, but four are possible too. `together` has the probability for each pair of moths that they're of the same species. The sixth moth has a wing length of 27.9 mm. These are its probabilities to be of the same species as the moths with 28.6, 22.8 and 33.7 mm:

```jldoctest moths
julia> round.(together[6, [9, 10, 8]]; digits = 2)
3-element Vector{Float64}:
 0.89
 0.0
 0.0
```

We never had to say how many species there are. But our choice of `α = 0.5` does matter, because 14 moths are few. With 1.5 as before, we expect more species, and four become more likely than three:

```jldoctest moths
julia> number, together = sort_moths(Xoshiro(1), wings, moths; rounds = 20000);

julia> round.(number[1:6]; digits = 2)
6-element Vector{Float64}:
 0.0
 0.0
 0.25
 0.37
 0.25
 0.1
```

## Overview

These are the measures for clusters and their members:

| Measure | A draw is |
|:---|:---|
| [`DirichletProcess`](@ref)`(α)`, [`PitmanYorProcess`](@ref)`(α, d)` | the cluster of each point |
| `DirichletProcess(α, base)`, `PitmanYorProcess(α, d, base)` | an [`AtomicMeasure`](@ref): a measure on the clusters' parameters, which come from `base` |
| [`MixtureProcess`](@ref)`(κ, prior, process)` | the data, together with the cluster of each point and the measure of each cluster |
| [`StickBreaking`](@ref)`(α, d)` | the fraction of each cluster |
| [`StickBreakingDiscrete`](@ref)`(fractions)`, or `Categorical(fractions)` | the cluster of one point |
| [`iid`](@ref)`(μ)` | an infinite sequence of independent draws from `μ` |

With a base measure, a draw is a measure itself, and draws from that repeat the same values. This is how several groups of data can share their clusters:

```jldoctest moths
julia> typical = rand(Xoshiro(3), DirichletProcess(1.5, Normal(28.0, 6.0)));

julia> round.(rand(Xoshiro(1), typical^6); digits = 1)
6-element Vector{Float64}:
 30.4
 30.4
 30.0
 30.0
 30.8
 30.4
```

All infinite sequences are computed as far as you use them, and keep their values, so `v[5]` is always the same number. You can make one of your own with [`InfiniteVector`](@ref):

```jldoctest moths
julia> squares = InfiniteVector(k -> k^2);

julia> squares[1:5]
5-element Vector{Int64}:
  1
  4
  9
 16
 25
```

If you load [InfiniteArrays](https://github.com/JuliaArrays/InfiniteArrays.jl), they have the length `ℵ₀`, and `μ^ℵ₀` is the same as `iid(μ)`.

The concentration `α` can be learned from data too. For the fractions, or the first few of them, [`stickstat`](@ref) is the sufficient statistic, and `Gamma` is a conjugate prior. This only works without a discount. Here, `fractions` came from `StickBreaking(1.5)`:

```jldoctest moths
julia> Gamma(k = 2.0, λ = 1.0) | stickstat(fractions[1:20])
Gamma(k = 22.0, λ = 15.7875)
```

!!! warning "A large discount needs many fractions"
    At `α = 1.5` with no discount, the expected fraction left after `k` steps is `0.6^k`, less than one millionth after 30 steps. With a positive discount `d`, the expected remainder shrinks like ``k^{1 - 1/d}``. Each step multiplies its expectation by ``(α + i d)/(α + i d + 1 - d)`` at step `i`. At `α = 1.5` and `d = 0.9`, about 24% remains on average after a million steps. A draw from such fractions can take a lot of memory, and is an error if it needs more than ``2^{27}`` of them. `PitmanYorProcess(α, d)` without a base measure doesn't compute them, so it's fast for any discount.
