```@meta
CurrentModule = MeasureTheory
```

# Sequences and Processes

In the measures on this page, values depend on the ones before them, or on their neighbors. You can use them for time series, for quantities that change slowly, and for unknown functions.

## Markov chains

In a Markov chain, each value depends on the previous one. [`markov_chain`](@ref) takes a function that gives the measure of the next value, the measure of the first value, and optionally the length. Here, a rainy day is followed by another one with probability 0.7, and a dry day is followed by a rainy one with probability 0.2:

```jldoctest processes
julia> using MeasureTheory

julia> weather = markov_chain(Bernoulli(0.3), 5) do rainy
           Bernoulli(rainy ? 0.7 : 0.2)
       end;

julia> densityof(weather, [false, false, true, true, false]) ≈ 0.7 * 0.8 * 0.2 * 0.7 * 0.3
true
```

That's the probability of a dry first day, times those of the four transitions. The states can be anything that has a measure: numbers, vectors, or named tuples.

### An infinite path you can replay

Omit the length to draw an entire path before deciding how far to follow it. Here we look at the first five steps of a random walk, then revisit three of them and follow the same walk further.

```jldoctest processes
julia> using Random

julia> walk = markov_chain(x -> Normal(x, 0.5), Normal());

julia> path = rand(Xoshiro(71), walk);

julia> start = first(path, 5);

julia> path[3:5] == start[3:5] && first(path, 10)[1:5] == start
true

julia> finite = project_finite(walk, 1:5).measure;

julia> isfinite(logdensityof(finite, start))
true
```

The draw stores the chain and a private seed. Each pass has its own random number generator and current state. With fixed-size states, the memory needed to follow the path stays constant. Materializing a prefix with `first` stores the values you request.

Indexing `path[i]` replays from the beginning. For consecutive states, use a loop over `path` or `Iterators.take(path, n)`. Keep the transition deterministic given its input and fixed parameters. Put the randomness in the measure it returns. If a state is an array, make a copy before modifying it. The next transition uses that state.

## Example: a noisy sensor

A thermometer is read once an hour. Its error has a standard deviation of 0.5 degrees, and once in a while it returns a completely wrong number:

```jldoctest processes
julia> readings = [20.3, 20.9, 20.4, 26.0, 21.2, 21.6, 21.1, 21.8];
```

What was the temperature? Temperatures in a room change slowly. We say so with a Markov chain, where each value is close to the last one:

```jldoctest processes
julia> room = markov_chain(t -> Normal(t, 0.3), Normal(20.0, 1.0), 8);
```

For given temperatures, each reading is one of them plus some noise. This, together with the data, is a likelihood, and `room` is the prior:

```jldoctest processes
julia> sensor(temps) = For(t -> Normal(t, 0.5), temps);

julia> posterior = mintegrate(likelihoodof(sensor, readings), room);
```

Now we need the temperatures where the posterior density is highest. Newton's method finds them. All measures so far are normal, so the first step already gets there:

```jldoctest processes
julia> using ForwardDiff

julia> function newton(f, x; steps)
           for _ in 1:steps
               x -= ForwardDiff.hessian(f, x) \ ForwardDiff.gradient(f, x)
           end
           return x
       end;

julia> temps = newton(logdensityof(posterior), readings; steps = 1);

julia> round.(temps; digits = 2)
8-element Vector{Float64}:
 20.89
 21.19
 21.59
 22.41
 21.95
 21.76
 21.62
 21.67
```

The bad fourth reading pulls up the whole curve. But we know that the sensor fails sometimes, so let's put that into the model. In 5% of the cases, the error has a standard deviation of 10 degrees:

```jldoctest processes
julia> flaky(temps) = For(temps) do t
           contaminate(Normal(t, 0.5), Normal(t, 10.0), 0.05)
       end;

julia> posterior = mintegrate(likelihoodof(flaky, readings), room);

julia> temps = newton(logdensityof(posterior), temps; steps = 10);

julia> round.(temps; digits = 2)
8-element Vector{Float64}:
 20.55
 20.69
 20.75
 20.94
 21.13
 21.28
 21.33
 21.45
```

Only the description of the sensor changed, and the bad reading hardly matters anymore. The other seven are treated almost as before.

## Longer memories

If a value depends on more than the one before it, use [`autoregressive`](@ref). Its function gets the whole history so far. The history starts with values that you provide, which aren't part of the measure:

```jldoctest processes
julia> swing = autoregressive([0.1, 0.4], 4) do history
           Normal(1.2 * history[end] - 0.5 * history[end-1], 0.3)
       end;

julia> logdensityof(swing, [0.5, 0.2, -0.1, 0.0])
0.57680375115172
```

A function from a history to a measure is an ordinary Julia function, so you can write your own ways to combine them. One comes with the package. [`interpolate_kernels`](@ref) makes a mixture of two such functions, where the weight can also depend on the history:

```jldoctest processes
julia> using Statistics

julia> repeat_last(history) = Normal(last(history), 0.5);

julia> go_back(history) = Normal(mean(history), 1.0);

julia> interpolate_kernels(repeat_last, go_back, 0.75)([0.0, 1.0])
SuperpositionMeasure((0.75 * Normal(μ = 1.0, σ = 0.5),
                      0.25 * Normal(μ = 0.5, σ = 1.0)))
```

## Unknown functions

A Gaussian process is a measure on functions. You give it a mean function, and a function that says how strongly the values at two points are related:

```jldoctest processes
julia> closeness(x, y) = 4 * exp(-(x - y)^2 / 2);

julia> gp = InfiniteGaussianProcess(x -> 20.0, closeness);
```

A draw from it is a function. Its values are only drawn when you ask for them, and always fit those that you've already seen:

```jldoctest processes
julia> f = rand(gp);

julia> f(1.5) == f(1.5)
true
```

A function has infinitely many values, so there's no density for all of it. But there's one for its values at some given points. [`project_finite`](@ref) finds it. This is what you need for a prior on an unknown function that you've measured in a few places:

```jldoctest processes
julia> places = project_finite(gp, [0.0, 1.0, 3.0]);

julia> logdensityof(places.measure, [19.0, 20.5, 22.0])
-5.37021204626476
```

As a prior, `places.measure` can be used just like `room` above.

If the same point occurs twice, a density for both of them would make no sense, because the values are always equal. So the result has one entry for each different point. `slot_map` says which entry belongs to which of your points:

```jldoctest processes
julia> twice = project_finite(gp, [0.0, 1.0, 0.0]);

julia> twice.distinct_indices
2-element Vector{Float64}:
 0.0
 1.0

julia> twice.slot_map
3-element Vector{Int64}:
 1
 2
 1
```

[`InfiniteIID`](@ref) is a simpler process of this kind, with independent values for all integers. A draw from it remembers its values in the same way, and `project_finite` works too.

For random sequences with an end that's never reached, like the clusters of a mixture model, see [Bayesian Nonparametrics](@ref).
