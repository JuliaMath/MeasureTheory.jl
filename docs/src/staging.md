```@meta
CurrentModule = MeasureTheory
```

# Faster Log-Densities

A sampler or an optimizer evaluates the same log-density thousands of times, with the same data and new parameters. Much of the work is the same each time. `MeasureTheory.Symbolic` finds out which part of it depends only on the data, does that part once, and generates code for the rest. The result is the same as that of `logdensityof`.

## A model

Three seedlings are measured every week for eight weeks:

```jldoctest staging
julia> using MeasureTheory

julia> data = (
           n = 24,
           week = repeat(1:8, 3),
           plant = repeat(1:3; inner = 8),
           height = [
               4.1, 6.0, 8.3, 9.7, 12.4, 13.8, 16.5, 18.1,
               3.2, 5.6, 7.1, 9.5, 11.0, 13.3, 14.9, 17.4,
               6.0, 7.7, 10.2, 11.9, 14.1, 16.4, 18.0, 20.3,
           ],
       );
```

As a first model, all of them start at height `a` and grow by `b` per week:

```jldoctest staging
julia> growth(n, week, a, b, σ) = For(i -> Normal(a + b * week[i], σ), 1:n);

julia> logdensityof(growth(data.n, data.week, 2.0, 2.0, 1.5), data.height)
-40.756798502619205
```

## The same model, with variables

To see what can be done ahead of time, call the same function on variables instead of numbers:

```jldoctest staging
julia> using MeasureTheory.Symbolic

julia> n, week, height = map(variable, (:n, :week, :height));

julia> a, b, σ = map(variable, (:a, :b, :σ));

julia> model = growth(n, week, a, b, σ);
```

A [`StageEnv`](@ref Symbolic.StageEnv) tells which of them are known first. Then [`compile_measure_logdensity`](@ref Symbolic.compile_measure_logdensity) makes a plan:

```jldoctest staging
julia> stages = StageEnv(conditioned = [n, week, height], eval_vars = [a, b, σ]);

julia> plan = compile_measure_logdensity(model, height, stages)
StagedPlan(no loops per evaluation)
```

"No loops" means that an evaluation doesn't go through the data. The heights and weeks are summarized once, by a small triangular matrix, and that's all a normal model with a linear mean needs to know about them.

Now give the plan its data. The result is a function of the parameters:

```jldoctest staging
julia> ℓ = bind_stages!(StagedRunner(plan); n = data.n, week = data.week, height = data.height)
BoundStagedCallable(; a, b, σ)

julia> ℓ(a = 2.0, b = 2.0, σ = 1.5)
-40.756798502619205
```

This is an ordinary function that doesn't allocate, and ForwardDiff can differentiate it. Newton's method needs about ten microseconds to find the maximum, and would need no more for thousands of plants:

```jldoctest staging
julia> using ForwardDiff

julia> f((a, b, logσ)) = ℓ(; a, b, σ = exp(logσ));

julia> θ = [2.0, 2.0, 0.0];

julia> for _ in 1:10
           θ -= ForwardDiff.hessian(f, θ) \ ForwardDiff.gradient(f, θ)
       end

julia> θ
3-element Vector{Float64}:
 2.4059523809523804
 2.016269841269841
 0.18615850635319875
```

## When the data can't be summarized

The seedlings didn't start at the same height. Let each have its own `a`:

```jldoctest staging
julia> pots(n, week, plant, a, b, σ) = For(i -> Normal(a[plant[i]] + b * week[i], σ), 1:n);

julia> plant = variable(:plant);

julia> stages = StageEnv(conditioned = [n, week, plant, height], eval_vars = [a, b, σ]);

julia> plan = compile_measure_logdensity(pots(n, week, plant, a, b, σ), height, stages)
StagedPlan(1 loop per evaluation)

julia> ℓ = bind_stages!(StagedRunner(plan); data...);

julia> ℓ(a = [2.0, 1.2, 3.8], b = 2.0, σ = 0.4)
-6.4697972319324135
```

This time the plan goes through the data once per evaluation, and does as little as possible for each datum. The size and type of the data are only checked when it's bound, and everything that's the same for all data is moved out of the loop.

## How much faster?

These are times for one evaluation, first with `logdensityof` and then with a plan. The regressions have a matrix `X` with four covariates, as in `For(i -> Normal(dot(X[i, :], β), σ), 1:n)`. The gradient is that of the logistic regression, from ForwardDiff. In the last row, `logdensityof` is already fast, so a plan only helps if there's a lot of data.

| Model                     | 10 data       | 100 data        | 1000 data          |
|:--------------------------|:--------------|:----------------|:-------------------|
| Linear regression         | 120 → 50 ns   | 1200 → 50 ns    | 12 000 → 50 ns     |
| Logistic regression       | 180 → 100 ns  | 1800 → 980 ns   | 21 000 → 9700 ns   |
| Its gradient              | 310 → 160 ns  | 3300 → 1400 ns  | 36 000 → 14 000 ns |
| `Normal(μ, σ)^n`          | 8 → 14 ns     | 15 → 14 ns      | 110 → 14 ns        |

Making a plan and compiling its code takes a fraction of a second. So it's worthwhile if there are many evaluations, as in sampling.

## What to rely on

- **The result is that of `logdensityof`, up to rounding.** That includes parameters and data that are infinite, `NaN` or out of bounds. If the fast code can't give a finite number, the plan calls `logdensityof` itself.
- **Data of the wrong size or type is an error**, usually when you bind it:

```jldoctest staging
julia> bind_stages!(StagedRunner(plan); data..., height = data.height[1:20])
ERROR: ArgumentError: The size of the data, or the type of its elements, doesn't match the measure: got a Vector{Float64} of size (20,)
[...]
```

- **A plan works for data of any size.** To use other data, bind the same plan again. A bound plan uses the arrays you gave it without a copy, so bind it again after changing one.
- **Anything can be part of a model.** Products, powers, `For`, joint distributions, weights, and Markov chains are taken apart. So are the common parameterizations of `Normal`, `Cauchy`, `Uniform`, `Gamma`, `Exponential`, `Beta`, `Bernoulli`, `Binomial` and `Poisson`. For other measures the plan calls `logdensityof`, so they are as fast as without a plan.
- **A model function runs with variables in place of numbers.** So it can't branch on them, as in `i == 1 ? Normal() : Normal(x[i - 1], σ)`.
- **Binding again is cheap if little has changed.** If only the response changes from one time to the next, give the other data to `StageEnv` as `model_args`, and keep the `StagedRunner`. It then reuses what it computed from them.

## Exact answers

Variables aren't only good for speed. [`simplify`](@ref Symbolic.simplify) works out a measure as far as possible without numbers. Suppose `k` of `n` seeds sprout, each with probability `p`:

```jldoctest staging; filter = r"#\d+"
julia> k = variable(:k);

julia> joint = Joint(Beta(2.0, 2.0), @λ p -> Binomial(n, p));

julia> simplify(marginal(joint, 2))
BetaBinomial(n = n#1, α = 2.0, β = 2.0)

julia> posterior = simplify(normalize_measure(condition_measure(joint, 2, k)))
Beta(α = +(2.0, k#9), β = -(+(2.0, n#1), k#9))
```

The first is the distribution of `k`, and the second is that of `p` once we know `k`. (Numbers like `#1` tell variables with the same name apart.) With values for its variables, a symbolic measure becomes an ordinary one:

```jldoctest staging
julia> materialize(posterior; n = 24, k = 15)
Beta(α = 17.0, β = 11.0)
```

## Adding a family

To let plans see into another family of measures, add a method of [`density_formula`](@ref Symbolic.density_formula). It gives conditions for a point to be in the support, and the log-density if they hold. The arguments are variables, so write the formula with ordinary functions:

```jldoctest staging
julia> function Symbolic.density_formula(::Type{Laplace}, (; μ, σ)::NamedTuple{(:μ, :σ)}, x)
           is_finite = SymCall(isfinite, [x])
           return [is_finite], -abs(x - μ) / σ - log(2σ)
       end

julia> laplace(n, a, σ) = For(i -> Laplace(a, σ), 1:n);

julia> compile_measure_logdensity(laplace(n, a, σ), height, stages)
StagedPlan(1 loop per evaluation)
```

The formula has to agree with `logdensityof` wherever it's finite, so test the two against each other.

All the functions are listed in the [API of `Symbolic`](api_symbolic.md).
