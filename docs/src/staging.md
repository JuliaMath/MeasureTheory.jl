```@meta
CurrentModule = MeasureTheory
```

# Faster Log-Densities

A sampler or an optimizer evaluates the same log-density thousands of times, with the same data and new parameters. Much of the work is the same each time. `MeasureTheory.Symbolic` finds out which part of it depends only on the data, does that part once, and generates code for the rest. The result agrees with `logdensityof` up to floating-point rounding.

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

This model uses arithmetic and indexing, so we can call the same function on symbolic variables. The result records how the distributions depend on their parameters.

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

ForwardDiff can differentiate the bound function. As long as the triangular summary is accurate, the work per gradient and Hessian is independent of the number of observations. Here we use ten steps of Newton's method to find the maximum.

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

## Summaries by group

The seedlings didn't start at the same height. Let each have its own `a`:

```jldoctest staging
julia> pots(n, week, plant, a, b, σ) = For(i -> Normal(a[plant[i]] + b * week[i], σ), 1:n);

julia> plant = variable(:plant);

julia> stages = StageEnv(conditioned = [n, week, plant, height], eval_vars = [a, b, σ]);

julia> plan = compile_measure_logdensity(pots(n, week, plant, a, b, σ), height, stages)
StagedPlan(1 loop per evaluation)

julia> ℓ = bind_stages!(StagedRunner(plan); data...);

julia> round(ℓ(a = [2.0, 1.2, 3.8], b = 2.0, σ = 0.4); digits = 8)
-6.46979723
```

The loop now visits the three plants. Each has a triangular summary built from all its weeks and heights, so adding more observations per plant leaves the number of iterations unchanged. For a model with many predictors or few evaluations, the cost and memory estimates can favor a direct loop.

## Conditional observations

A data-dependent condition can leave just part of a sum to compute at each evaluation. For example, in `Sum(i, eachindex(y), IfTerm(missing_flag[i], 0., -0.5 * abs2(y[i] - μ)))`, the plan can summarize the observed values at binding. Replace the zero with a log tail probability for a censored observation and only those tail probabilities require individual evaluations. If the condition depends on `μ`, it must be evaluated again when `μ` changes.

## When the original order matters

Rounding can also make a loop necessary. Take `x = [1.0, -1.0]` and `c = -1.0`. Adding the two products `c * x[i]` gives `+0.0`. Computing `c * sum(x)` gives `-0.0`. The zeros compare equal, but their reciprocals have opposite signs. A plan can therefore keep a sum inside a reciprocal or a comparison in its original order. If your model calls for `c * sum(x)`, writing it that way lets the plan compute the sum once.

The same consideration applies to a dot product. Near zero, changing the order of the additions can change which branch a model takes. When evaluating the original dot product, `X[i, :]` copies a row of a matrix. Use `view(X, i, :)` if a view is appropriate for your model.

## How much faster?

These example timings compare one call to `logdensityof` with one evaluation of a bound plan. They exclude compilation and binding. The actual times depend on the machine, Julia version and model. The regressions have a matrix `X` with four covariates, as in `For(i -> Normal(dot(X[i, :], β), σ), 1:n)`. The gradient is that of the logistic regression, from ForwardDiff. In the last row, `logdensityof` is already fast, so a plan only helps if there's a lot of data.

| Model                     | 10 data       | 100 data        | 1000 data          |
|:--------------------------|:--------------|:----------------|:-------------------|
| Linear regression         | 120 → 50 ns   | 1200 → 50 ns    | 12 000 → 50 ns     |
| Logistic regression       | 180 → 100 ns  | 1800 → 980 ns   | 21 000 → 9700 ns   |
| Its gradient              | 310 → 160 ns  | 3300 → 1400 ns  | 36 000 → 14 000 ns |
| `Normal(μ, σ)^n`          | 8 → 14 ns     | 15 → 14 ns      | 110 → 14 ns        |

For a single evaluation, making the plan and compiling the generated code can cost much more than evaluating the model directly. Measure the time to bind the data as well as the time per evaluation when comparing alternatives.

## Binding and evaluating a plan

The plan aims to reproduce `logdensityof` up to rounding. For example, if an observation is outside the support, the generated formula may be invalid. The plan falls back to the original definition when a support check fails or the computed value or any of its derivatives is nonfinite. In linear regression, a QR factorization may lose precision when the fitted values are large relative to the noise and the residuals. The plan checks for this cancellation and can evaluate the original sum over observations. To compare with the definition directly, use `optimize = false` when compiling the plan.

If all predictor values are equal, the predictor and intercept columns are dependent. The sum of squares is still smooth in the predictors, but the QR factors need not be. Even nearly equal values can give inaccurate derivatives. When ForwardDiff supplies dual numbers to the factorization, the plan evaluates the original model. With fixed data, gradients with respect to the coefficients can still reuse the triangular summary.

If the observations have the wrong size or type, you usually get an error when binding the data.

```jldoctest staging
julia> bind_stages!(StagedRunner(plan); data..., height = data.height[1:20])
ERROR: ArgumentError: The size of the data, or the type of its elements, doesn't match the measure: got a Vector{Float64} of size (20,)
[...]
```

A runner remembers summaries from the last call to `bind_stages!`. When the predictors change less often than the response, put the predictors in `model_args` and the response in `conditioned`. The runner can reuse what it knows about the predictors on the second call.

```jldoctest staging
julia> stages = StageEnv(model_args = [n, week], conditioned = [height], eval_vars = [a, b, σ]);

julia> runner = StagedRunner(compile_measure_logdensity(model, height, stages));

julia> predictors = (n = data.n, week = data.week);

julia> original = bind_stages!(runner; predictors..., height = data.height);

julia> revised = bind_stages!(runner; predictors..., height = data.height .+ 1);

julia> revised(a = 3.0, b = 2.0, σ = 1.5) ≈ original(a = 2.0, b = 2.0, σ = 1.5)
true
```

Each bound function keeps a reference to its input arrays. After mutating an array, bind again and use the new bound function. This also applies to arrays captured by the model. Pass changing data as variables so the plan can track which summaries depend on them. Tasks can evaluate the same bound function concurrently while the data remain unchanged. A runner serializes calls to `bind_stages!`, so give each task its own runner if they bind different data frequently. They can use the same plan.

### What did the compiler choose?

[`explain`](@ref SymbolicCodegen.explain) shows the e-graphs used to compile the plan, how saturation stopped and which loops remain. Each candidate has an estimate of preparation work, work per evaluation and storage. The compiler ranks the candidates for the expected number of evaluations, subject to the memory budget. The work units are for comparison and do not measure elapsed time.

On a bound plan you can see which stages ran again. To check whether a particular call used the generated formula or fell back to its definition, supply the parameters as a named tuple. This evaluates the model once.

```jldoctest staging
julia> report = explain(revised);

julia> (report.stages[1].status, report.stages[2].status)
(:reused, :computed)

julia> call = explain(revised, (a = 3., b = 2., σ = 1.5));

julia> (call.path, call.value == revised(a = 3., b = 2., σ = 1.5))
(:optimized, true)
```

## Writing a model with variables

The compiler understands products, powers, `For`, joint distributions, weights and Markov chains. It has formulas for common parameterizations of `Normal`, `Cauchy`, `Uniform`, `Gamma`, `Exponential`, `Beta`, `Bernoulli`, `Binomial` and `Poisson`. A family without a formula can still use `logdensityof` when the symbolic code can represent its parameters. The speedup depends on how much work can be done at binding time.

- Use `For(f, 1:n)` to index a vector by position. With two arrays, `For(f, xs, ys)` pairs their elements. With two integer dimensions, `For(f, n, m)` describes a rectangular array. A model with symbolic dimensions can use the original definition when the shape depends on the data.
- Use `symfield(row, :height)` for a field of a symbolic record. Ordinary indexing, arithmetic and functions such as `exp`, `log`, `abs` and `sin` work directly. For an unsupported function on values, write `SymCall(f, [x])` and check its behavior against your numeric model.
- Avoid Julia branches and lookups that inspect a symbolic value. Some comparisons throw, but `isequal(i, 1)`, `i === 1`, `i isa Integer`, `i in Set([1, 2])` and `get(table, i, default)` can silently use the identity or type of the symbolic variable while the model is built. Use `IfTerm` with a symbolic comparison such as `symeq` when a parameter depends on a condition.

For example, a seedling's first week can have a different mean from the rest.

```jldoctest staging
julia> mean_height = IfTerm(symeq(week[1], 1), a, a + b);

julia> materialize(mean_height; week = [1, 2], a = 3.0, b = 0.5)
3.0

julia> materialize(mean_height; week = [2, 3], a = 3.0, b = 0.5)
3.5
```

## Exact answers

Variables aren't only good for speed. [`simplify`](@ref Symbolic.simplify) works out a measure as far as possible without numbers. Suppose `k` of `n` seeds sprout, each with probability `p`:

```jldoctest staging; filter = r"#\d+"
julia> k = variable(:k);

julia> joint = Joint(Beta(2.0, 2.0), @λ p -> Binomial(n, p));

julia> simplify(marginal(joint, 2))
BetaBinomial(n = n#1, α = 2.0, β = 2.0)

julia> posterior = simplify(normalize_measure(condition_measure(joint, 2, k)))
Beta(α = +(2.0, k#9), β = +(2.0, -(n#1, k#9)))
```

The first is the distribution of `k`, and the second is that of `p` once we know `k`. (Numbers like `#1` tell variables with the same name apart.) With values for its variables, a symbolic measure becomes an ordinary one:

```jldoctest staging
julia> materialize(posterior; n = 24, k = 15)
Beta(α = 17.0, β = 11.0)
```

Check that the data are possible before using a simplified symbolic posterior. Here `k` must be an integer in `0:n`. Observing six successes in five trials has probability zero, so there is no normalized posterior. If the evidence is known to be zero, simplification leaves the normalization unevaluated. When the observation is symbolic, the simplifier assumes finite, positive evidence.

The optional fourth argument of `condition_measure` specifies the reference measure for the observation. For example, the density of a standard normal observation relative to `Normal()` is one. Its density relative to Lebesgue measure varies with the observed value. The reference changes the mass of the unnormalized posterior.

Simplification of relative densities holds almost everywhere. For example, `simplify(LogDensityRel(d, d, x))` gives zero even at a point outside the support of `d`, where a direct calculation might give `NaN`. Evaluate the original term if the behavior at such a point matters.

### When the posterior doesn't tell the whole story

Suppose two trays each hold five seeds. Seeing three sprouts in the first tray and one in the second gives the same posterior as seeing two in each. The second outcome is twice as probable, because there are twice as many ways to choose the four sprouts. Keep the unnormalized measure to ask both questions.

```jldoctest staging
julia> trays = Joint(Beta(2., 3.), @λ p -> Binomial(5, p)^2);

julia> updated(counts) = condition_measure(trays, 2, counts);

julia> materialize(simplify(normalize_measure(updated([3, 1]))))
Beta(α = 6.0, β = 9.0)

julia> evidence(counts) = materialize(simplify(LogMass(updated(counts))));

julia> evidence([2, 2]) - evidence([3, 1]) ≈ log(2)
true
```

The shared `p` is drawn once. To compile the joint density of the counts with `p` integrated out, use `compile_measure_logdensity(SymBind(trays.base, trays.kernel), y, env)`. When `y` is conditioned data, the plan can reuse the counts and the sum of log binomial coefficients across evaluations of the prior parameters.

The e-graph also recognizes repeated Bernoulli, Poisson and Gaussian observations, and individual Multinomial observations with a Dirichlet prior. You can supply a log likelihood directly with `LogWeight` and `LogMonomialPotential(a, b, c)` for probabilities, `LogLinearPotential(a, b, c)` for rates, or `QuadraticPotential(J, h, c)` for a scalar Gaussian. Each includes the additive constant `c` in the log evidence. Use a nonnegative rate increment or precision and ensure that the updated shapes are positive.

### Gaussian vectors

A linear measurement of a Gaussian vector is Gaussian. For example, suppose the two coordinates of `x` are independent standard normals. The observation `x[1] - x[2]` with independent noise of standard deviation `0.5` has variance `2.25`.

```jldoctest staging
julia> using LinearAlgebra: dot

julia> prior = MvNormal(zeros(2), 1.);

julia> sensor = @λ x -> Normal(dot([1., -1.], x), 0.5);

julia> predicted = materialize(densityplan(SymBind(prior, sensor)));

julia> logdensityof(predicted, 0.2) ≈ logdensityof(Normal(0., 1.5), 0.2)
true

julia> measured = condition_measure(Joint(prior, sensor), 2, 0.2);

julia> materialize(simplify(normalize_measure(measured))).μ ≈ [0.2, -0.2] / 2.25
true
```

For a vector of observations the kernel can be `@λ x -> MvNormal(A*x + b, R)`. The second argument is a square factor of the noise covariance. Use `MvNormal(; μ = A*x + b, Σ = V)` for the covariance itself. The rule requires full-dimensional Gaussian laws and noise independent of `x`. A known rectangular factor stays symbolic because its density can use a subspace as its reference.

### Finite mixtures

A finite latent variable gives a loop over its possible values. Here both observations share one coin flip. The two observations are independent conditional on the flip.

```jldoctest staging
julia> coin = Bernoulli(0.3);

julia> pair = SymBind(coin, @λ b -> Power(Normal(IfTerm(b, 1., -1.), 1.), 2));

julia> point = variable(:point);

julia> score = densityplan(LogDensity(pair, point));

julia> materialize(score; point = [-1., 1.]) ≈ 2logdensityof(Normal(), 0.) - 2
true
```

Putting `Power` outside the bind would flip a new coin for each observation. The e-graph can sum over a Bernoulli, Binomial or Categorical prior when every state uses the same reference measure for the observations. It combines scores in log space and skips the likelihood for states of zero probability. A Categorical law shares the computation of its normalizing constant across states.

For a `Superpose`, masses add even when the reference measures differ. Densities can be added directly only for a common reference. For example, a point mass at zero mixed with a continuous normal needs the runtime's treatment of the atom.

This matters for conditioning too. Suppose the atom moves with an integer latent state `k`. At the observation 2, the atom can contribute only when `k = 2`. The continuous component assigns zero probability to that point. Comparing a probability mass for one state with a probability density for another would give the wrong posterior.

```jldoctest staging
julia> kernel = @λ k -> Superpose(Scale(0.5, Normal(2, 1)), Scale(0.5, DiracTerm(k)));

julia> mixed = Joint(Binomial(4, 0.5), kernel);

julia> simplify(condition_measure(mixed, 2, 2)) isa Conditioned
true

julia> reference = Superpose(LebesgueTerm(), CountingTerm());

julia> observed = condition_measure(mixed, 2, 2, reference);

julia> materialize(simplify(Mass(observed))) ≈ 0.5 * 6 / 16
true

julia> posterior = materialize(simplify(normalize_measure(observed)));

julia> exp(logdensityof(posterior, 2)) ≈ 1
true
```

The automatic query stays symbolic because a common reference could not be established. Here the sum of Lebesgue measure and counting measure on the integers dominates every conditional law, so we can give it explicitly.

### Expectations and unnormalized integrals

For the mixture above, a single observation has conditional mean either 1 or −1 and conditional variance 1. Its second moment is 2 in either case.

```jldoctest staging
julia> observation = SymBind(coin, @λ b -> Normal(IfTerm(b, 1., -1.), 1.));

julia> materialize(Integral(identity, observation)) ≈ -0.4
true

julia> materialize(Integral(abs2, observation)) ≈ 2
true

julia> materialize(Integral(@λ(x -> (x - 2)^2), Scale(3., Normal(2., 1.))))
3.0
```

[`Integral`](@ref Symbolic.Integral) keeps the mass of its measure. It can change variables under a pushforward, integrate the two draws of a bind in order, and sum over a finite support or the parts of a superposition. Affine functions and their squares have formulas for several common scalar families. Use `@λ` to make the structure of a function visible. When no formula is available, `simplify` leaves an integral and `materialize` raises an error.

For a signed integrand, check that the integral of its absolute value is finite.
For example, a centered Normal with scale `1 + abs(x)` has conditional mean
zero for every `x`. If `x` is Cauchy, the expected absolute value is infinite.
The two tails cannot cancel to give a mean. The rule for iterated integration
leaves that query symbolic. A Normal outer draw gives a finite absolute moment.

```jldoctest staging
julia> channel = @λ x -> Normal(0., 1. + abs(x));

julia> simplify(Integral(identity, SymBind(Cauchy(), channel))) isa Integral
true

julia> materialize(Integral(identity, SymBind(Normal(), channel)))
0.0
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

The conditions are checked with the original input types. In the formula, the symbols for the parameters and data represent floating-point numbers. The formula must agree with `logdensityof` wherever it gives a finite value. Check that on ordinary data, at support boundaries, and with the element types you expect to use.

See the [Symbolic API](api_symbolic.md) for the public functions and [Staging internals](staging_internals.md) for how a plan is built and evaluated.
