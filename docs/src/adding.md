```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# Adding a New Measure

This page adds the Gompertz distribution and then [a family of counts](@ref "A family of counts"). The Gompertz distribution models lifetimes for which the risk of dying grows exponentially with age. It has a shape ``η`` and a scale ``σ``, and the density

```math
f(x) = \frac{η}{σ} \exp\!\left(\frac{x}{σ} - η \left(e^{x/σ} - 1\right)\right), \qquad x ≥ 0.
```

The examples extend MeasureBase methods and check derivatives with ForwardDiff. In the Julia package prompt, run `add MeasureBase ForwardDiff` in the environment where you installed MeasureTheory.

## A density

[`@parameterized`](@ref) declares the type and its positional constructor. Each set of parameter names needs a `@kwstruct`. Then there are four methods to write.

```jldoctest gompertz; output = false
using MeasureBase, MeasureTheory
using MeasureBase: LebesgueBase
using MeasureTheory: ScalarFamily, @kwstruct, static

@parameterized Gompertz(η, σ) <: ScalarFamily
@kwstruct Gompertz(η, σ)

MeasureBase.massof(::Gompertz) = static(1.0)
MeasureBase.insupportof(::Gompertz, x) = x isa Real && 0 ≤ x < Inf
MeasureBase.basemeasure(d::Gompertz) = weightedmeasure(log(d.η / d.σ), LebesgueBase())
MeasureBase.logdensity_def(d::Gompertz, x) = (z = x / d.σ; z - d.η * expm1(z))

# output

```

That's enough for densities, also those of products, powers, mixtures, and any other combination:

```jldoctest gompertz
julia> d = Gompertz(0.1, 2.0)
Gompertz(η = 0.1, σ = 2.0)

julia> logdensityof(d, 3.0)
-1.8439011805877974

julia> logdensityof(d^3, [1.0, 2.0, 3.0])
-6.572066037611696

julia> logdensityof(d, -1.0)
-Inf

julia> logdensityof(d, "three")
ERROR: ArgumentError: A variate of `Gompertz` is a real number, but this is a `String`
[...]
```

- The part of the log-density that doesn't depend on `x` belongs in the base measure. It's computed once for many points.
- `logdensity_def` is also called for numbers outside of the support, before the result is replaced by `-Inf`. It must not throw for them, so write `log(max(x, 0))` rather than `log(x)`.
- A `ScalarFamily` has real numbers as variates. For a family of vectors, leave out `<: ScalarFamily`, and declare `MeasureBase.mspace_ndims(::Type{<:MyFamily}) = 1`.

## Draws, probabilities and quantiles

If `X` has a Gompertz distribution, then ``Z = η (e^{X/σ} - 1)`` has a standard exponential distribution. Tell MeasureTheory about this function and its inverse:

```jldoctest gompertz; output = false
using MeasureTheory: ImageOf

MeasureTheory.cdfrule(::Gompertz) = ImageOf(StdExponential())
MeasureTheory.tosource(d::Gompertz, x) = d.η * expm1(max(x, 0) / d.σ)
MeasureTheory.fromsource(d::Gompertz, z) = d.σ * log1p(z / d.η)
MeasureTheory.support_ends(::Gompertz) = (0, Inf)
MeasureBase.preferred_stdmeasure(::Type{<:Gompertz}) = StdExponential

# output

```

Now there are draws, the CDF, its complement, their logs and inverses, and transports to other measures. For a large `x`, `logcsmf(d, x)` gives a finite log-probability even when `1 - smf(d, x)` rounds to zero.

```jldoctest gompertz
julia> using Random: Xoshiro

julia> x = rand(Xoshiro(1), d^100_000); round(count(<(3.0), x) / 100_000; digits = 2)
0.29

julia> smf(d, 3.0)
0.29402037878058385

julia> invsmf(d, 0.5)
4.141677236245092

julia> logcsmf(d, 30.0)
-326901.63724721107

julia> transport_to(Normal(), d)(3.0)
-0.5416774054183378
```

Not every distribution is a function of a simpler one. [`cdfrule`](@ref) lists the other possibilities, among them a pair of tail probabilities, and measures on the integers. If there's a faster way to draw than through `fromsource` or the quantiles, write it as a method of `MeasureBase.rand_impl(ctx, d)`, using `MeasureBase.get_rng(ctx)` for the random generator and `MeasureBase.get_precision(ctx)` for the requested floating-point type. This defines the sampler for `rand(d)`.

For a batch such as `rand(d^100)`, an image rule draws from its source and transforms the whole batch. To use your point sampler for ordinary host arrays with a runtime size, also define `MeasureTheory.drawrule(::MyFamily) = nothing`. Statically sized batches and device arrays may still use MeasureBase's default sampler.

## More than one parameterization

Rates are as common as scales. [`scaleof`](@ref)`(d)` finds the scale among the parameters `σ`, `λ`, `logσ`, `logλ`, `σ²` and `τ`, so one definition is enough for all of them:

```jldoctest gompertz; output = false
using MeasureTheory: scaleof, scaled, unscaled, logscale

@kwstruct Gompertz(η, λ)

MeasureBase.basemeasure(d::Gompertz) =
    weightedmeasure(log(d.η) - logscale(scaleof(d)), LebesgueBase())
function MeasureBase.logdensity_def(d::Gompertz, x)
    z = unscaled(scaleof(d), x)
    return z - d.η * expm1(z)
end
MeasureTheory.tosource(d::Gompertz, x) = d.η * expm1(unscaled(scaleof(d), max(x, 0)))
MeasureTheory.fromsource(d::Gompertz, z) = scaled(scaleof(d), log1p(z / d.η))

# output

```

```jldoctest gompertz
julia> logdensityof(Gompertz(η = 0.1, λ = 0.5), 3.0) == logdensityof(d, 3.0)
true

julia> Gompertz(η = 0.1, rate = 0.5)
ERROR: ArgumentError: Gompertz doesn't accept the parameters (rate, η). It accepts (η, λ) or (η, σ).
[...]
```

`KeywordCalls.@kwalias Gompertz [rate => λ]` would make this work too.

## Another name for a known measure

An Erlang distribution is a gamma distribution with an integer shape. With a `proxy` and [`@delegate`](@ref), it can reuse the gamma distribution's methods.

```jldoctest gompertz; output = false
@parameterized Erlang(n, λ) <: ScalarFamily
@kwstruct Erlang(n, λ)

MeasureBase.proxy(d::Erlang) = Gamma(k = d.n, λ = d.λ)
MeasureTheory.@delegate Erlang

# output

```

```jldoctest gompertz
julia> e = Erlang(3, 0.5)
Erlang(n = 3, λ = 0.5)

julia> logdensityof(e, 5.0), smf(e, 5.0), mean(e), var(e)
(-2.0537128973715806, 0.4561868841166705, 6.0, 12.0)
```

## A family of counts

Suppose a die has faces numbered from 1 to `n`. Face `k` comes up with probability ``2k / (n(n+1))``, so the highest face is `n` times as likely as the lowest. The base measure counts the faces. Supply a test value on the support, even when `n = 1`.

```jldoctest die; output = false
using MeasureTheory, MeasureBase, Statistics
using MeasureBase: CountingBase
using MeasureTheory: @kwstruct, ScalarFamily, IntegerTails, static

@parameterized LoadedDie(n) <: ScalarFamily
@kwstruct LoadedDie(n)

MeasureBase.massof(::LoadedDie) = static(1.0)
MeasureBase.basemeasure(::LoadedDie) = CountingBase()
MeasureBase.testvalue(::Type{T}, ::LoadedDie) where {T} = 1
MeasureTheory.valid_params(d::LoadedDie) = d.n isa Int && d.n ≥ 1
MeasureBase.insupportof(d::LoadedDie, x) =
    x isa Real && !(x isa Bool) && isinteger(x) && 1 ≤ x ≤ d.n
function MeasureBase.logdensity_def(d::LoadedDie, x)
    n = float(d.n)
    return log(2 * max(float(x), 1)) - log(n) - log(n + 1)
end

# output

```

Use `IntegerTails()` for a family on consecutive integers. The rule needs the support endpoints and `tails(d, k)` giving ``(P(X ≤ k), P(X > k))`` for each integer from the first point through the second to last one. For a six-sided die, the first three probabilities add up to ``(1+2+3)/21 = 2/7``.

Here we'll compute the tails from successive probability ratios. The ratio ``P(X = k + 1) / P(X = k)`` is ``(k + 1)/k`` for `1 ≤ k < n`. With [`pmf_ratio`](@ref) and the mean, `summed_logtails` chooses a direction and sums terms of the probability mass function. When you have a direct formula for both tails, you can supply it instead.

```jldoctest die; output = false
MeasureTheory.cdfrule(::LoadedDie) = IntegerTails()
MeasureTheory.support_ends(d::LoadedDie) = (1, d.n)
Statistics.mean(d::LoadedDie) = (2.0 * d.n + 1) / 3
MeasureTheory.pmf_ratio(::LoadedDie, k) = 1 + 1 / k
MeasureTheory.logtails(d::LoadedDie, k) = MeasureTheory.summed_logtails(d, k)
MeasureTheory.tails(d::LoadedDie, k) = map(exp, MeasureTheory.logtails(d, k))
MeasureTheory.quantile_guess(d::LoadedDie, level) =
    d.n * sqrt(MeasureTheory.level_prob(level))

# output

```

The quantile is the smallest integer at which the CDF reaches a given level. The search starts at [`quantile_guess`](@ref) and corrects the guess, so the approximation only affects how much work the search takes. For this die, `smf(d, k)` is ``k(k+1)/(n(n+1))``, roughly ``(k/n)^2``. Solving the approximation for `k` gives the guess above. The default guess uses `mean(d)` and `std(d)`. Define both or supply your own guess, because `invsmf` and the default integer sampler use it. On an unbounded support, compute a small upper tail directly to preserve accuracy even when the CDF rounds to one.

```jldoctest die
julia> die = LoadedDie(6);

julia> smf(die, 3) ≈ 2 / 7
true

julia> invsmf(die, 0.5)
5

julia> all(k -> k in 1:6, rand(die^100))
true
```

Check the CDF against the formula at every face, including the endpoints. At a jump, the CDF of the quantile can exceed the requested probability.

```jldoctest die; output = false
using Test
using MeasureBase.Interface: test_interface

test_interface(die)
for k in 1:die.n
    @test smf(die, k) ≈ k * (k + 1) / (die.n * (die.n + 1))
    @test invsmf(die, smf(die, k)) == k
end
for p in (0.01, 0.25, 0.5, 0.9, 1.0)
    k = invsmf(die, p)
    @test smf(die, k - 1) < p ≤ smf(die, k)
end

# output

```

## Optional methods

| Method | What it's for |
|:---|:---|
| `Statistics.mean(d)`, `Statistics.var(d)` | Moments, if they're known |
| [`valid_params`](@ref)`(d)` | An error for draws with a parameter that's out of its domain |
| [`as`](@ref)`(d)`, [`asparams`](@ref)`(::Type{<:Gompertz}, ::StaticSymbol{:η})` | Unconstrained variates and parameters for TransformVariables.jl, in a package extension |
| [`distproxy`](@ref)`(d)` | The same distribution in Distributions.jl, in a package extension |

## Tests

MeasureBase can check that the methods fit together. `test_smf` is for measures on the real numbers, and `test_transport` for those with a `preferred_stdmeasure`:

```jldoctest gompertz; output = false
using Test
using MeasureBase.Interface: test_interface, test_smf, test_transport

for d in (Gompertz(0.1, 2.0), Gompertz(η = 0.1, λ = 0.5))
    test_interface(d)
    test_smf(d)
    test_transport(Normal(), d)
end

# output

```

These tests can't know which distribution you had in mind, so also compare `logdensityof(d, x)` to a formula or to another package. The CDF is an independent check of the density:

```jldoctest gompertz
julia> using ForwardDiff: derivative

julia> derivative(x -> smf(d, x), 3.0) ≈ densityof(d, 3.0)
true
```

## Primitive measures

Every chain of base measures ends in a _primitive_ measure, which is its own base measure. Those of MeasureBase are nearly always enough: `LebesgueBase()` for lengths, areas and volumes, `CountingBase()` for the integers, `Dirac(x)` for a single point, and `Lebesgue(StdSimplex(k))` for the probability vectors of length `k`. To measure sets in a new way, define a subtype of `MeasureBase.PrimitiveMeasure` and its `insupportof`. The log-density of a primitive measure with respect to itself is zero.
