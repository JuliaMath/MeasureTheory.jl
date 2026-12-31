```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# Adding a New Measure

This page adds the Gompertz distribution, a model of lifetimes for which the risk of dying grows exponentially with age. It has a shape ``η`` and a scale ``σ``, and the density

```math
f(x) = \frac{η}{σ} \exp\!\left(\frac{x}{σ} - η \left(e^{x/σ} - 1\right)\right), \qquad x ≥ 0.
```

## A density

[`@parameterized`](@ref) declares the type and its positional constructor. Each set of parameter names needs a `@kwstruct`. Then there are four methods to write:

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

Now there are draws, the CDF, its complement, their logs and inverses, and transports to other measures. All of them are accurate far out in the tails, where `1 - smf(d, x)` would round to zero:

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

Not every distribution is a function of a simpler one. [`cdfrule`](@ref) lists the other possibilities, among them a pair of tail probabilities, and measures on the integers. If there's a faster way to draw than through `fromsource` or the quantiles, write it as a method of `MeasureBase.rand_impl(ctx, d)`, as in `rand_impl(ctx::MeasureBase.GenContext, d::MyFamily) = d.σ * randn(ctx)`. `rand(d)`, `rand(d^n)` and every combination that includes `d` will use it.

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

An Erlang distribution is a gamma distribution with an integer shape. With a `proxy` and [`@delegate`](@ref), it does everything that the gamma distribution does:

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
