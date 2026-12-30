```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory)
```

# Adding a New Measure

## Parameterized Measures

This is the most common kind of measure in `MeasureTheory.jl`, used to describe families of probability distributions with multiple parameterizations.

When implementing a new measure in an external package, import the core traits from `MeasureBase`, `KeywordCalls`, `Static`, and `Random`:

```julia
using MeasureBase
using MeasureTheory: @parameterized, AFFINEPARS, affine
using KeywordCalls: @kwstruct, @kwalias
using Static: static
using Random: Random, AbstractRNG
```

### Declaring a Parameterized Measure

Start with `@parameterized` and `@kwstruct` (from `KeywordCalls.jl`):

```julia
@parameterized Normal(μ, σ)
@kwstruct Normal()
@kwstruct Normal(μ, σ)
```

A `ParameterizedMeasure` can support multiple parameterizations, dispatched on the parameter names tuple `N` in `Normal{N,T}`:

```julia
julia> Normal(-3.0, 2.1)
Normal(μ = -3.0, σ = 2.1)
```

For scalar measures, declare the variate space size and total mass:

```julia
MeasureBase.mspace_flatsize(::Type{<:Normal}) = ()
MeasureBase.mspace_elsize(::Normal) = ()
MeasureBase.massof(::Normal) = static(1.0)
MeasureBase.insupportof(::Normal, x) = x isa Real && isfinite(x)
```

### Defining a Base Measure and Log-Density

Measures define their log-density `logdensity_def(d, x)` relative to `basemeasure(d)`:

```julia
@inline MeasureBase.logdensity_def(::Normal{()}, x) = muladd(x, x, log2π) / (-2)
@inline MeasureBase.basemeasure(::Normal{()}) = LebesgueBase()
```

Note that `MeasureBase` evaluates `logdensity_def` before applying the `insupportof` mask (so device and traced evaluations remain branch-free). For bounded or positive supports, clamp `Real` arguments to a safe interior value inside `logdensity_def` so out-of-support evaluations never throw `DomainError` before `insupportof` masks the result to `-Inf`:

```julia
@inline function MeasureBase.logdensity_def(d::Beta{(:α, :β)}, x)
    _x = _unit(x)
    return _xlogy(d.α - 1, _x) + _xlog1py(d.β - 1, -_x)
end

@inline function MeasureBase.basemeasure(d::Beta{(:α, :β)})
    weightedmeasure(-logbeta(d.α, d.β), LebesgueBase())
end
```

Location-scale parameterizations (`μ`, `σ`, `λ`) can delegate to `AffinePushfwd` via `proxy` and `MeasureBase.@useproxy`:

```julia
for N in AFFINEPARS
    @eval begin
        MeasureBase.proxy(d::Normal{$N,T}) where {T} = affine(paramsof(d), Normal())
        @useproxy Normal{$N,T} where {T}
    end
end
```

### Random Sampling and Interface Testing

`@parameterized` automatically bridges `MeasureBase.rand_impl(ctx::GenContext, d)` to `Base.rand(rng::AbstractRNG, ::Type{T}, d)` and converts floating-point outputs to the context precision `T`:

```julia
Base.rand(rng::Random.AbstractRNG, ::Type{T}, ::Normal{()}) where {T} = randn(rng, T)
Base.rand(rng::Random.AbstractRNG, ::Type{T}, μ::Normal) where {T} = rand(rng, T, proxy(μ))
```

Always validate new measures with `MeasureBase.Interface.test_interface(μ)` (with `using Test` loaded in your test suite, plus `MeasureBase.Interface.test_smf(μ)` and `MeasureBase.Interface.test_transport(ν, μ)` where applicable), and compare `logdensityof(μ, x)` against an analytical or `Distributions.jl` reference. To participate in ecosystem extensions, you can also define `MeasureTheory.as(d::MyMeasure)` / `MeasureTheory.asparams(::Type{<:MyMeasure{(:θ,)}})` (when `TransformVariables` is loaded) and `MeasureTheory.distproxy(d::MyMeasure)` (when `Distributions` is loaded).

## Primitive Measures

A _primitive_ measure serves as a root reference measure: it has itself as its own `basemeasure` (`basemeasure(μ) === μ`) and zero `logdensity_def`:

```julia
struct MyRoot <: MeasureBase.PrimitiveMeasure end
MeasureBase.insupportof(::MyRoot, x) = ...
```

Standard primitive reference measures from `MeasureBase` include `LebesgueBase()` (1D Lebesgue measure), `CountingBase()` (counting measure), `Dirac(x)` (point mass $\delta_x$), and intrinsic manifold/subspace coordinate measures such as `Lebesgue(StdSimplex(k))` (intrinsic $(k - 1)$-dimensional simplex coordinate Lebesgue measure, relative to which `Dirichlet(k, 1.0)` has density $(k - 1)!$).
