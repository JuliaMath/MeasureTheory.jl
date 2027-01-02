```@meta
CurrentModule = MeasureTheory
```

# Symbolic API

See [Faster Log-Densities](staging.md) for a worked example. For the implementation of a plan, see [Staging internals](staging_internals.md).

## Common tasks

| Task | Functions and types |
|:-----|:--------------------|
| Declare what a model depends on | [`variable`](@ref SymbolicCodegen.variable), [`StageEnv`](@ref SymbolicCodegen.StageEnv), [`Workload`](@ref SymbolicCodegen.Workload) |
| Compile a log-density | [`compile_measure_logdensity`](@ref Symbolic.compile_measure_logdensity), [`StagedPlan`](@ref SymbolicCodegen.StagedPlan) |
| Inspect a plan or one evaluation | [`explain`](@ref SymbolicCodegen.explain) |
| Bind data and evaluate | [`StagedRunner`](@ref SymbolicCodegen.StagedRunner), [`bind_stages!`](@ref SymbolicCodegen.bind_stages!), [`BoundStagedCallable`](@ref SymbolicCodegen.BoundStagedCallable) |
| Write a joint measure | [`Joint`](@ref Symbolic.Joint), [`Lambda`](@ref SymbolicCodegen.Lambda), [`IndexedProduct`](@ref Symbolic.IndexedProduct) |
| Condition or marginalize | [`condition_measure`](@ref Symbolic.condition_measure), [`normalize_measure`](@ref Symbolic.normalize_measure), [`marginal`](@ref Symbolic.marginal) |
| Integrate or compute evidence | [`Integral`](@ref Symbolic.Integral), [`Mass`](@ref Symbolic.Mass), [`LogMass`](@ref Symbolic.LogMass) |
| Simplify and supply values | [`simplify`](@ref Symbolic.simplify), [`materialize`](@ref Symbolic.materialize) |

## Collapsing a chain or keeping its draws

Suppose `z` and `x` are independent, and the last draw has mean `z + x`. The
e-graph can exchange the first two draws. That puts the two Normal distributions
next to each other, so the optimizer can integrate out `z`.

```jldoctest
julia> using MeasureTheory, MeasureTheory.Symbolic

julia> model = SymBind(Normal(), @λ z -> SymBind(Cauchy(), @λ x -> Normal(z + x, 1)));

julia> alphaequiv(simplify(model), SymBind(Cauchy(), @λ x -> Normal(x, sqrt(2))))
true

julia> alphaequiv(samplingplan(model; collapse = false), model)
true
```

Use `collapse = false` when the draws and their order matter. A collapsed
plan preserves the law of the result and can consume a different number of
random variates. An unused draw still contributes its mass. For example,
`SymBind(Scale(3, Normal()), @λ z -> Cauchy())` simplifies to a Cauchy
measure of mass three.

## Measures

```@autodocs
Modules = [Symbolic]
Private = false
```

```@docs
Symbolic.density_formula
Symbolic.term_cost
```

## Expressions and plans

```@autodocs
Modules = [SymbolicCodegen]
Private = false
```
