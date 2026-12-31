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
| Bind data and evaluate | [`StagedRunner`](@ref SymbolicCodegen.StagedRunner), [`bind_stages!`](@ref SymbolicCodegen.bind_stages!), [`BoundStagedCallable`](@ref SymbolicCodegen.BoundStagedCallable) |
| Write a joint measure | [`Joint`](@ref Symbolic.Joint), [`Lambda`](@ref SymbolicCodegen.Lambda), [`IndexedProduct`](@ref Symbolic.IndexedProduct) |
| Condition or marginalize | [`condition_measure`](@ref Symbolic.condition_measure), [`normalize_measure`](@ref Symbolic.normalize_measure), [`marginal`](@ref Symbolic.marginal) |
| Simplify and supply values | [`simplify`](@ref Symbolic.simplify), [`materialize`](@ref Symbolic.materialize) |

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
