```@meta
CurrentModule = MeasureTheory
```

# Staging internals

How does the growth model in [Faster Log-Densities](staging.md) avoid reading 24 heights at every step?
The weeks and heights stay fixed while the intercept, slope and scale change. A plan separates the
work that uses only the data from the work that needs the current parameters.

The following notes are for contributors working on the compiler. The internal functions below can
change between versions. Model code can use the [Symbolic API](api_symbolic.md).

## Which steps use the e-graph?

Both optimizers use `SymbolicCodegen.BINDER_THEORY` for application, sequential
`let` bindings and projections. A repeatedly used argument such as `sin(x)` in
`(@λ u -> u + u)(sin(x))` gets a shared binding. The e-graph can drop a dead
binding when evaluation is safe to skip, or narrow its scope to expose a
data-only factor. A table lookup can skip building a table only when the other
entries are safe to omit. In particular, a read from a dense vector checks
the entire range of the original table.

In `Symbolic`, the `:bind` rules add alternative ways to compose kernels and
deterministic maps. They run alongside the `:statistical` rules, so a newly
exposed conjugate pair can collapse in the same graph. Exchanging draws
requires independence and evidence that both measures are σ-finite. A
generative sampling plan excludes rules that could delete or reorder draws.

Lexical substitution and canonical naming implement the binding operations
used by the rules. The measure optimizer also evaluates queries such as mass
and conditioning with its existing tree simplifier. Density expansion can
ask the binder theory for the result of a kernel before choosing a density
formula. After extraction, the compiler assigns names and schedules shared
computations in their lexical scopes.

## From a measure to an expression

[`compile_measure_logdensity`](@ref Symbolic.compile_measure_logdensity) keeps the original density as its
definition. It also expands the density into an expression whose sums and support checks the compiler
can inspect. In the growth model each observation contributes a squared residual and a normalization
term. The residual depends on the coefficients, but the matrix of weeks, intercepts and heights does
not. A QR factorization of that matrix can be shared by all evaluations.

```@autodocs
Modules = [Symbolic]
Public = false
Filter = f -> f !== Symbolic.density_formula && f !== Symbolic.term_cost
```

## From an expression to a callable

[`compile_staged`](@ref SymbolicCodegen.compile_staged) uses the stages in the
[`StageEnv`](@ref SymbolicCodegen.StageEnv) to decide when each check and summary can be computed.
In the example with separate predictor and response stages, changing only the response lets the
runner reuse work that depends only on the predictors. Changing a predictor invalidates both stages.

The operands of a `SymCall` can be a mix of terms and Julia values, so the
symbolic tree stores them in a `Vector{Any}`. The compiler emits ordinary
Julia calls with separate arguments. For example, the definition of
`(@λ (a, b) -> a - b)(x, y)` evaluates `x` and `y` into local variables
and subtracts them. Both the optimized call and its fallback must infer
the result type for the bound function to return an unboxed number. Test
this with `@inferred` on the bound function and measure allocations after
the first call.

To check a new optimization, bind the same inputs to two plans, one with the default settings and
one with `optimize = false`. Compare their values and derivatives. Try a nearly exact fit as well as
noisy data. If the residual is too small to recover reliably from the summary, the bound function
can evaluate the original definition. Repeat the comparison after changing an array in place and
binding it again to the same runner. This also tests whether cached summaries are refreshed.

```@autodocs
Modules = [SymbolicCodegen]
Public = false
```
