```@meta
CurrentModule = MeasureTheory
```

# Staging internals

How does the growth model in [Faster Log-Densities](staging.md) avoid reading 24 heights at every step?
The weeks and heights stay fixed while the intercept, slope and scale change. A plan separates the
work that uses only the data from the work that needs the current parameters.

The following notes are for contributors working on the compiler. The internal functions below can
change between versions. Model code can use the [Symbolic API](api_symbolic.md).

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

To check a new optimization, bind the same inputs to two plans, one with the default settings and
one with `optimize = false`. Compare their values and derivatives. Try a nearly exact fit as well as
noisy data. If the residual is too small to recover reliably from the summary, the bound function
can evaluate the original definition. Repeat the comparison after changing an array in place and
binding it again to the same runner. This also tests whether cached summaries are refreshed.

```@autodocs
Modules = [SymbolicCodegen]
Public = false
```
