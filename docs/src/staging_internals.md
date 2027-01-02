```@meta
CurrentModule = MeasureTheory
```

# Staging internals

How does the growth model in [Faster Log-Densities](staging.md) avoid reading 24 heights at every step?
The weeks and heights stay fixed while the intercept, slope and scale change. A plan separates the
work that uses only the data from the work that needs the current parameters.

The following notes are for contributors working on the compiler. The internal functions below can
change between versions. Model code can use the [Symbolic API](api_symbolic.md).

## What must a rewrite preserve?

Two variables can print with the same name and refer to different inputs.
Each free variable keeps its identity. A `Lambda` binds distinct parameters
simultaneously. A `LetTerm` binds them one at a time, so a closure made in
one definition keeps its meaning if a later definition reuses a name.
Before graph insertion and common subexpression elimination, the compiler
chooses canonical identifiers for bound variables by the height of the
binders below them. Sibling copies of the same function then compare equal.
Every rewrite reserves the free variables of the whole input, including
names used only in another branch. When pricing a `let`, each definition
sees the earlier bindings and any outer variable its own name will shadow.
The tests check these names against a separate representation that counts
the distance back to the binder at each occurrence (de Bruijn indices).

The scalar language assumes pure computations. A call evaluates its arguments
even when the function ignores one. A conditional evaluates only the selected
branch. Moving a possible bounds or domain error across that boundary can
change the result.

For measures, the query determines which equivalence relation the e-graph must
preserve (see [`Symbolic.SemanticEquivalence`](@ref) and
[`Symbolic.objective_equivalence`](@ref)):

- `EQUIV_TRACE` ([`Symbolic.GenerativeTraceObjective`](@ref), `collapse = false`)
  preserves the sequence of random draws and the state of the random number
  generator, admitting only binder and deterministic pushforward rules.
- `EQUIV_ROOTED_DENSITY` ([`Symbolic.SimplicityObjective`](@ref),
  [`Symbolic.DensityObjective`](@ref)) preserves the measure, its variate space,
  and its implicit `rootmeasure`, so `logdensityof` agrees pointwise up to
  rounding. In particular, zero weights retain non-Lebesgue roots and variate
  spaces instead of collapsing to `ZeroMeasure()`, and `Superpose` drops a
  zero-mass component only when a surviving component already covers its root.
- `EQUIV_MEASURE` ([`Symbolic.CollapsedSamplingObjective`](@ref)) requires
  equality as set functions (which also governs `Mass`, `LogMass`, `Integral`,
  and `LogDensityRel` against an explicit fixed reference).

As in Scherrer and Schauer (2022, arXiv:2110.00602), `rootmeasure` is the fixed
point of a chosen `basemeasure` chain—a local dominating reference rather than
an invariant of the abstract measure alone—so `logdensity_rel` depends only on
`EQUIV_MEASURE` while `logdensityof` requires `EQUIV_ROOTED_DENSITY`.

In both `SymbolicCodegen` and `Symbolic`, rewrite preconditions are centralized
as named assumption predicates (`assumptions.jl`) paired with `RuleContract`
tables (`SCALAR_RULE_CONTRACTS` and `MEASURE_RULE_CONTRACTS`). Each predicate
returns `true` only when the compiler has established its precondition; invalid
equivalences are tested directly on the saturated e-graph (`!in_same_class`)
before extraction so a cost heuristic cannot mask an unsound merge.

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
requires independence and evidence that both measures are σ-finite. In a
generative sampling plan the e-graph can resolve binders and compose maps.
It keeps the original parameterization and leaves an indexed product in
place, even when all factors are identical. Drawing a vector in one call
can consume a different sequence of random bits from drawing one element
at a time.

The `:mixture` and `:integral` rules can turn a latent variable into a single
loop over its support, distribute an integral over a sum of measures, or
change variables under a pushforward. A conditional density can become
a log potential. The `:cone_weight` rules combine such potentials and
preserve the evidence along with the new distribution. These alternatives
share one measure e-graph.

For repeated counts, the posterior depends on totals but the evidence also
depends on how those totals split across observations. With a Gamma prior,
the total of independent Poisson counts has a negative binomial predictive
law. Given the first `j` observations' total, the last of those counts is
binomial with probability `1/j`. For a common Binomial success probability
with a Beta prior, the analogous split is hypergeometric. Scoring the split
as the data arrive avoids subtracting large log-factorials. The compiler
can cache the split probability and both counts while the parameters of
the prior are still unknown.

Lexical substitution and canonical naming implement the binding operations
used by the rules. The measure optimizer also evaluates queries such as mass
and conditioning with its existing tree simplifier. Density expansion can
ask the binder theory for the result of a kernel before choosing a density
formula. After extraction, the compiler assigns names and schedules shared
computations in their lexical scopes.

## From a measure to an expression

[`compile_measure_logdensity`](@ref Symbolic.compile_measure_logdensity) first resolves marginal
densities, including those inside products and joints. A raw bind can be sampled even when
its density needs integration. In that case the resolved density supplies the definition
for both the fallback and `optimize = false`. Ordinary family densities retain their
original parametrization. The compiler expands the definition into an expression whose sums and support checks it
can inspect. In the growth model each observation contributes a squared residual and a normalization
term. The residual depends on the coefficients, but the matrix of weeks, intercepts and heights does
not. A QR factorization of that matrix can be shared by all evaluations.

[`explain`](@ref SymbolicCodegen.explain) records the measure saturation when the density
needs one, then the scalar saturation when enabled. Proposal counts include repeat
applications of the named dynamic rules in later iterations. The candidates are the
remaining scalar choices after pruning. Inspect the selected candidate and the scheduled
loops to see what the compiler actually chose. Each element of `plan.schedules`
represents an outer pass and records its inner loops in `nested`. For example,
a sum of dot products has one pass over the rows and an inner loop over the
columns. The stage summary in `explain(plan)` lists both loops in that order.
A bound plan records the preparation
decision at the time of binding. Inspecting a later evaluation leaves that record intact.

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
