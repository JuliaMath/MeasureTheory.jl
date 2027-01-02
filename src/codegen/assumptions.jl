# Shared rewrite assumptions and contracts for scalar expressions and staged summaries.
#
# Each predicate below certifies a syntactic precondition conservatively: `true` means the
# property holds for all runtime inputs consistent with the scalar language's purity model;
# `false` means the compiler cannot prove it and the rewrite must decline.

"""
    RuleContract(name, theory, equivalence, assumptions, justification)

The soundness contract of an optimization rule or theory:
- `name`: identifier (matching the proposal name reported by [`explain`](@ref), or the rule name)
- `theory`: theory group (such as `:binder`, `:linear_op`, `:reduction`, `:bind`, `:mixture`)
- `equivalence`: strongest equivalence preserved (`:scalar_float_or_nan`, `:trace`,
  `:rooted_density`, or `:measure`)
- `assumptions`: tuple of symbolic assumption tags required by the rule
- `justification`: short mathematical or operational justification of the rule
"""
struct RuleContract
    name::Symbol
    theory::Symbol
    equivalence::Symbol
    assumptions::Tuple{Vararg{Symbol}}
    justification::String
end

"""
    SCALAR_RULE_CONTRACTS

Soundness contracts for every scalar e-graph rule in `SymbolicCodegen`. Under
`:scalar_float_or_nan`, evaluation order for potentially throwing expressions is preserved, and
any finite rewritten result (and derivative) agrees with the definition up to floating-point
rounding; non-finite results fall back to the definition in [`BoundStagedCallable`](@ref).
"""
const SCALAR_RULE_CONTRACTS = (
    RuleContract(
        :lambda_canonical, :binder, :scalar_float_or_nan,
        (:reserved_freevars, :distinct_binders),
        "Canonicalizing bound variable names by binder height preserves alpha-equivalence without capturing graph inputs.",
    ),
    RuleContract(
        :beta_reduce, :binder, :scalar_float_or_nan,
        (:discardable_or_eager, :reserved_freevars),
        "Instantiating a lambda shares multi-use or non-discardable lazy arguments in a sequential let so strict evaluation and errors are preserved.",
    ),
    RuleContract(
        :let_shrink, :binder, :scalar_float_or_nan,
        (:discardable_or_eager, :only_valid_projections, :reserved_freevars),
        "Flattening nested lets and inlining single-use or discardable bindings preserves sequential scope and strict argument evaluation.",
    ),
    RuleContract(
        :field_projection, :binder, :scalar_float_or_nan,
        (:discardable_siblings,),
        "Projecting a named tuple field directly is sound only when all omitted fields are discardable.",
    ),
    RuleContract(
        :tuple_projection, :binder, :scalar_float_or_nan,
        (:discardable_siblings,),
        "Indexing a tuple literal directly is sound only when the index is in bounds and all omitted elements are discardable.",
    ),
    RuleContract(
        :table_projection, :binder, :scalar_float_or_nan,
        (:uniform_table_body, :dense_bits_bounds),
        "Indexing a Tabulate at one position may skip building the full table only when omitted positions cannot raise shape or bounds errors.",
    ),
    RuleContract(
        :guarded_dot, :linear_op, :scalar_float_or_nan,
        (:regroup_safe_context, :inexact_arithmetic, :matched_axes),
        "Desugaring a dot product to a sum is guarded by usability and nonzero check so signed zeros and integer wraparound fall back to dot.",
    ),
    RuleContract(
        :let_narrow, :reduction, :scalar_float_or_nan,
        (:discardable_siblings, :reserved_freevars),
        "Narrowing a let into the unique operand that uses it preserves evaluation order when earlier operands are discardable.",
    ),
    RuleContract(
        :separate, :reduction, :scalar_float_or_nan,
        (:stage_known_domain, :regroup_safe_context, :matched_branch_throws, :inexact_arithmetic),
        "Factoring loop-invariant parameter coefficients out of a sum over a data-only domain preserves finite values up to rounding.",
    ),
    RuleContract(
        :partition, :reduction, :scalar_float_or_nan,
        (:stage_known_domain, :stage_known_predicate, :nonempty_branch_guard, :regroup_safe_context),
        "Splitting a conditional sum on a data-only predicate preserves evaluation by guarding each subset against empty domains.",
    ),
    RuleContract(
        :squares, :reduction, :scalar_float_or_nan,
        (:stage_known_domain, :affine_residual, :regroup_safe_context, :cancellation_fallback),
        "Evaluating a weighted sum of squared affine residuals from Welford or triangular summaries agrees when finite and well-conditioned.",
    ),
    RuleContract(
        :grouped, :reduction, :scalar_float_or_nan,
        (:stage_known_domain, :stage_known_group_key, :regroup_safe_context),
        "Grouping a sum by data-only keys reduces per-evaluation work to one pass over unique keys while preserving finite totals.",
    ),
    RuleContract(
        :qr, :reduction, :scalar_float_or_nan,
        (:stage_known_domain, :affine_residual, :regroup_safe_context, :cancellation_fallback),
        "Factorizing a data-only design matrix by QR reuses the design across response changes and falls back on cancellation or design AD.",
    ),
)

"""
    is_discardable(term) -> Bool

Whether evaluating `term` is guaranteed to terminate without throwing for all runtime types and
shapes of its free variables. Only discardable subterms may be dropped when unused or skipped
during record projection and `LetTerm` narrowing.
"""
is_discardable(t) = !_compound(t)
is_discardable(::Lambda) = true
is_discardable(t::TupleTerm) = all(is_discardable, t.elems)
is_discardable(t::NamedTupleTerm) = all(is_discardable, t.vals)
function is_discardable(t::SymCall)
    # A variable can be a vector or matrix. Scaling a numeric input by a
    # literal has no shape constraint. Adding arrays or multiplying two
    # unknowns can fail even if neither operand throws on its own.
    t.op === (*) && length(t.args) == 2 || return false
    a, b = t.args
    return a isa Real && b isa Variable || b isa Real && a isa Variable
end
const _discardable = is_discardable

"""
    is_eager_in(term, v::Variable) -> Bool

Whether `v` is guaranteed to be evaluated unconditionally before any lazy branch (`IfTerm`
branches or `Lambda` bodies) when `term` is evaluated. A single-use non-discardable argument
may be substituted directly for `v` only when `is_eager_in(body, v)` holds.
"""
is_eager_in(_, ::Variable) = false
is_eager_in(t::Variable, v::Variable) = t == v
is_eager_in(::Lambda, ::Variable) = false
is_eager_in(t::IfTerm, v::Variable) = is_eager_in(t.cond, v)
is_eager_in(t::SymTerm, v::Variable) = TI.isexpr(t) && any(a -> is_eager_in(a, v), TI.arguments(t))
function is_eager_in(t::LetTerm, v::Variable)
    for (name, rhs) in zip(t.vars, t.rhss)
        is_eager_in(rhs, v) && return true
        name == v && return false
    end
    return is_eager_in(t.body, v)
end
const _eager = is_eager_in

"""
    only_valid_projections(term, v::Variable, rhs) -> Bool

Whether every occurrence of `v` in `term` is an in-bounds projection of a `TupleTerm` or an
existing field projection of a `NamedTupleTerm`. Whole-record uses remain shared so repeated
pairing cannot blow up term size.
"""
function only_valid_projections(t, v::Variable, rhs)
    t isa Variable && return t != v
    if t isa GetField && t.obj == v
        return rhs isa NamedTupleTerm && t.field in rhs.names
    elseif t isa GetIndex && t.arr == v && length(t.indices) == 1
        k = only(t.indices)
        return rhs isa TupleTerm && k isa Int && checkbounds(Bool, rhs.elems, k)
    end
    return !_compound(t) || all(a -> only_valid_projections(a, v, rhs), TI.arguments(t))
end
const _only_projections = only_valid_projections

"""
    is_uniform_table_body(term) -> Bool

Whether a `Tabulate` body uses only shape-preserving arithmetic (`+`, `-`, `*`, `abs`, `abs2`)
on leaves, so evaluating one valid entry cannot mask a shape or bounds error at another index.
"""
is_uniform_table_body(t) = !_compound(t)
is_uniform_table_body(t::SymCall) = t.op in (+, -, *, abs, abs2) && all(is_uniform_table_body, t.args)
const _uniform_arithmetic = is_uniform_table_body

"""
    is_regroup_safe_call(op, args, has_explicit_sum::Bool) -> Bool

Whether `SymCall(op, args)` propagates non-finite results and cannot distinguish `-0.0` from
`+0.0` in values or `ForwardDiff` dual derivatives. Sums inside calls where this is `false`
(such as comparisons, `abs`, denominators, or `log1pexp` over an explicit sum) are marked
ordered before scalar saturation.
"""
function is_regroup_safe_call(op, args, has_explicit_sum::Bool)
    positive_power = op in (^, checked_pow) && length(args) == 2 && args[2] isa Integer && args[2] > 0
    # log1pexp is smooth at zero, so a logistic predictor can use a guarded
    # dot. Keep explicit sums ordered because log1pexp(-Inf) is finite.
    smooth = op === log1pexp && !has_explicit_sum
    return positive_power || smooth || op in (+, -, *, dot, abs2, float, wide, inexact, checked_mul)
end

"""
    is_known_nonnegative_finite(x) -> Bool

Whether `x` is statically known to be a finite real number `0 <= x < Inf`.
"""
is_known_nonnegative_finite(_) = false
is_known_nonnegative_finite(x::Real) = !isnan(x) && 0 <= x < Inf

"""
    is_known_positive_finite(x) -> Bool

Whether `x` is statically known to be a finite real number `0 < x < Inf`.
"""
is_known_positive_finite(_) = false
is_known_positive_finite(x::Real) = !isnan(x) && 0 < x < Inf
