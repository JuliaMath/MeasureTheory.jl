# The rewrites as rules for an e-graph, where a sum and the ways to compute it from summaries
# exist side by side until the stages and the workload decide between them.

using Metatheory: @theory, EGraphs, RewriteRule, SaturationParams, saturate!

# A sum of negative zero products can be -0.0 where dot gives +0.0.
# For integer inputs the sum deliberately gives NaN. A reciprocal or comparison
# can hide either discrepancy before the runner checks the final result.
@inline _use_dot_sum(x) = usable(x) && !has_zero_value(x)

function _guarded_dot(f, u, v)
    s = desugar(SymCall(f, Any[u, v]))
    s === nothing && return nothing
    # Calling via _apply keeps the fallback out of this rewrite's own e-class.
    original = SymCall(_apply, Any[f, u, v])
    return IfTerm(SymCall(_use_dot_sum, Any[s]), s, original)
end

# Keep (X * β)[i] intact here. Replacing the product inside a broadcast can
# change its sign before a nonlinear function runs. Linear summaries still use
# desugar directly in _separate_desugared.
"Dot products as sums with a fallback to the original operation."
const LINEAR_OP_THEORY = @theory u v begin
    dot(u, v) => _canonical(_guarded_dot(dot, representative(_egraph, u), representative(_egraph, v)))
    adjoint(u) * v => _canonical(_guarded_dot(*, representative(_egraph, u)', representative(_egraph, v)))
end

"""
    SmallestTerm

A term of an e-class with the fewest parts, kept up to date by the e-graph. All terms of a class
are equal, and the smallest is the least likely to contain a summary, which rules can't look into.
"""
struct SmallestTerm
    term::Any
    size::Int
end
function EGraphs.make(g::EGraph{SymTerm,SmallestTerm}, n::VecExpr)
    head = get_constant(g, v_head(n))
    v_isexpr(n) || return SmallestTerm(head, 1)
    args = SmallestTerm[g[id].data for id in v_children(n)]
    return SmallestTerm(construct_term(head, Any[a.term for a in args]), 1 + sum(a -> a.size, args; init = 0))
end
EGraphs.join(a::SmallestTerm, b::SmallestTerm) = b.size < a.size ? b : a

"An e-graph for rules that use [`representative`](@ref)"
term_graph(t::SymTerm) = EGraph{SymTerm,SmallestTerm}(alphacanonicalize(t))
"Return a smallest term of the equivalence class, as tracked by [`SmallestTerm`](@ref)."
representative(g::EGraph{SymTerm,SmallestTerm}, class) = g[class.id].data.term

# Equal up to the names of bound variables must mean equal in the e-graph
_canonical(::Nothing) = nothing
_canonical(t) = alphacanonicalize(t)

"""
    make_reduction_theory(senv::StageEnv; workload, group_covariates) -> Vector{RewriteRule}

Rules that add the summaries of [`separate_sum`](@ref), [`square_sum`](@ref) and
[`grouped_sum`](@ref) next to each sum over data.
"""
function make_reduction_theory(senv::StageEnv; workload::Workload = Workload(), group_covariates::Bool = false)
    isdata(v) = stageof(senv, v) <= STAGE_CONDITION
    # `rewrite(domain, i, body)` for a sum over a known domain that isn't itself a summary
    function apply(rewrite, g, D, f)
        domain, map = representative(g, D), representative(g, f)
        map isa Lambda && length(map.vars) == 1 || return nothing
        i = only(map.vars)
        all(isdata, ordered_freevars(domain)) || return nothing
        all(v -> v == i || isdata(v), ordered_freevars(map.body)) && return nothing
        return _canonical(rewrite(domain, i, map.body))
    end
    separated(D, i, body) = separate_sum(D, i, body, isdata)
    squares(store) = (D, i, body) -> square_sum(D, i, body, isdata; store_factorization = store)
    grouped(D, i, body) = grouped_sum(D, i, body, isdata; any_key = group_covariates)
    rules = @theory m D f begin
        Reduction(m::SumMonoid, D, f) => apply(separated, _egraph, D, f)
        Reduction(m::SumMonoid, D, f) => apply(squares(false), _egraph, D, f)
        Reduction(m::SumMonoid, D, f) => apply(grouped, _egraph, D, f)
    end
    workload.prefer_qr && append!(rules, @theory m D f begin
        Reduction(m::SumMonoid, D, f) => apply(squares(true), _egraph, D, f)
    end)
    return rules
end

"All rules used by [`compile_staged`](@ref)"
assemble_codegen_theory(senv::StageEnv; kwargs...) =
    RewriteRule[LINEAR_OP_THEORY; make_reduction_theory(senv; kwargs...)]

# Regrouping a sum can change the sign of zero or signal a failed rewrite
# with a nonfinite value. Neither is safe inside e.g. a reciprocal or a
# comparison. Mark such sums before saturation so they don't share an
# e-class with sums that can use summaries. The marker never reaches codegen.
struct OrderedSum <: AbstractMonoid end
_order_sums(t) = rebuild(_order_sums, t)
_order_sums(::SumMonoid) = OrderedSum()
function _order_sums(t::SymCall)
    # A Float32 dot can round to zero even when the wider sum is nonzero.
    # Keep the original operation where rounding could change a decision.
    f, args = t.op, t.args
    if f === dot || (f === (*) && length(args) == 2 && args[1] isa SymCall && args[1].op === adjoint)
        return SymCall(_apply, Any[f, _order_sums.(args)...])
    end
    return rebuild(_order_sums, t)
end
_restore_sums(t) = rebuild(_restore_sums, t)
_restore_sums(::OrderedSum) = SumMonoid()

_contains_sum(t) = t isa SymTerm && TI.isexpr(t) && any(_contains_sum, TI.arguments(t))
_contains_sum(::SumMonoid) = true

# Only pass a summary through operations that preserve a nonfinite result
# and cannot distinguish the two zeros, even in a derivative. For example,
# abs has the same value at both zeros but ForwardDiff uses the sign bit.
_protect_sums(t) = _order_sums(t)
_protect_sums(t::Union{Lambda,TupleTerm,NamedTupleTerm}) = rebuild(_protect_sums, t)
_protect_sums(t::IfTerm) =
    IfTerm(_order_sums(t.cond), _protect_sums(t.then_branch), _protect_sums(t.else_branch))
_protect_sums(t::Reduction) = t.monoid isa SumMonoid ?
    Reduction(t.monoid, _order_sums(t.domain), _protect_sums(t.map)) : _order_sums(t)
function _protect_sums(t::SymCall)
    f, args = t.op, t.args
    if f in (/, checked_div) && length(args) == 2
        return SymCall(f, Any[_protect_sums(args[1]), _order_sums(args[2])])
    end
    positive_power = f in (^, checked_pow) && length(args) == 2 && args[2] isa Integer && args[2] > 0
    # log1pexp is smooth at zero, so a logistic predictor can use a guarded
    # dot. Keep explicit sums ordered because log1pexp(-Inf) is finite.
    smooth = f === log1pexp && !_contains_sum(t)
    safe = positive_power || smooth || f in (+, -, *, dot, abs2, float, wide, inexact, checked_mul)
    return safe ? rebuild(_protect_sums, t) : _order_sums(t)
end

"""
    optimize_scalar(term, senv::StageEnv; workload, group_covariates)

The cheapest term equal to `term` for the given stages and workload.
"""
function optimize_scalar(
    term, senv::StageEnv; workload::Workload = Workload(), group_covariates::Bool = false,
    budget::SaturationParams = SaturationParams(timeout = 12, eclasslimit = 2000, enodelimit = 8000, timer = false),
)
    term isa SymTerm && TI.isexpr(term) || return term
    g = term_graph(_protect_sums(term))
    saturate!(g, assemble_codegen_theory(senv; workload, group_covariates), budget)
    return _restore_sums(extract_workload_optimal(analyze_egraph_stages(g, senv, workload)))
end
