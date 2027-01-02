# The rewrites as rules for an e-graph, where a sum and the ways to compute it from summaries
# exist side by side until the stages and the workload decide between them.

using Metatheory: @theory, EGraphs, RewriteRule, SaturationParams, saturate!

# A dynamic rule may match but decline to propose a term. Count only
# actual proposals, including rediscoveries in later iterations. Scope
# the counters to the saturation so concurrent compilations stay separate.
const _OFFERS = ScopedValue{Union{Nothing,Dict{Symbol,Int}}}(nothing)
# An input can come from opening a canonicalized lambda. A rewrite of a
# sibling never sees that input, but must still avoid binding its name
# because stage analysis classifies identifiers across the whole graph.
const _GRAPH_INPUTS = ScopedValue(Set{Variable}())
function _offer(name, term)
    counts = _OFFERS[]
    if counts !== nothing && term !== nothing
        counts[name] = get(counts, name, 0) + 1
    end
    return term
end

function _saturate!(d, phase, g, rules, budget)
    inputs = freevars(g[g.root].data.term)
    counts = d === nothing ? nothing : Dict{Symbol,Int}()
    report = with(_GRAPH_INPUTS => inputs, _OFFERS => counts) do
        saturate!(g, rules, budget)
    end
    d === nothing && return report
    push!(d.saturation, SaturationInfo(phase, report.reason, report.iterations, length(g.classes),
                                      length(g.memo), sort!(collect(counts); by = first)))
    return report
end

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
function EGraphs.join(a::SmallestTerm, b::SmallestTerm)
    # At equal size prefer arithmetic exposed by narrowing a let's scope.
    # This lets the rules for sums see the factors in the next iteration.
    a.size == b.size && a.term isa LetTerm && b.term isa SymCall && return b
    return b.size < a.size ? b : a
end

"An e-graph for rules that use [`representative`](@ref)"
term_graph(t::SymTerm) = EGraph{SymTerm,SmallestTerm}(alphacanonicalize(t))
"Return a smallest term of the equivalence class, as tracked by [`SmallestTerm`](@ref)."
representative(g::EGraph{SymTerm,SmallestTerm}, class) = g[class.id].data.term

# Equal up to the names of bound variables must mean equal in the e-graph
_canonical(::Nothing) = nothing
_canonical(t) = _canonicalize(t, _GRAPH_INPUTS[])

_terms(g, classes) = Any[representative(g, c) for c in classes]

# Work from the body out. Eliminating an alias or a dead binding can change how
# many times an earlier variable occurs. When lifting a let out of a right-hand
# side, rename its private variables before extending their scope.
function _shrink_let(vars, body, rhss)
    for (v, rhs) in Iterators.reverse(zip(vars, rhss))
        if rhs isa LetTerm
            bindings, value = _open_let(rhs)
            body = _prepend(bindings, _let_binding(v, value, body))
        else
            body = _let_binding(v, rhs, body)
        end
    end
    return _canonical(body)
end
function _let_binding(v, rhs, body)
    _share(rhs, v, _uses(body), body) || return substitute(body, v => rhs)
    if rhs isa Union{TupleTerm,NamedTupleTerm} && _only_projections(body, v, rhs)
        # Give computed fields their own bindings. Projecting a record at
        # several sites then copies only references, even to a shared field.
        bindings = Pair{Variable,Any}[]
        record = rebuild(rhs) do field
            _compound(field) || return field
            y = variable(:field)
            push!(bindings, y => field)
            return y
        end
        result = substitute(body, v => record)
        return isempty(bindings) ? result : _prepend(bindings, result)
    end
    return _prepend(Pair{Variable,Any}[v => rhs], body)
end

# Keep whole-record uses shared, since repeated pairing would otherwise
# double the size at every step.
function _only_projections(t, v, rhs)
    t isa Variable && return t != v
    if t isa GetField && t.obj == v
        return rhs isa NamedTupleTerm && t.field in rhs.names
    elseif t isa GetIndex && t.arr == v && length(t.indices) == 1
        k = only(t.indices)
        return rhs isa TupleTerm && k isa Int && checkbounds(Bool, rhs.elems, k)
    end
    return !_compound(t) || all(a -> _only_projections(a, v, rhs), TI.arguments(t))
end

_prepend(bindings, body) = LetTerm(bindings, body)
function _prepend(bindings, body::LetTerm)
    append!(bindings, (v => rhs for (v, rhs) in zip(body.vars, body.rhss)))
    return LetTerm(bindings, body.body)
end

# Shared by the two optimizers. Match the lambda even when another function in its
# e-class would be cheaper. A segment matches any arity, including zero.
const BINDER_THEORY = @theory vars body args obj field begin
    # Reducing a nested binder can change the canonical names of its parents.
    Lambda(vars::Tuple, body) => _canonical(Lambda(vars, representative(_egraph, body)))
    Apply(Lambda(vars::Tuple, body), args...) =>
        _canonical(_instantiate(vars, representative(_egraph, body), _terms(_egraph, args)))
    LetTerm(vars::Tuple, body, args...) =>
        _shrink_let(vars, representative(_egraph, body), _terms(_egraph, args))
    GetField(obj, field::Symbol) => _field_projection(representative(_egraph, obj), field)
    GetIndex(obj, field::Integer) => _index_projection(representative(_egraph, obj), field)
end

# Density expansion needs to see which measure a kernel returns, before
# the larger graph that chooses summaries can be built.
function reduce_binders(t::SymTerm)
    g = term_graph(t)
    _saturate!(nothing, :scalar, g, BINDER_THEORY, SaturationParams(timeout = 12, timer = false))
    return EGraphs.extract!(g, EGraphs.astsize)
end

_index_projection(_, _) = nothing
_index_projection(obj::TupleTerm, i) = _projection(obj.elems, i)

# A table is indexed by position, not by the elements of its domain. Don't
# undo a prepared reduction or skip arbitrary computations at other positions.
function _index_projection(t::Tabulate, k)
    length(t.domains) == 1 && t.map isa Lambda && length(t.map.vars) == 1 || return nothing
    D, f = only(t.domains), t.map
    D isa Union{UnitRange{Int},Base.OneTo{Int}} && k isa Int && checkbounds(Bool, D, k) || return nothing
    body, i = f.body, only(f.vars)
    _uniform_arithmetic(body) && return f(D[k])
    if body isa GetIndex && body.arr isa Variable && body.arr != i && body.indices == [i]
        return SymCall(_table_element, Any[body.arr, D, k])
    end
    return nothing
end

# For this arithmetic the integer index can change a value but never the
# operand shapes. A shape error will still be raised at the selected index.
_uniform_arithmetic(t) = !_compound(t)
_uniform_arithmetic(t::SymCall) = t.op in (+, -, *, abs, abs2) && all(_uniform_arithmetic, t.args)

# An in-bounds k doesn't imply all the reads in the original table were
# valid. Dense bits arrays have no unassigned elements or custom indexing.
@inline function _table_element(v, D, k)
    if v isa Vector && isbitstype(eltype(v)) && checkbounds(Bool, v, D)
        return v[D[k]]
    end
    return tabulate(i -> v[i], D)[k]
end

# Restrict the scope of a shared computation to the one operand that uses it.
# In particular, let u = x[i]; θ * (u + u) end has a data-only second factor.
# Don't duplicate the bindings or move them behind a guard or another loop.
function _narrow_let(vars, body, rhss)
    body isa SymCall && body.op in (+, -, *, /) || return nothing
    uses = findall(a -> !isdisjoint(vars, freevars(a)), body.args)
    length(uses) == 1 || return nothing
    k = only(uses)
    all(_discardable, @view body.args[1:k-1]) || return nothing
    args = copy(body.args)
    args[k] = LetTerm(Variable[vars...], rhss, args[k])
    return _canonical(SymCall(body.op, args))
end

"""
    make_reduction_theory(senv::StageEnv; workload, group_covariates) -> Vector{RewriteRule}

Rules that add the summaries of [`separate_sum`](@ref), [`square_sum`](@ref) and
[`grouped_sum`](@ref) next to each sum over data.
"""
function make_reduction_theory(senv::StageEnv; workload::Workload = Workload(), group_covariates::Bool = false)
    isdata(v) = stageof(senv, v) <= STAGE_CONDITION
    # `rewrite(domain, i, body)` for a sum over a known domain that isn't itself a summary
    function apply(name, rewrite, g, D, vars, b)
        length(vars) == 1 || return nothing
        domain, i, body = representative(g, D), only(vars), representative(g, b)
        all(isdata, ordered_freevars(domain)) || return nothing
        all(v -> v == i || isdata(v), ordered_freevars(body)) && return nothing
        return _offer(name, _canonical(rewrite(domain, i, body)))
    end
    separated(D, i, body) = separate_sum(D, i, body, isdata)
    partitioned(D, i, body) = partition_sum(D, i, body, isdata)
    squares(store) = (D, i, body) -> square_sum(D, i, body, isdata; store_factorization = store)
    grouped(D, i, body) = grouped_sum(D, i, body, isdata; any_key = group_covariates)
    rules = @theory m D vars b args begin
        LetTerm(vars::Tuple, b, args...) => _narrow_let(vars, representative(_egraph, b), _terms(_egraph, args))
        Reduction(m::SumMonoid, D, Lambda(vars::Tuple, b)) => apply(:separate, separated, _egraph, D, vars, b)
        Reduction(m::SumMonoid, D, Lambda(vars::Tuple, b)) => apply(:partition, partitioned, _egraph, D, vars, b)
        Reduction(m::SumMonoid, D, Lambda(vars::Tuple, b)) => apply(:squares, squares(false), _egraph, D, vars, b)
        Reduction(m::SumMonoid, D, Lambda(vars::Tuple, b)) => apply(:grouped, grouped, _egraph, D, vars, b)
    end
    workload.prefer_qr && append!(rules, @theory m D vars b begin
        Reduction(m::SumMonoid, D, Lambda(vars::Tuple, b)) => apply(:qr, squares(true), _egraph, D, vars, b)
    end)
    return rules
end

"All rules used by [`compile_staged`](@ref)"
assemble_codegen_theory(senv::StageEnv; kwargs...) =
    RewriteRule[BINDER_THEORY; LINEAR_OP_THEORY; make_reduction_theory(senv; kwargs...)]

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
# A bound value can be used anywhere, including a comparison. The result of
# the body, on the other hand, is in the same numeric context as the let.
_protect_sums(t::LetTerm) = LetTerm(t.vars, map(_order_sums, t.rhss), _protect_sums(t.body))
_protect_sums(t::Apply) = t.fn isa Lambda ?
    Apply(_protect_sums(t.fn), map(_order_sums, t.args)) : _order_sums(t)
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
    diagnostics = nothing,
)
    term isa SymTerm && TI.isexpr(term) || return term
    g = term_graph(_protect_sums(term))
    _saturate!(diagnostics, :scalar, g, assemble_codegen_theory(senv; workload, group_covariates), budget)
    return _restore_sums(_extract(diagnostics, analyze_egraph_stages(g, senv, workload)))
end
