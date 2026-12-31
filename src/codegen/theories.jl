# The rewrites as rules for an e-graph, where a sum and the ways to compute it from summaries
# exist side by side until the stages and the workload decide between them.

using Metatheory: @theory, EGraphs, RewriteRule, SaturationParams, saturate!

"Identities that hold for all numbers, including infinities and NaN"
const SCALAR_ALGEBRA_THEORY = @theory x begin
    x + 0 --> x
    0 + x --> x
    x + 0.0 --> x
    0.0 + x --> x
    x - 0 --> x
    x - 0.0 --> x
    x * 1 --> x
    1 * x --> x
    x * 1.0 --> x
    1.0 * x --> x
    x / 1 --> x
    x / 1.0 --> x
    -(-x) --> x
end

"`dot` and elements of `X * β` as sums. See [`desugar`](@ref)."
const LINEAR_OP_THEORY = @theory u v a i begin
    dot(u, v) => _canonical(desugar(dot(representative(_egraph, u), representative(_egraph, v))))
    adjoint(u) * v => _canonical(desugar(representative(_egraph, u)' * representative(_egraph, v)))
    GetIndex(a, i) => _canonical(desugar(GetIndex(representative(_egraph, a), Any[representative(_egraph, i)])))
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
    RewriteRule[SCALAR_ALGEBRA_THEORY; LINEAR_OP_THEORY; make_reduction_theory(senv; kwargs...)]

"""
    optimize_scalar(term, senv::StageEnv; workload, group_covariates)

The cheapest term equal to `term` for the given stages and workload.
"""
function optimize_scalar(
    term, senv::StageEnv; workload::Workload = Workload(), group_covariates::Bool = false,
    budget::SaturationParams = SaturationParams(timeout = 12, eclasslimit = 2000, enodelimit = 8000, timer = false),
)
    term isa SymTerm && TI.isexpr(term) || return term
    g = term_graph(term)
    saturate!(g, assemble_codegen_theory(senv; workload, group_covariates), budget)
    return extract_workload_optimal(analyze_egraph_stages(g, senv, workload))
end
