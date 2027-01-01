# Rewriting measures for a purpose: `simplify`, `samplingplan` and `densityplan`.

"What a rewritten measure is for. The cost of a term depends on it, see [`term_cost`](@ref)."
abstract type AbstractObjective end
"Get the simplest form of a measure"
struct SimplicityObjective <: AbstractObjective end
"Sample the result without the steps that lead to it"
struct CollapsedSamplingObjective <: AbstractObjective end
"Sample each step of a model, as it is written"
struct GenerativeTraceObjective <: AbstractObjective end
"Evaluate the log-density of a measure"
struct DensityObjective <: AbstractObjective end

"""
    term_cost(objective, op, arguments) -> Float64

The cost of a term with operation `op` and the given total cost of its arguments.
"""
term_cost(::AbstractObjective, op, arguments) = _own_cost(op) + arguments

_own_cost(_) = 1.0
_own_cost(::Type{KwArg}) = 0.0
_own_cost(::Type{TupleTerm}) = 0.5
# Links are for the parameters of a family, which are more accurate
_own_cost(::Union{typeof(exp),typeof(log),typeof(logistic)}) = 12.0
_own_cost(::Union{typeof(inv),typeof(/)}) = 4.0
_own_cost(::typeof(sqrt)) = 3.0
_own_cost(::Type{Power}) = 2.0
_own_cost(::Type{IndexedProduct}) = 15.0
# Eliminating a latent draw or an integral can involve several factors
# shared by the mean, covariance and evidence. Extraction sees a tree,
# so it counts those factors several times before staging shares them.
const INTEGRAL_COST = 256.0
_own_cost(::Type{Integral}) = INTEGRAL_COST
_own_cost(::Union{Type{SymBind},Type{Joint},Type{Marginal},Type{Disintegrate},Type{Conditioned}}) = 2INTEGRAL_COST

function _cost_function(g, objective)
    return function (n, op, costs)
        v_isexpr(n) || return 1.0
        cost = term_cost(objective, op, sum(costs; init = 0.0))
        # A functional weight still has an integral to do. Prefer a known
        # normalizer and posterior even when their formulas are longer.
        # Keep this below the cost of a joint. A weighted projection may
        # already have a usable density even if the mass is unknown.
        if op === LogWeight && is_function(g[first(v_children(n))].data.term)
            cost += INTEGRAL_COST
        elseif op in (Mass, LogMass) && g[first(v_children(n))].data.term isa Union{Weight,LetTerm}
            # A shared observation can hide the work of a mass query.
            # Prefer the formula even if it contains an exponential.
            cost += INTEGRAL_COST / 2
        elseif op === LogDensity && g[first(v_children(n))].data.term isa Superpose
            # Prefer a sum of component scores once a common reference is known.
            cost += INTEGRAL_COST
        end
        return cost
    end
end

"""
    optimize(term; theories = DEFAULT_THEORY_NAMES, objective = SimplicityObjective(), budget)

The best term for `objective` among those that `theories` show to be equal to `term`. The result
is the same measure. Its density may differ on a set of measure zero, and in rounding.
"""
function optimize(
    term; theories = DEFAULT_THEORY_NAMES, objective::AbstractObjective = SimplicityObjective(),
    budget::SaturationParams = SaturationParams(timeout = 8, eclasslimit = 1500, enodelimit = 6000, timer = false),
    diagnostics = nothing,
)
    is_tracing() && return untraced(() -> optimize(term; theories, objective, budget, diagnostics))
    t = _simplify_fully(tosym(term), theories)
    t isa SymTerm && TI.isexpr(t) || return t
    g = term_graph(t)
    # Equal measures need not generate the same trace. A cost preference alone cannot
    # preserve draw order, especially when a bind is equal to its own base.
    preserve_trace = objective isa GenerativeTraceObjective
    SymbolicCodegen._saturate!(diagnostics, :measure, g, assemble_egraph_theory(theories; preserve_trace), budget)
    best = extract!(g, _cost_function(g, objective))
    # Simplification collapses the steps that this objective is meant to keep
    return objective isa GenerativeTraceObjective ? best : _simplify_fully(best, theories)
end

# Simplifying one part can make a rule apply to another
function _simplify_fully(t, theories)
    for _ in 1:4
        simpler = fold_scalar_constants(_simplify_tree(t, theories))
        isequal(simpler, t) && break
        t = simpler
    end
    return t
end

"""
    simplify(term; theories = DEFAULT_THEORY_NAMES)

The simplest form of a measure, a function, or a question such as [`Mass`](@ref). See [`optimize`](@ref).
Variables are assumed to be valid parameters and observations. In particular, simplifying a
normalized conditional measure assumes the evidence is finite and positive. Check this before
using a symbolic posterior for a new observation.
"""
simplify(term; theories = DEFAULT_THEORY_NAMES) = optimize(term; theories, objective = SimplicityObjective())

"""
    samplingplan(term; collapse = true, theories = DEFAULT_THEORY_NAMES)

The form of a measure that is best for sampling. With `collapse = false`, the steps of the model are
kept, even if the distribution of the result is known.
"""
samplingplan(term; collapse::Bool = true, theories = DEFAULT_THEORY_NAMES) =
    optimize(term; theories, objective = collapse ? CollapsedSamplingObjective() : GenerativeTraceObjective())

"""
    densityplan(term; theories = DEFAULT_THEORY_NAMES)

The form of a measure that is best for densities, such as `Bernoulli(logitp = η)` for
`Bernoulli(p = logistic(η))`.
"""
densityplan(term; theories = DEFAULT_THEORY_NAMES) = optimize(term; theories, objective = DensityObjective())
