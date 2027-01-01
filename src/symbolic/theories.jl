# Equations between measures that go both ways, as rules for an e-graph. Which side is better
# depends on what the result is for. Simplifications, which are always an improvement, are in
# `simplify.jl`.

const ALGEBRA_THEORY = @theory x begin
    # Even a neutral element may promote an argument to a wider number type.
    -(-x) --> x
    inv(1 + exp(-x)) --> logistic(x)
    1 / (1 + exp(-x)) --> logistic(x)
    exp(x) / (1 + exp(x)) --> logistic(x)
end

const LINK_THEORY = @theory η μ s τ n begin
    Bernoulli(KwArg(:p, logistic(η))) == Bernoulli(KwArg(:logitp, η))
    Binomial(KwArg(:n, n), KwArg(:p, logistic(η))) == Binomial(KwArg(:logitp, η), KwArg(:n, n))
    Normal(KwArg(:μ, μ), KwArg(:σ, exp(s))) == Normal(KwArg(:logσ, s), KwArg(:μ, μ))
    Normal(KwArg(:μ, μ), KwArg(:σ, inv(sqrt(τ)))) == Normal(KwArg(:μ, μ), KwArg(:τ, τ))
    Normal(KwArg(:μ, μ), KwArg(:σ, 1 / sqrt(τ))) == Normal(KwArg(:μ, μ), KwArg(:τ, τ))
    Poisson(KwArg(:λ, exp(η))) == Poisson(KwArg(:logλ, η))
    Exponential(KwArg(:λ, exp(η))) == Exponential(KwArg(:logλ, η))
    Exponential(KwArg(:β, exp(η))) == Exponential(KwArg(:logβ, η))
end

_term(g, class) = SymbolicCodegen.representative(g, class)

# A closed form can have more nodes than the bind it eliminates. Look
# for family constructors in the whole class, including those added in a
# previous round of saturation. Do not change the scalar cost analysis.
function _prior(g, class)
    t = _term(g, class)
    t isa Dist && return t
    for n in g[class.id].nodes
        v_isexpr(n) || continue
        F = get_constant(g, v_head(n))
        F isa Type{<:AbstractMeasure} || continue
        return SymbolicCodegen.construct_term(F, [g[id].data.term for id in v_children(n)])
    end
    return t
end

const POTENTIAL_THEORY = @theory f h m k y begin
    LogWeight(f, LogWeight(h, m)) => _combine_weights(_term(_egraph, f), _term(_egraph, h), _term(_egraph, m))
    LogWeight(f, m) => _offer(:posterior, _tilted(_term(_egraph, f), _prior(_egraph, m)))
    LogDensity(SymBind(m, k), y) =>
        _offer(:predictive, _predictive(_prior(_egraph, m), _term(_egraph, k), _term(_egraph, y)))
    LogDensity(m, y) => _offer(:nested_density, _nested_score(_term(_egraph, m), _term(_egraph, y)))
end

# A beta step can share the observation between the evidence and posterior.
# Answer the query in that scope. The binder theory then sees which uses
# remain, without copying a large observation into both expressions.
const LET_QUERY_THEORY = @theory m begin
    Normalize(m) => _let_query(Normalize, _term(_egraph, m))
    Mass(m) => _let_query(Mass, _term(_egraph, m))
    LogMass(m) => _let_query(LogMass, _term(_egraph, m))
end
_let_query(_, _) = nothing
function _let_query(Q, m::LetTerm)
    if Q === Normalize && any(rhs -> isempty(freevars(rhs)), m.rhss)
        # A closed binding might be an impossible observation. The
        # assumption that free parameters are valid doesn't apply to it.
        ℓ = total_mass(Logarithmic(), m.body)
        ℓ isa LogMass && return nothing
        evidence = LetTerm(m.vars, m.rhss, ℓ)
        isempty(freevars(evidence)) && _finite_if_known(evidence) || return nothing
    end
    query = Q(m.body)
    result = simplify_node(query, (:mass_marginal,))
    isequal(query, result) && return nothing
    return _canonical(LetTerm(m.vars, m.rhss, result))
end

_unary(f) = f isa Lambda && length(f.vars) == 1
_identity(f) = _unary(f) && isequal(f.body, only(f.vars))

# The binder of g can occur free in f, even when the two maps were built separately.
# Apply both to a fresh argument. The application rules reduce the result in the graph.
function _compose(f, g)
    u = variable(:u)
    return _canonical(Lambda(u, f(g(u))))
end

const PUSHFORWARD_THEORY = @theory f g m x begin
    SymPushforward(f, m) => _identity(_term(_egraph, f)) ? _term(_egraph, m) : nothing
    SymPushforward(f, DiracTerm(x)) --> DiracTerm(Apply(f, x))
    SymPushforward(f, SymPushforward(g, m)) => _compose_push(_term(_egraph, f), _term(_egraph, g), _term(_egraph, m))
end

_compose_push(f, g, m) = _unary(f) && _unary(g) && !_identity(f) && !_identity(g) ?
    SymPushforward(_compose(f, g), m) : nothing

# Projection can discard a draw, even though it preserves the output law.
function _projection_theory(names)
    return @theory f m begin
        SymPushforward(f, m) => _canonical(_push(_term(_egraph, f), _term(_egraph, m), names))
    end
end

# Laws of bind. The results are other ways to get the same measure. They can
# consume different random draws, so only use them when a trace isn't required.
const BIND_THEORY = @theory m n k h f x vs c begin
    SymBind(DiracTerm(x), k) --> Apply(k, x)
    SymBind(Scale(c, m), k) --> Scale(c, SymBind(m, k))
    SymPushforward(f, Scale(c, m)) --> Scale(c, SymPushforward(f, m))
    SymBind(m, Lambda(vs::Tuple, DiracTerm(x))) => _deterministic(_term(_egraph, m), vs, _term(_egraph, x))
    SymBind(m, k) => _offer(:unused_draw, _constant_bind(_term(_egraph, m), _term(_egraph, k)))
    Joint(m, k, :tuple) => _tuple_joint(_term(_egraph, m), _term(_egraph, k))
    SymBind(SymPushforward(f, m), k) => _bind_map(_term(_egraph, m), _term(_egraph, f), _term(_egraph, k))
    SymPushforward(f, SymBind(m, k)) => _map_bind(_term(_egraph, f), _term(_egraph, m), _term(_egraph, k))
    SymBind(SymBind(m, k), h) => _nest(_term(_egraph, m), _term(_egraph, k), _term(_egraph, h))
    SymBind(m, Lambda(vs::Tuple, SymBind(n, h))) =>
        _unnest(_term(_egraph, m), vs, _term(_egraph, n), _term(_egraph, h))
    SymBind(m, Lambda(vs::Tuple, SymBind(n, h))) =>
        _offer(:exchange, _exchange(_term(_egraph, m), vs, _term(_egraph, n), _term(_egraph, h)))
end

function _deterministic(m, vs, x)
    length(vs) == 1 || return nothing
    return isequal(x, only(vs)) ? m : _canonical(SymPushforward(Lambda(vs, x), m))
end

_constant(k) = _unary(k) && !(only(k.vars) in freevars(k.body))
function _constant_bind(m, k)
    _constant(k) || return nothing
    return _canonical(_with_mass(k.body, m))
end

function _tuple_joint(m, k)
    _unary(k) || return nothing
    _constant(k) && return Product(m, k.body)
    m isa DiracTerm || return nothing
    y = variable(:y)
    return _canonical(SymPushforward(Lambda(y, (m.atom, y)), k(m.atom)))
end

_bind_map(m, f, k) = _unary(f) && _unary(k) && !_identity(f) ? SymBind(m, _compose(k, f)) : nothing

# Moving f or h under k's binder requires a fresh name. Even sibling lambdas
# in a canonical term can have identical names.
function _map_bind(f, m, k)
    _unary(f) && _unary(k) && !_identity(f) || return nothing
    u = variable(:u)
    return _canonical(SymBind(m, Lambda(u, SymPushforward(f, substitute(k.body, only(k.vars) => u)))))
end

function _nest(m, k, h)
    # A constant continuation can make the whole bind equal to its base.
    # Reassociating that cycle would generate arbitrarily deep kernels.
    _unary(k) && _unary(h) && !_constant(k) && !_constant(h) && !(k.body isa DiracTerm) || return nothing
    u = variable(:u)
    return _canonical(SymBind(m, Lambda(u, SymBind(substitute(k.body, only(k.vars) => u), h))))
end
function _unnest(m, vs, n, h)
    length(vs) == 1 && _unary(h) && !_constant(h) || return nothing
    x = only(vs)
    x in freevars(n) && !(x in freevars(h)) || return nothing
    return _canonical(SymBind(SymBind(m, Lambda(x, n)), h))
end

# Finite measures and the standard countable and Lebesgue bases are σ-finite.
# In particular, unknown mass and an infinite scale are not proofs of σ-finiteness.
function _sigma_finite(m)
    ℓ = total_mass(Logarithmic(), m)
    return ℓ isa Real && ℓ < Inf
end
_sigma_finite(m::LebesgueTerm) = m.domain isa MeasureBase.RealValues
_sigma_finite(m::CountingTerm) = m.domain isa MeasureBase.IntegerValues

function _exchange(m, vs, n, h)
    length(vs) == 1 && _unary(h) || return nothing
    x = only(vs)
    x in freevars(n) && return nothing
    x in freevars(h) && !_constant(h) || return nothing
    _sigma_finite(m) && _sigma_finite(n) || return nothing
    y = variable(:y)
    body = substitute(h.body, only(h.vars) => y)
    return _canonical(SymBind(n, Lambda(y, SymBind(m, Lambda(x, body)))))
end

# `y` for `x ~ prior; y ~ likelihood(x)`, with and without `x`
const COLLAPSE_THEORY = @theory prior k begin
    SymBind(prior, k) => _offer(:conjugacy, _collapsed(_prior(_egraph, prior), _term(_egraph, k)))
end
_collapsed(_, _) = nothing
function _collapsed(prior::Dist, k::Lambda)
    _unary(k) || return nothing
    pair = conjugate(prior, only(k.vars), k.body)
    return pair === nothing ? nothing : first(pair)
end

# A product of equal measures is a power
const INDEXED_PRODUCT_THEORY = @theory I k begin
    IndexedProduct(I, k) => _as_power(_term(_egraph, I), _term(_egraph, k))
end
_as_power(_, _) = nothing
function _as_power(I, k::Lambda)
    isdisjoint(k.vars, freevars(k.body)) || return nothing
    dims = _product_dims(I, k)
    return dims === nothing ? nothing : Power(k.body, dims)
end

"""
    DEFAULT_THEORY_NAMES

The groups of rules that [`optimize`](@ref) can use:

- `:algebra`: arithmetic
- `:cone_weight`: scaled and weighted measures
- `:pushforward_product`: functions of random variables
- `:bind`: deterministic transitions, composition and independent draws
- `:mass_marginal`: masses, marginals, and conditioning
- `:indexed_product`: products over an index set
- `:reference_rel`: relative densities
- `:mixture`: linearity of superposition and marginal densities over finite supports
- `:integral`: transport, iterated integration, finite sums and scalar moments
- `:statistical`: links and conjugate pairs
- `:conjugacy`: conjugate pairs alone, without changing the parametrization of a density
"""
const DEFAULT_THEORY_NAMES = (
    :algebra, :cone_weight, :pushforward_product, :bind, :mass_marginal, :indexed_product, :reference_rel, :statistical,
    :mixture, :integral,
)

function assemble_egraph_theory(names = DEFAULT_THEORY_NAMES; preserve_trace = false)
    rules = RewriteRule[]
    if :algebra in names || :pushforward_product in names || :bind in names || :integral in names
        append!(rules, SymbolicCodegen.BINDER_THEORY)
    end
    :pushforward_product in names && append!(rules, PUSHFORWARD_THEORY)
    # Generative plans can compose deterministic maps and resolve lexical
    # binders. Even a link can round a draw differently, and a power can
    # use a vectorized sampler that consumes a different random stream.
    preserve_trace && return rules

    :algebra in names && append!(rules, ALGEBRA_THEORY)
    :statistical in names && append!(rules, LINK_THEORY)
    :cone_weight in names && append!(rules, POTENTIAL_THEORY)
    :mass_marginal in names && append!(rules, LET_QUERY_THEORY)
    :pushforward_product in names && append!(rules, _projection_theory(names))
    :bind in names && append!(rules, BIND_THEORY)
    :mixture in names && append!(rules, MIXTURE_THEORY)
    :integral in names && append!(rules, INTEGRAL_THEORY)
    :integral in names && :mass_marginal in names && append!(rules, MASS_INTEGRAL_THEORY)
    (:statistical in names || :conjugacy in names) && append!(rules, COLLAPSE_THEORY)
    :indexed_product in names && append!(rules, INDEXED_PRODUCT_THEORY)
    return rules
end
