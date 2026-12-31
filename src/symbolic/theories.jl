# Equations between measures that go both ways, as rules for an e-graph. Which side is better
# depends on what the result is for. Simplifications, which are always an improvement, are in
# `simplify.jl`.

const ALGEBRA_THEORY = @theory x begin
    x + 0 --> x
    0 + x --> x
    x + 0.0 --> x
    0.0 + x --> x
    x - 0 --> x
    x - 0.0 --> x
    x * 1 --> x
    1 * x --> x
    x / 1 --> x
    -(-x) --> x
    inv(1 + exp(-x)) --> logistic(x)
    1 / (1 + exp(-x)) --> logistic(x)
    exp(x) / (1 + exp(x)) --> logistic(x)
end

const LINK_THEORY = @theory η μ s τ n begin
    Bernoulli(KwArg(:p, logistic(η))) == Bernoulli(KwArg(:logitp, η))
    Binomial(KwArg(:n, n), KwArg(:p, logistic(η))) == Binomial(KwArg(:logitp, η), KwArg(:n, n))
    Normal(KwArg(:μ, μ), KwArg(:σ, exp(s))) == Normal(KwArg(:logσ, s), KwArg(:μ, μ))
    Normal(KwArg(:σ, exp(s))) == Normal(KwArg(:logσ, s))
    Normal(KwArg(:μ, μ), KwArg(:σ, inv(sqrt(τ)))) == Normal(KwArg(:μ, μ), KwArg(:τ, τ))
    Normal(KwArg(:μ, μ), KwArg(:σ, 1 / sqrt(τ))) == Normal(KwArg(:μ, μ), KwArg(:τ, τ))
    Poisson(KwArg(:λ, exp(η))) == Poisson(KwArg(:logλ, η))
    Exponential(KwArg(:λ, exp(η))) == Exponential(KwArg(:logλ, η))
    Exponential(KwArg(:β, exp(η))) == Exponential(KwArg(:logβ, η))
end

_term(g, class) = SymbolicCodegen.representative(g, class)

# `y` for `x ~ prior; y ~ likelihood(x)`, with and without `x`
const COLLAPSE_THEORY = @theory prior k begin
    SymBind(prior, k) => _collapsed(_term(_egraph, prior), _term(_egraph, k))
end
_collapsed(_, _) = nothing
function _collapsed(prior::Dist, k::Lambda)
    pair = conjugate(prior, only(k.vars), k.body)
    return pair === nothing ? nothing : first(pair)
end

# A product of equal measures is a power
const INDEXED_PRODUCT_THEORY = @theory I k begin
    IndexedProduct(I, k) => _as_power(_term(_egraph, I), _term(_egraph, k))
end
_as_power(_, _) = nothing
_as_power(I, k::Lambda) = isdisjoint(k.vars, freevars(k.body)) ? Power(k.body, domain_length_expr(I)) : nothing

"""
    DEFAULT_THEORY_NAMES

The groups of rules that [`optimize`](@ref) can use:

- `:algebra`: arithmetic
- `:cone_weight`: scaled and weighted measures
- `:pushforward_product`: functions of random variables
- `:mass_marginal`: masses, marginals, and conditioning
- `:indexed_product`: products over an index set
- `:reference_rel`: relative densities
- `:statistical`: links and conjugate pairs
"""
const DEFAULT_THEORY_NAMES = (
    :algebra, :cone_weight, :pushforward_product, :mass_marginal, :indexed_product, :reference_rel, :statistical,
)

function assemble_egraph_theory(names = DEFAULT_THEORY_NAMES)
    rules = RewriteRule[]
    :algebra in names && append!(rules, ALGEBRA_THEORY)
    :statistical in names && append!(rules, LINK_THEORY, COLLAPSE_THEORY)
    :indexed_product in names && append!(rules, INDEXED_PRODUCT_THEORY)
    return rules
end
