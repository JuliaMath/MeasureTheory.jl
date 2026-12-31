# Pairs of a prior and a likelihood for which the marginal and the posterior are known.

"""
    conjugate(prior::Dist, x::Variable, likelihood::Dist) -> Union{Nothing,Tuple}

For `x ~ prior; y ~ likelihood`, the distribution of `y`, and the function that takes `y` to the
distribution of `x` given `y`. Returns `nothing` if these aren't known. Given a `y` that can't
occur, the parameters of that distribution need not be valid.
"""
conjugate(_, _, _) = nothing
conjugate(prior::Dist, x::Variable, likelihood::Dist) = are_valid(prior) && are_valid(likelihood) ?
    conjugate(prior.ctor, likelihood.ctor, parameters(prior), parameters(likelihood), x) : nothing
conjugate(_, _, ::NamedTuple, ::NamedTuple, _) = nothing

function conjugate(::Type{Beta}, ::Type{Binomial}, prior::NamedTuple{(:α, :β)}, likelihood::NamedTuple{(:n, :p)}, x)
    (; α, β), (; n, p) = prior, likelihood
    p == x && !(x in freevars(n)) || return nothing
    return _dist(BetaBinomial; n, α, β), k -> _dist(Beta; α = α + k, β = β + n - k)
end

function conjugate(::Type{Normal}, ::Type{Normal}, prior::NamedTuple, likelihood::NamedTuple, x)
    m, v = get(prior, :μ, 0.0), _variance(prior)
    shift, w = _shift(get(likelihood, :μ, 0.0), x), _variance(likelihood)
    (shift === nothing || x in freevars(w)) && return nothing
    total = _call(+, v, w)
    marginal = _dist(Normal; μ = _call(+, m, shift), σ = sqrt(total))
    posterior(y) = _dist(
        Normal; μ = fold_scalar_constants((m * w + _call(-, y, shift) * v) / total), σ = sqrt(_call(/, _call(*, v, w), total)),
    )
    return marginal, posterior
end

_dist(family; parameters...) = Dist(family, KwArg[KwArg(k, v) for (k, v) in parameters])

_variance(p::NamedTuple) = _variance_of(Base.structdiff(p, NamedTuple{(:μ,)}))
_variance_of(::@NamedTuple{}) = 1.0
_variance_of(p::NamedTuple{(:σ,)}) = p.σ^2
_variance_of(p::NamedTuple{(:λ,)}) = inv(p.λ^2)
_variance_of(p::NamedTuple{(:σ²,)}) = p.σ²
_variance_of(p::NamedTuple{(:τ,)}) = inv(p.τ)
_variance_of(p::NamedTuple{(:logσ,)}) = exp(2 * p.logσ)

# `c` such that `μ` is `x + c`, where `c` does not depend on `x`
_shift(μ, x) = μ == x ? 0 : nothing
_shift(μ::SymCall, x) = μ.op === (+) && length(μ.args) == 2 ? _other(μ.args..., x) : nothing
_other(a, b, x) = a == x && !(x in freevars(b)) ? b : b == x && !(x in freevars(a)) ? a : nothing
