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
    line, w = _affine_mean(get(likelihood, :μ, 0.0), x), _variance(likelihood)
    (line === nothing || x in freevars(w)) && return nothing
    a, b = line
    total = _call(+, _call(*, a^2, v), w)
    total isa Real && !(0 < total < Inf) && return nothing
    marginal = _dist(Normal; μ = _call(+, _call(*, a, m), b), σ = sqrt(total))
    posterior(y) = _dist(
        Normal; μ = fold_scalar_constants((m * w + _call(-, y, b) * _call(*, a, v)) / total),
        σ = sqrt(_call(/, _call(*, v, w), total)),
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

# Recognize a*x + b after a map is composed with a Gaussian kernel. Only
# accept a fixed slope and a shift independent of x, including nested shifts.
_affine_mean(μ, x) = μ == x ? (1, 0) : nothing
function _affine_mean(μ::SymCall, x)
    length(μ.args) == 2 || return nothing
    u, v = μ.args
    if μ.op === (*)
        a = u == x ? v : v == x ? u : nothing
        a isa Real && 0 < float(a)^2 < Inf || return nothing
        return float(a), 0
    end
    μ.op === (+) || return nothing
    part, offset = x in freevars(u) ? (u, v) : (v, u)
    x in freevars(offset) && return nothing
    line = _affine_mean(part, x)
    line === nothing && return nothing
    a, b = line
    return a, _is(b, 0) ? offset : _call(+, _call(float, b), offset)
end
