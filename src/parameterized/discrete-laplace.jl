# DiscreteLaplace (two-sided geometric) distribution on Z
# P(Y = k) = ((1 - p) / (1 + p)) * p^|k - μ|, where p = exp(-1 / σ) = exp(-λ) in [0, 1).

export DiscreteLaplace

@parameterized DiscreteLaplace(σ) <: ScalarFamily

@doc """
    DiscreteLaplace()
    DiscreteLaplace(σ)
    DiscreteLaplace(μ::Integer, σ::Real)
    DiscreteLaplace(; kwargs...)

Discrete Laplace (two-sided geometric) distribution on `ℤ` with integer center
`μ ∈ ℤ` (default `0`) and decay parameterizations:

- `σ ≥ 0`: scale (`p = exp(-1 / σ)`, degenerating to `Dirac(μ)` at `σ = 0`)
- `λ > 0`: decay rate (`p = exp(-λ)`)
- `p ∈ [0, 1)`: tail ratio with PMF `((1 - p) / (1 + p)) * p^|k - μ|`
- `logitp`: log-odds of the tail ratio

Keyword aliases: `location` / `mu` → `μ`, `scale` / `sigma` → `σ`, `rate` → `λ`.
""" DiscreteLaplace

@kwstruct DiscreteLaplace()
@kwstruct DiscreteLaplace(σ)
@kwstruct DiscreteLaplace(λ)
@kwstruct DiscreteLaplace(p)
@kwstruct DiscreteLaplace(logitp)
@kwstruct DiscreteLaplace(μ, σ)
@kwstruct DiscreteLaplace(μ, λ)
@kwstruct DiscreteLaplace(μ, p)
@kwstruct DiscreteLaplace(μ, logitp)

function DiscreteLaplace(μ::Integer, σ::Real)
    μ isa Bool &&
        throw(ArgumentError("DiscreteLaplace location μ must be an integer, not Bool"))
    return DiscreteLaplace((μ = μ, σ = σ))
end

@kwalias DiscreteLaplace [
    location => μ
    mu       => μ
    scale    => σ
    sigma    => σ
    rate     => λ
]

MeasureBase.massof(::DiscreteLaplace) = static(1.0)
MeasureBase.basemeasure(::DiscreteLaplace) = CountingBase()

const RateDiscreteLaplace = Union{(DiscreteLaplace{N} for N in ((), (:σ,), (:λ,), (:μ, :σ), (:μ, :λ)))...}
@inline probof(d::RateDiscreteLaplace) = DecayRate(ratevalue(scaleof(d)))

# `locationof` is `false` if there's no `μ`
@inline _center(d::DiscreteLaplace) = _to_int(_finite_count(locationof(d)))
@inline valid_params(d::DiscreteLaplace) =
    _is_int(locationof(d) + 0) && (s = probof(d); valid_prob(s) && coprob(s) > 0)

@inline MeasureBase.insupportof(d::DiscreteLaplace, x) = valid_params(d) && _is_int(x)
MeasureBase.testvalue(::Type{T}, d::DiscreteLaplace) where {T} = _center(d)

@inline function MeasureBase.logdensity_def(d::DiscreteLaplace, x)
    s = probof(d)
    ℓ = logcoprob(s) - log1p(prob(s)) + _mul_logp(_absdiff(_finite_count(x), _center(d)), logprob(s))
    return convert(_numtype(d, x), ℓ)
end

# The difference of two geometric variates
function MeasureBase.rand_impl(ctx::GenContext, d::DiscreteLaplace)
    _check_params(d)
    γ = -logprob(probof(d))
    return _center(d) + _rand_geometric(get_rng(ctx), γ) - _rand_geometric(get_rng(ctx), γ)
end

Statistics.mean(d::DiscreteLaplace) = _to_numtype(d, locationof(d))
Statistics.var(d::DiscreteLaplace) = (s = probof(d); _to_numtype(d, 2 * odds(s) / coprob(s)))
Statistics.std(d::DiscreteLaplace) = sqrt(var(d))

# The tail that starts at a distance of `j ≥ 0` from the center has the probability `p^j / (1 + p)`
support_ends(::DiscreteLaplace) = (-Inf, Inf)
cdfrule(::DiscreteLaplace) = IntegerTails()
@inline logtails(d::DiscreteLaplace, k) = _dlap_tails(d, k, identity, log1mexp)
@inline tails(d::DiscreteLaplace, k) = _dlap_tails(d, k, exp, ℓ -> -expm1(ℓ))
@inline function _dlap_tails(d, k, tail::F, cotail::G) where {F,G}
    s = probof(d)
    distance = float(_absdiff(k, _center(d)))
    if k < _center(d)
        lF = _mul_logp(distance, logprob(s)) - log1p(prob(s))
        return (tail(lF), cotail(lF))
    else
        lS = _mul_logp(distance + 1, logprob(s)) - log1p(prob(s))
        return (cotail(lS), tail(lS))
    end
end
@inline function quantile_guess(d::DiscreteLaplace, level)
    s, l = probof(d), level_logit(level)
    distance = (_log1pexp(abs(l)) - _primal_val(log1p(prob(s)))) / -_primal_val(logprob(s))
    return _center(d) + (l < 0 ? -max(distance, 0) : max(distance - 1, 0))
end
