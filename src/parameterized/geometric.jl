# Geometric distribution on {0, 1, 2, ...}
# Conventions: `p` is the counted-event probability (matching `NegativeBinomial(1, p)`),
# so P(Y = y) = p^y * (1 - p) and E[Y] = μ = p / (1 - p) increases with `p`, `logitp`, `probitp`, `μ`, `logμ`.

export Geometric

@parameterized Geometric(p) <: ScalarFamily

@doc """
    Geometric()
    Geometric(p)
    Geometric(; kwargs...)

Geometric count distribution on `{0, 1, 2, ...}` with PMF `(1 - p) * p^y`
(matching `NegativeBinomial(1, p)` with counted-event probability `p ∈ [0, 1)`
and mean `μ = p / (1 - p)`), supporting `()`, `(p,)`, `(logitp,)`, `(probitp,)`,
`(μ,)`, and `(logμ,)`.
Keyword aliases: `mean` / `mu` → `μ`, `logmean` / `logmu` → `logμ`.
""" Geometric

@kwstruct Geometric()
@kwstruct Geometric(p)
@kwstruct Geometric(logitp)
@kwstruct Geometric(probitp)
@kwstruct Geometric(μ)
@kwstruct Geometric(logμ)

@kwalias Geometric [
    mean    => μ
    mu      => μ
    logmean => logμ
    logmu   => logμ
]

MeasureBase.massof(::Geometric) = static(1.0)
@inline MeasureBase.basemeasure(d::Geometric) = weightedmeasure(logcoprob(probof(d)), CountingBase())
MeasureBase.testvalue(::Type{T}, ::Geometric) where {T} = 0

@inline probof(d::Geometric{(:μ,)}) = Odds(d.μ)
@inline probof(d::Geometric{(:logμ,)}) = LogOdds(d.logμ)
valid_params(d::Geometric) = (s = probof(d); valid_prob(s) && coprob(s) > 0)

@inline MeasureBase.insupportof(d::Geometric, x) = valid_params(d) && _is_int(x) && x ≥ 0

@inline function MeasureBase.logdensity_def(d::Geometric, y)
    return convert(_numtype(d, y), _mul_logp(_nonneg(y), logprob(probof(d))))
end

MeasureBase.rand_impl(ctx::GenContext, d::Geometric) = rand_impl(ctx, GeometricSampler(d))

# Most of the time goes into a logarithm that's the same for all draws
struct GeometricSampler{T}
    γ::T
    GeometricSampler(d::Geometric) = (_check_params(d); γ = -logprob(probof(d)); new{typeof(γ)}(γ))
end
sampler(d::Geometric, n) = GeometricSampler(d)
MeasureBase.rand_impl(ctx::GenContext, s::GeometricSampler) = _rand_geometric(get_rng(ctx), s.γ)

Statistics.mean(d::Geometric) = _to_numtype(d, odds(probof(d)))
Statistics.var(d::Geometric) = (m = mean(d); m * (1 + m))
Statistics.std(d::Geometric) = sqrt(var(d))

support_ends(::Geometric) = (0, Inf)
cdfrule(::Geometric) = IntegerTails()
@inline tails(d::Geometric, k) = (_lower(d, k), _upper(d, k))
@inline logtails(d::Geometric, k) = (_loglower(d, k), _logupper(d, k))
@inline _lower(d::Geometric, k) = -expm1(_logupper(d, k))
@inline _upper(d::Geometric, k) = exp(_logupper(d, k))
@inline _loglower(d::Geometric, k) = log1mexp(_logupper(d, k))
@inline _logupper(d::Geometric, k) = (float(k) + 1) * logprob(probof(d))
@inline quantile_guess(d::Geometric, l) = level_logupper(l) / _primal_val(logprob(probof(d))) - 1
