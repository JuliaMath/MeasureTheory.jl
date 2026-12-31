# Probability parameters
#
# A probability `p` can be given by itself, as log-odds `logitp`, as `probitp` with `p = Φ(probitp)`, as odds
# `p / (1 - p)`, or as a decay rate `-log(p)`. `probof(d)` finds it among the parameters of `d`, and then
#
#   prob(s), coprob(s)         are `p` and `1 - p`
#   logprob(s), logcoprob(s)   are their logs
#   odds(s)                    is `p / (1 - p)`
#
# All of them have a small relative error, also if `p` is close to 0 or 1. The logs have a value for invalid parameters
# too, so that a density can be computed before it's masked.

struct FairCoin end

struct Prob{T}
    p::T
end

struct LogOdds{T}
    logitp::T
end

struct Probit{T}
    probitp::T
end

struct Odds{T}
    odds::T
end

struct DecayRate{T}
    λ::T
end

@inline function probof(d::MeasureFamily)
    par = paramsof(d)
    haskey(par, :p) && return Prob(par.p)
    haskey(par, :logitp) && return LogOdds(par.logitp)
    haskey(par, :probitp) && return Probit(par.probitp)
    return FairCoin()
end

# A Float32 can represent 1/2, so this doesn't widen anything
@inline prob(::FairCoin) = 0.5f0
@inline prob(s::Prob) = s.p
@inline prob(s::LogOdds) = logistic(s.logitp)
@inline prob(s::Probit) = Φ(s.probitp)
@inline prob(s::Odds) = s.odds / (1 + s.odds)
@inline prob(s::DecayRate) = exp(-s.λ)

@inline coprob(::FairCoin) = 0.5f0
@inline coprob(s::Prob) = one(s.p) - s.p
@inline coprob(s::LogOdds) = logistic(-s.logitp)
@inline coprob(s::Probit) = Φ(-s.probitp)
@inline coprob(s::Odds) = inv(1 + s.odds)
@inline coprob(s::DecayRate) = -expm1(-s.λ)

@inline logprob(::FairCoin) = -logtwo
@inline logprob(s::Prob) = log(_unit(s.p))
@inline logprob(s::LogOdds) = -_log1pexp(-s.logitp)
@inline logprob(s::Probit) = _probit_logp(s.probitp)
@inline logprob(s::Odds) = -log1p(inv(_nonneg(s.odds)))
@inline logprob(s::DecayRate) = -float(s.λ)

@inline logcoprob(::FairCoin) = -logtwo
@inline logcoprob(s::Prob) = log1p(-_unit(s.p))
@inline logcoprob(s::LogOdds) = -_log1pexp(s.logitp)
@inline logcoprob(s::Probit) = _probit_log1mp(s.probitp)
@inline logcoprob(s::Odds) = -log1p(_nonneg(s.odds))
@inline logcoprob(s::DecayRate) = log1mexp(-float(max(s.λ, zero(s.λ))))

@inline odds(s) = prob(s) / coprob(s)
@inline odds(s::LogOdds) = exp(s.logitp)
@inline odds(s::Odds) = s.odds

# `p` can be 0 or 1
@inline valid_prob(::FairCoin) = true
@inline valid_prob(s::Prob) = in𝕀(s.p)
@inline valid_prob(s::Union{LogOdds,Probit}) = (x = getfield(s, 1); x isa Real && !isnan(x))
@inline valid_prob(s::Union{Odds,DecayRate}) = (x = getfield(s, 1); x isa Real && x ≥ zero(x))

"""
    with_prob(Binomial, n, s)
    with_prob(NegativeBinomial, r, s)

The measure with probability `s`, in the parameterization that `s` comes from if there is one
"""
function with_prob end
