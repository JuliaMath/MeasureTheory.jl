# Bernoulli distribution

export Bernoulli
import Base

@parameterized Bernoulli(p) <: ScalarFamily

@doc """
    Bernoulli()
    Bernoulli(p)
    Bernoulli(; kwargs...)

Bernoulli distribution on `{false, true}` (and `{0, 1}` for density evaluation)
with parameterizations:

- `Bernoulli()`: fair coin (`p = 0.5`)
- `Bernoulli(p)` / `Bernoulli(p = p)`: success probability `p ∈ [0, 1]`
- `Bernoulli(logitp = logitp)`: log-odds `logitp = log(p / (1 - p)) ∈ ℝ`
""" Bernoulli

@kwstruct Bernoulli()

@kwstruct Bernoulli(p)

@kwstruct Bernoulli(logitp)

@kwstruct Bernoulli(probitp)

MeasureBase.massof(::Bernoulli) = static(1.0)
MeasureBase.basemeasure(::Bernoulli) = CountingBase()

MeasureBase.testvalue(::Type{T}, ::Bernoulli) where {T} = true
MeasureBase.testvalue(::Type{T}, d::Bernoulli{(:p,)}) where {T} = !(d.p == 0)
MeasureBase.testvalue(::Type{T}, d::Bernoulli{(:logitp,)}) where {T} = !(d.logitp == -Inf)
MeasureBase.testvalue(::Type{T}, d::Bernoulli{(:probitp,)}) where {T} = !(d.probitp == -Inf)

MeasureBase.insupportof(::Bernoulli, x) = x isa Real && (x == true || x == false)

valid_params(d::Bernoulli) = valid_prob(probof(d))

@inline function MeasureBase.logdensity_def(d::Bernoulli, y)
    s = probof(d)
    ℓ = isone(y) ? logprob(s) : logcoprob(s)
    return convert(_numtype(d, y), ℓ)
end

function MeasureBase.rand_impl(ctx::GenContext, d::Bernoulli)
    _check_params(d)
    return rand(ctx) < prob(probof(d))
end

Statistics.mean(d::Bernoulli) = _to_numtype(d, prob(probof(d)))
Statistics.var(d::Bernoulli) = (s = probof(d); _to_numtype(d, prob(s) * coprob(s)))
Statistics.std(d::Bernoulli) = sqrt(var(d))

support_ends(::Bernoulli) = (0, 1)
cdfrule(::Bernoulli) = IntegerTails()
@inline tails(d::Bernoulli, _) = (s = probof(d); (coprob(s), prob(s)))
@inline logtails(d::Bernoulli, _) = (s = probof(d); (logcoprob(s), logprob(s)))
@inline quantile_guess(::Bernoulli, l) = false
