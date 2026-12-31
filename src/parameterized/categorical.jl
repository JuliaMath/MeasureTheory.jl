# Categorical distribution

export Categorical

@parameterized Categorical(p) <: ScalarFamily

@doc """
    Categorical(p::AbstractVector)
    Categorical(logp = logp)
    Categorical(k::Integer)
    Categorical(sticks::StickSequence)

Categorical distribution over integer indices `1:K` (or `{1, 2, ...}` for a
[`StickSequence`](@ref), returning [`StickBreakingDiscrete`](@ref)):

- `Categorical(p)` / `Categorical(p = p)`: non-negative weight vector `p`
  (normalized automatically)
- `Categorical(logp = logp)`: unnormalized log-probabilities / logits `logp`
- `Categorical(k)`: discrete uniform distribution over `1:k`
- `Categorical(sticks::StickSequence)`: nonparametric discrete distribution
  backed by stick-breaking weights

The weights are added up once, when the measure is made. So if you change a vector of weights, make a new measure.
""" Categorical

@kwstruct Categorical(p)
@kwstruct Categorical(logp)

function Categorical(k::Integer)
    (!(k isa Bool) && k >= 1) ||
        throw(ArgumentError("Categorical requires an integer category count >= 1, got $k"))
    return Categorical((p = Fill(inv(float(k)), Int(k)),))
end

MeasureBase.massof(::Categorical) = static(1.0)
MeasureBase.basemeasure(::Categorical) = CountingBase()

Categorical(par::NamedTuple{(:p,),<:Tuple{AbstractVector}}) = _from_params(Categorical, (p = with_total(par.p),))
Categorical(par::NamedTuple{(:logp,),<:Tuple{AbstractVector}}) =
    _from_params(Categorical, (logp = with_logtotal(par.logp),))

valid_params(d::Categorical) = valid_weights(d)
MeasureBase.testvalue(::Type{T}, d::Categorical) where {T} = (w = _weights(d); isempty(w) ? 1 : argmax(parent(w)))

@inline MeasureBase.insupportof(d::Categorical, x) = _is_category(d, x) && valid_params(d)
@inline _is_category(d, x) = _is_int(x) && 1 ≤ x ≤ _category_count(d)

@inline function MeasureBase.logdensity_def(d::Categorical, x)
    T = _numtype(d, x)
    _is_category(d, x) && valid_params(d) || return T(-Inf)
    return convert(T, @inbounds _category_logprob(d, _weights(d)[trunc(Int, x)], _totals(d)))
end

function MeasureBase.rand_impl(ctx::GenContext, d::Categorical)
    _check_params(d)
    return _rand_category(get_rng(ctx), d)
end
# The table only pays off for several draws
sampler(d::Categorical, n) = n < 10 ? d : (_check_params(d); CategorySampler(d))

###############################################################################
# Tails are sums, and quantiles add up the same weights in the same order until they reach the level

cdfrule(::Categorical) = IntegerTails()

function support_ends(d::Categorical)
    _check_params(d)
    ispossible(i) = _relative_weight(d, i) > 0
    ks = 1:_category_count(d)
    return (findfirst(ispossible, ks)::Int, findlast(ispossible, ks)::Int)
end

@inline tails(d::Categorical, k) = (_sum_up_to(d, k), _sum_above(d, k))
@inline logtails(d::Categorical, k) = map(log, tails(d, k))
@inline _lower(d::Categorical, k) = _sum_up_to(d, k)
@inline _upper(d::Categorical, k) = _sum_above(d, k)
@inline _loglower(d::Categorical, k) = log(_lower(d, k))
@inline _logupper(d::Categorical, k) = log(_upper(d, k))

function _sum_up_to(d, k)
    total = _total(d)
    acc = zero(total)
    for i in 1:trunc(Int, k)
        acc += _relative_weight(d, i)
    end
    return acc / total
end

function _sum_above(d, k)
    total = _total(d)
    acc = zero(total)
    for i in _category_count(d):-1:(trunc(Int, k) + 1)
        acc += _relative_weight(d, i)
    end
    return acc / total
end

_first_reached(::typeof(_lower), reached::R, d::Categorical, l) where {R} = _scan_up(reached, d)
_first_reached(::typeof(_upper), reached::R, d::Categorical, l) where {R} = _scan_down(reached, d)
_first_reached(::typeof(_loglower), reached::R, d::Categorical, l) where {R} = _scan_up(reached ∘ log, d)
_first_reached(::typeof(_logupper), reached::R, d::Categorical, l) where {R} = _scan_down(reached ∘ log, d)

function _scan_up(reached::R, d) where {R}
    total = _total(d)
    acc = zero(total)
    for k in 1:_category_count(d)
        acc += _relative_weight(d, k)
        reached(acc / total) && return k
    end
    # Because of rounding, the sum can be below the total
    return last(support_ends(d))
end

function _scan_down(reached::R, d) where {R}
    total = _total(d)
    acc = zero(total)
    for k in _category_count(d):-1:1
        acc += _relative_weight(d, k)
        reached(acc / total) || return k
    end
    return first(support_ends(d))
end

quantile_guess(d::Categorical, l) = _category_count(d) / 2
