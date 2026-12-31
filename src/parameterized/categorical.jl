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

# A finite log-weight denotes a possible category even when exp underflows.
@inline _possible_category(d::Categorical, i) = _primal_val(_weights(d)[i]) > 0
@inline _possible_category(d::Categorical{(:logp,)}, i) = isfinite(_primal_val(_weights(d)[i]))

function support_ends(d::Categorical)
    _check_params(d)
    ispossible(i) = _possible_category(d, i)
    ks = 1:_category_count(d)
    return (findfirst(ispossible, ks)::Int, findlast(ispossible, ks)::Int)
end

@inline tails(d::Categorical, k) = (_sum_up_to(d, k), _sum_above(d, k))
@inline logtails(d::Categorical, k) = (_loglower(d, k), _logupper(d, k))
@inline _lower(d::Categorical, k) = _sum_up_to(d, k)
@inline _upper(d::Categorical, k) = _sum_above(d, k)
@inline function _loglower(d::Categorical, k)
    p = _lower(d, k)
    p > 0.5 && return log1p(-_upper(d, k))
    return _is_tiny(p) ? _log_category_sum(d, 1:trunc(Int, k)) : log(p)
end
@inline function _logupper(d::Categorical, k)
    p = _upper(d, k)
    p > 0.5 && return log1p(-_lower(d, k))
    return _is_tiny(p) ? _log_category_sum(d, _category_count(d):-1:(trunc(Int, k) + 1)) : log(p)
end

# Use the same order and precision in a tail and its inverse.
@inline function _add_category_logprob(d, acc, i)
    _possible_category(d, i) || return acc
    return LogExpFunctions.logaddexp(acc, _category_logprob(d, _weights(d)[i], _totals(d)))
end
function _log_category_sum(d, ks)
    acc = oftype(_total(d), -Inf)
    for i in ks
        acc = _add_category_logprob(d, acc, i)
    end
    return acc
end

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

# Scan the smaller tail for a log level. Compare on the same scale as
# the forward calculation to preserve ties at jumps.
@inline _use_complement(::Union{LowerLevel,UpperLevel}) = false
@inline _use_complement(l::Union{LogLowerLevel,LogUpperLevel}) = l.y > log(0.5)

@inline _needs_log_scan(d, l) = false
@inline _needs_log_scan(d, l::Union{LogLowerLevel,LogUpperLevel}) =
    l.y ≤ log(floatmin(typeof(_primal_val(_total(d)))))

@inline _to_tail(::Union{LowerLevel,UpperLevel}, p) = p
@inline _to_tail(::Union{LogLowerLevel,LogUpperLevel}, p) = log(p)

@inline function _first_reached(d::Categorical, l)
    complement = _use_complement(l)
    up = (l isa Union{LowerLevel,LogLowerLevel}) != complement
    n = _category_count(d)
    return up ? _scan_categories(d, l, 1:n, complement) : _scan_categories(d, l, n:-1:1, complement)
end

function _scan_categories(d, l, ks, complement)
    total = _total(d)
    logarithmic = _needs_log_scan(d, l)
    acc = logarithmic ? oftype(total, -Inf) : zero(total)
    for k in ks
        if logarithmic
            acc = _add_category_logprob(d, acc, k)
            y = acc
        else
            acc += _relative_weight(d, k)
            y = complement ? log1p(-min(acc, total) / total) : _to_tail(l, acc / total)
        end
        # Scanning down, the sum includes k, so it is the tail at k - 1.
        is_reached(l, y) == (step(ks) > 0) && return k
    end
    # Rounding can leave the sum below the total.
    return step(ks) > 0 ? last(support_ends(d)) : first(support_ends(d))
end

quantile_guess(d::Categorical, l) = _category_count(d) / 2
