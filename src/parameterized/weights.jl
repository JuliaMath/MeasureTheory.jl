# Weights of categories

"""
    with_total(p)
    with_logtotal(logp)

A vector of weights `p` or of log-weights `logp`, with a [`Summarized`](@ref) `total` and `logtotal`. For log-weights, these
are for the weights `exp.(logp .- peak)`, where `peak` is the largest log-weight. With `exp.(logp .- logtotal)`, the
probabilities wouldn't add up to 1, because of the rounding of `logtotal`. For invalid weights, `logtotal` is NaN.
"""
with_total(p::AbstractVector) = Summarized(p, _weight_total(p))
with_total(p::Summarized) = keys(p.summary) === (:total, :logtotal) ? p : with_total(parent(p))
with_logtotal(logp::AbstractVector) = Summarized(logp, _logweight_total(logp))
with_logtotal(p::Summarized) =
    keys(p.summary) === (:total, :logtotal, :peak) ? p : with_logtotal(parent(p))

function _weight_total(p)
    Base.require_one_based_indexing(p)
    T = float(eltype(p))
    total = convert(T, sum(p; init = zero(T)))
    return (; total, logtotal = _ispos_real(total) && all(_isnonneg_real, p) ? log(total) : oftype(total, NaN))
end

function _logweight_total(logp)
    Base.require_one_based_indexing(logp)
    T = float(eltype(logp))
    # The total is NaN if an entry is NaN or Inf, or if none is finite
    peak = convert(T, maximum(logp; init = T(-Inf)))
    total = convert(T, sum(logw -> exp(logw - peak), logp; init = zero(T)))
    return (; total, logtotal = isempty(logp) ? T(NaN) : log(total), peak)
end

# Measures with weights `p` or `logp`
const WeightedCategories = Union{Categorical,Multinomial}
const LogWeightedCategories = Union{Categorical{(:logp,)},Multinomial{(:n, :logp)}}

@inline _weights(d::WeightedCategories) = with_total(d.p)
@inline _weights(d::LogWeightedCategories) = with_logtotal(d.logp)
@inline _category_count(d::WeightedCategories) = length(_weights(d))

valid_weights(d) = isfinite(_primal_val(_logtotal(d)))
@inline _totals(d) = _weights(d).summary
@inline _logtotal(d) = _totals(d).logtotal
@inline _total(d) = _totals(d).total

"The log of the probability of a category, from its entry in `_weights(d)`"
@inline _category_logprob(::WeightedCategories, w, totals) = log(w) - totals.logtotal
@inline _category_logprob(::LogWeightedCategories, logw, totals) = (logw - totals.peak) - totals.logtotal

"The weight of a category, relative to `_total(d)`"
@inline _relative_weight(::WeightedCategories, w, totals) = w
@inline _relative_weight(::LogWeightedCategories, logw, totals) = exp(logw - totals.peak)
@inline _relative_weight(d::WeightedCategories, i::Int) = @inbounds _relative_weight(d, _weights(d)[i], _totals(d))

"The probabilities of all categories"
category_probs(d::WeightedCategories) = _relative_weight.(Ref(d), _weights(d), Ref(_totals(d))) ./ _total(d)

###############################################################################
# Draws

function _rand_category(rng::AbstractRNG, d::WeightedCategories)
    u = rand(rng) * Float64(_primal_val(_total(d)))
    last_possible = 1
    for i in 1:_category_count(d)
        wi = _primal_val(_relative_weight(d, i))
        iszero(wi) && continue
        u < wi && return i
        u -= wi
        last_possible = i
    end
    # Rounding can take us here
    return last_possible
end

"""
    CategorySampler(d)

A table for many draws of a category, by Walker's alias method. The number of cells is a power of two, so a draw needs
only one random integer. Its highest bits select a cell, and the others decide between the two categories of the cell.
"""
struct CategorySampler
    cells::Vector{Tuple{UInt64,Int}}
    bits::Int
end

function CategorySampler(d::WeightedCategories)
    K = _category_count(d)
    bits = K == 1 ? 0 : Base.top_set_bit(K - 1)
    n = 1 << bits
    # Normalize before scaling to cells. The reciprocal of a subnormal
    # total can overflow even when every normalized weight is well defined.
    total = _primal_val(_total(d))
    amounts = [i ≤ K ? n * Float64(_primal_val(_relative_weight(d, i)) / total) : 0.0 for i in 1:n]
    cells = [(typemax(UInt64), i) for i in 1:n]
    small, large = filter(i -> amounts[i] < 1, 1:n), filter(i -> amounts[i] ≥ 1, 1:n)
    while !isempty(small) && !isempty(large)
        i, j = pop!(small), last(large)
        # Category `j` fills the rest of cell `i`
        cells[i] = (_uint64_fraction(amounts[i]), j)
        amounts[j] -= 1 - amounts[i]
        amounts[j] < 1 && push!(small, pop!(large))
    end
    # Because of rounding, a cell without a partner can be left, and it can belong to a category without probability
    for i in small
        amounts[i] > 0.5 || (cells[i] = (zero(UInt64), argmax(j -> j ≤ K ? _relative_weight(d, j) : 0, 1:n)))
    end
    return CategorySampler(cells, bits)
end

@inline _uint64_fraction(x::Float64) = x ≥ 1 ? typemax(UInt64) : unsafe_trunc(UInt64, x * 2.0^64)

@inline function _rand_category(rng::AbstractRNG, s::CategorySampler)
    x = rand(rng, UInt64)
    i = (x >> (64 - s.bits)) % Int + 1
    threshold, other = @inbounds s.cells[i]
    return ifelse(x << s.bits < threshold, i, other)
end
@inline MeasureBase.rand_impl(ctx::GenContext, s::CategorySampler) = _rand_category(get_rng(ctx), s)
