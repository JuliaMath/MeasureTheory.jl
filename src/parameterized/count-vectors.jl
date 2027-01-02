# Vectors of counts with a given sum: `Multinomial` and `DirichletMultinomial`
#
# `_count_density(d)` is a constant, a function `logterm(par, x)`, and a vector of parameters. The log-density at `x` is
# the constant plus the sum of `logterm.(par, x)`. `_count_sampler(d)` is a function `(rng, x) -> …` that fills `x`.

const CountVectorMeasure = Union{Multinomial,DirichletMultinomial}

@inline function MeasureBase.insupportof(d::CountVectorMeasure, x)
    x isa AbstractVector{<:Real} && length(x) == only(MeasureBase.mspace_elsize(d)) || return false
    return valid_params(d) && _counts_add_up(_trials(d), x)
end

@inline function MeasureBase.logdensity_def(d::CountVectorMeasure, x::AbstractVector)
    T = _numtype(d, x)
    length(x) == only(MeasureBase.mspace_elsize(d)) || MeasureBase._throw_size_mismatch()
    valid_params(d) || return T(-Inf)
    isempty(x) && return zero(T)
    constant, logterm, par = _count_density(d)
    ℓ = convert(T, constant)
    for i in eachindex(par, x)
        ℓ += convert(T, @inbounds logterm(par[i], x[i]))
    end
    return ℓ
end

function MeasureBase.batched_logdensity_def(d::CountVectorMeasure, X::AbstractArray)
    ndims(X) ≥ 1 && size(X, 1) == only(MeasureBase.mspace_elsize(d)) || MeasureBase._throw_size_mismatch()
    T = _numtype(d, X)
    valid_params(d) || return _batch_of(T(-Inf), X)
    iszero(size(X, 1)) && return _batch_of(zero(T), X)
    constant, logterm, par = _count_density(d)
    terms = Broadcast.instantiate(Broadcast.broadcasted(logterm, par, X))
    return T.(MeasureBase._sum_leading_logd(terms, static(1); init = zero(T)) .+ constant)
end
_batch_of(ℓ, ::AbstractVector) = ℓ
_batch_of(ℓ, X::AbstractArray) = fill!(similar(X, typeof(ℓ), Base.tail(size(X))), ℓ)

function MeasureBase.batched_logdensityof_impl(d::CountVectorMeasure, X::AbstractArray)
    ℓ = MeasureBase.batched_logdensity_def(d, X)
    return ifelse.(_counts_add_up(_trials(d), X), ℓ, oftype.(ℓ, -Inf))
end

function _counts_add_up(n, x::AbstractVector)
    _isnonneg_int(n) || return false
    if n > typemax(Int)
        return all(_isnonneg_int, x) && sum(v -> BigInt(_primal_val(v)), x; init = big(0)) == n
    end
    # A wrapped sum can put an impossible observation in the support.
    ni = trunc(Int, _primal_val(n))
    count(v) = _isnonneg_int(v) && v <= ni ? UInt(_primal_val(v)) : typemax(UInt)
    return mapreduce(count, _saturating_add, x; init = UInt(0)) == ni
end

# Without branches, because it can run on a device. The sum saturates, so that it can't overflow to `n`.
function _counts_add_up(n, X::AbstractArray)
    _isnonneg_int(n) && n ≤ typemax(Int) || return fill(false, Base.tail(size(X)))
    ni = trunc(Int, n)
    counts = map(X) do x
        valid = isfinite(x) & isinteger(x) & (x ≥ zero(x)) & (x ≤ ni)
        valid ? UInt(trunc(Int, x)) : typemax(UInt)
    end
    totals = reduce(_saturating_add, counts; dims = 1, init = UInt(0))
    return reshape(totals .== UInt(ni), Base.tail(size(X)))
end
@inline _saturating_add(a::UInt, b::UInt) = min(a, typemax(UInt) - b) + b
Base.reduce_empty(::typeof(_saturating_add), ::Type{UInt}) = UInt(0)

function MeasureBase.testvalue(::Type{T}, d::CountVectorMeasure) where {T}
    x = zeros(Int, only(MeasureBase.mspace_elsize(d)))
    isempty(x) || (x[_likeliest_category(d)] = _to_int(_trials(d)))
    return x
end

function MeasureBase.rand_impl(ctx::GenContext, d::CountVectorMeasure)
    _check_params(d)
    return _count_sampler(d)(get_rng(ctx), Vector{Int}(undef, MeasureBase.mspace_elsize(d)))
end

function MeasureBase.batched_rand_impl(ctx::GenContext, d::CountVectorMeasure, sz::MeasureBase.SizeLike)
    _check_params(d)
    return _rand_columns(_count_sampler(d), ctx, sz, Int, MeasureBase.mspace_elsize(d))
end

###############################################################################
# With probabilities `p`, the covariance is `c * (Diagonal(p) - p * p')`

_probs_and_factor(d::Dirichlet) = _normalized(concentration(d), total -> inv(total + 1))
_probs_and_factor(d::Multinomial) = (category_probs(d), _trials(d))
_probs_and_factor(d::DirichletMultinomial) =
    _normalized(concentration(d), total -> _trials(d) * (_trials(d) + total) / (total + 1))
_normalized(α, factor::F) where {F} = (total = sum(α); (α ./ total, factor(total)))

Statistics.mean(d::Dirichlet) = first(_probs_and_factor(d))
Statistics.mean(d::CountVectorMeasure) = _trials(d) .* first(_probs_and_factor(d))

const ProbabilityVectorMeasure = Union{Dirichlet,CountVectorMeasure}
Statistics.var(d::ProbabilityVectorMeasure) = ((p, c) = _probs_and_factor(d); c .* p .* (1 .- p))
Statistics.std(d::ProbabilityVectorMeasure) = sqrt.(var(d))
Statistics.cov(d::ProbabilityVectorMeasure) = ((p, c) = _probs_and_factor(d); c .* (Diagonal(p) - p * transpose(p)))
