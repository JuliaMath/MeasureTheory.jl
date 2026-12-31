# Multinomial distribution

export Multinomial

@parameterized Multinomial(n, p)

@doc """
    Multinomial(n, p)
    Multinomial(; n, p)
    Multinomial(; n, logp)

Multinomial distribution over `k`-element non-negative integer count vectors
`x` summing to integer `n ≥ 0`, given `n` independent trials with a vector `p` of
category weights, or a vector `logp` of log-weights. Like in [`Categorical`](@ref),
they don't need to be normalized, and they are added up once, when the measure is made.
""" Multinomial

@kwstruct Multinomial(n, p)
@kwstruct Multinomial(n, logp)

Multinomial(par::NamedTuple{(:n, :p),<:Tuple{Any,AbstractVector}}) =
    _from_params(Multinomial, (n = par.n, p = with_total(par.p)))
Multinomial(par::NamedTuple{(:n, :logp),<:Tuple{Any,AbstractVector}}) =
    _from_params(Multinomial, (n = par.n, logp = with_logtotal(par.logp)))

MeasureBase.mspace_ndims(::Type{<:Multinomial}) = 1
MeasureBase.mspace_flatsize(d::Multinomial) = (_category_count(d),)
MeasureBase.mspace_elsize(d::Multinomial) = (_category_count(d),)
MeasureBase.massof(::Multinomial) = static(1.0)
MeasureBase.basemeasure(d::Multinomial) = Counting()^_category_count(d)

@inline _trials(d::Multinomial) = Static.dynamic(d.n)
# Without categories, the only possible number of trials is 0
valid_params(d::Multinomial) =
    _isnonneg_int(_trials(d)) && (valid_weights(d) || (iszero(_category_count(d)) && iszero(_trials(d))))

@inline function _count_density(d::Multinomial)
    logtotal = _logtotal(d)
    logterm(w, x) = (k = _nonneg(x); _mul_logp(k, _category_logprob(d, w, logtotal)) - loggamma(k + 1))
    return (loggamma(_trials(d) + 1), logterm, parent(_weights(d)))
end

function _count_sampler(d::Multinomial)
    n, total = _to_int(_trials(d)), Float64(_primal_val(_total(d)))
    return (rng, x) -> _rand_multinomial!(i -> Float64(_primal_val(_relative_weight(d, i))), rng, x, n, total)
end

@inline _likeliest_category(d::Multinomial) = argmax(parent(_weights(d)))
