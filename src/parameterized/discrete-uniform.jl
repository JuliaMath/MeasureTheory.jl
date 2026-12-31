# DiscreteUniform distribution on integers a:b (a <= b)

export DiscreteUniform

@parameterized DiscreteUniform(a, b) <: ScalarFamily

@doc """
    DiscreteUniform(b::Integer)
    DiscreteUniform(a, b)
    DiscreteUniform(; a, b)

Discrete uniform distribution over the integer range `a:b` (`a ≤ b`, with
`DiscreteUniform(b)` defaulting to `1:b`).
Keyword aliases: `lo` → `a`, `hi` → `b`.
""" DiscreteUniform

@kwstruct DiscreteUniform(a, b)
@kwstruct DiscreteUniform(b)

function DiscreteUniform(b::Integer)
    b isa Bool &&
        throw(ArgumentError("DiscreteUniform bound b must be an integer, not Bool"))
    return DiscreteUniform((b = b,))
end

@kwalias DiscreteUniform [
    lo => a
    hi => b
]

@inline _du_ab(d::DiscreteUniform{(:a, :b)}) = (d.a, d.b)
@inline _du_ab(d::DiscreteUniform{(:b,)}) = (one(d.b), d.b)

valid_params(d::DiscreteUniform) = ((a, b) = _du_ab(d); _is_int(a) && _is_int(b) && a ≤ b)

MeasureBase.massof(::DiscreteUniform) = static(1.0)
MeasureBase.basemeasure(::DiscreteUniform) = CountingBase()

@inline function MeasureBase.insupportof(d::DiscreteUniform, x)
    (a, b) = _du_ab(d)
    return valid_params(d) && _is_int(x) && a ≤ x ≤ b
end

# These differences are exact, also between integers that a Float64 can't tell apart
@inline _count_up_to(k, a) = float(_absdiff(k, a)) + 1
@inline _du_count(d) = ((a, b) = _du_ab(d); _count_up_to(b, a))

@inline MeasureBase.logdensity_def(d::DiscreteUniform, x) = convert(_numtype(d, x), -log(_du_count(d)))

function MeasureBase.rand_impl(ctx::GenContext, d::DiscreteUniform)
    _check_params(d)
    (lo, hi) = support_ends(d)
    return rand(get_rng(ctx), lo:hi)
end

function MeasureBase.testvalue(::Type{T}, d::DiscreteUniform) where {T}
    (lo, hi) = support_ends(d)
    return lo + (_absdiff(lo, hi) >> 1) % Int
end

Statistics.mean(d::DiscreteUniform) = ((a, b) = _du_ab(d); float(a) + (_du_count(d) - 1) / 2)
Statistics.var(d::DiscreteUniform) = (n = _du_count(d); (n - 1) * (n + 1) / 12)
Statistics.std(d::DiscreteUniform) = sqrt(var(d))

support_ends(d::DiscreteUniform) = map(_to_int, _du_ab(d))
cdfrule(::DiscreteUniform) = IntegerTails()
@inline tails(d::DiscreteUniform, k) = (_lower(d, k), _upper(d, k))
@inline _lower(d::DiscreteUniform, k) = _count_up_to(k, first(support_ends(d))) / _du_count(d)
@inline _upper(d::DiscreteUniform, k) = float(_absdiff(last(support_ends(d)), k)) / _du_count(d)
@inline _loglower(d::DiscreteUniform, k) = _log_of_tail(_lower, _upper, d, k)
@inline _logupper(d::DiscreteUniform, k) = _log_of_tail(_upper, _lower, d, k)
@inline quantile_guess(d::DiscreteUniform, l) = first(support_ends(d)) + _du_count(d) * level_prob(l) - 1
