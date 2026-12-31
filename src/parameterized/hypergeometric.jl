# Hypergeometric distribution
# Supports both `(ns, nf, n)` (population successes, population failures, draws — matching Distributions.jl)
# and `(N, K, n)` (population size N, population successes K, draws n — matching Wikipedia).

export Hypergeometric

@parameterized Hypergeometric(ns, nf, n) <: ScalarFamily

@doc """
    Hypergeometric(ns, nf, n)
    Hypergeometric(; ns, nf, n)
    Hypergeometric(; N, K, n)

Hypergeometric distribution on `{max(0, n - nf), ..., min(n, ns)}` for the
number of successes in `n` draws without replacement from a finite population:

- `(ns, nf, n)`: `ns ≥ 0` population successes, `nf ≥ 0` population failures, and `0 ≤ n ≤ ns + nf` draws
- `(N, K, n)`: total population `N ≥ 0`, `0 ≤ K ≤ N` population successes, and `0 ≤ n ≤ N` draws (`ns = K, nf = N - K`).
""" Hypergeometric

@kwstruct Hypergeometric(ns, nf, n)
@kwstruct Hypergeometric(N, K, n)

@inline _hyper_params(d::Hypergeometric{(:ns, :nf, :n)}) = (d.ns, d.nf, d.n)
@inline _hyper_params(d::Hypergeometric{(:N, :K, :n)}) = (d.K, _to_numtype(d, d.N) - d.K, d.n)

@inline valid_params(d::Hypergeometric) =
    ((ns, nf, n) = _hyper_params(d); all(_isnonneg_int, (ns, nf, n)) && (n ≤ ns || n - ns ≤ nf))

MeasureBase.massof(::Hypergeometric) = static(1.0)
MeasureBase.basemeasure(::Hypergeometric) = CountingBase()

@inline function support_ends(d::Hypergeometric)
    (ns, nf, n) = map(_to_int, _hyper_params(d))
    return (max(0, n - nf), min(n, ns))
end

MeasureBase.testvalue(::Type{T}, d::Hypergeometric) where {T} = clamp(_to_int(mean(d)), support_ends(d)...)

@inline function MeasureBase.insupportof(d::Hypergeometric, x)
    valid_params(d) && _is_int(x) || return false
    (lo, hi) = support_ends(d)
    return lo ≤ x ≤ hi
end

@inline function MeasureBase.logdensity_def(d::Hypergeometric, x)
    (ns, nf, n) = map(float, _hyper_params(d))
    (lo, hi) = support_ends(d)
    _x = clamp(_finite_count(x), lo, max(lo, hi))
    T = _numtype(d, x)
    total = ns + nf
    if n > 4096 && n < total
        return convert(T, _hyper_logpmf(ns, nf, n, float(_x)))
    end
    return convert(T, _logchoose(ns, _x) + _logchoose(nf, n - _x) - _logchoose(total, n))
end

# Draw each member of the population independently with probability p,
# then condition on drawing exactly n. The powers of p and q cancel.
function _hyper_logpmf(ns, nf, n, k)
    total = ns + nf
    p, q = n / total, (total - n) / total
    return _log_binomial_term(ns, k, p, q) + _log_binomial_term(nf, n - k, p, q) -
           _log_binomial_term(total, n, p, q)
end

function MeasureBase.rand_impl(ctx::GenContext, d::Hypergeometric)
    _check_params(d)
    return _rand_hypergeometric(get_rng(ctx), map(_to_int, _hyper_params(d))...)
end

function Statistics.mean(d::Hypergeometric)
    (ns, nf, n) = map(float, _hyper_params(d))
    return iszero(n) ? n : n * (ns / (ns + nf))
end
function Statistics.var(d::Hypergeometric)
    (ns, nf, n) = map(float, _hyper_params(d))
    total = ns + nf
    return total ≤ 1 ? zero(total) : n * (ns / total) * (nf / total) * ((total - n) / (total - 1))
end
Statistics.std(d::Hypergeometric) = sqrt(var(d))

cdfrule(::Hypergeometric) = IntegerTails()
@inline logtails(d::Hypergeometric, k) = summed_logtails(d, k)
@inline tails(d::Hypergeometric, k) = map(exp, logtails(d, k))
@inline function pmf_ratio(d::Hypergeometric, k)
    (ns, nf, n) = map(float, _hyper_params(d))
    return ((ns - k) / (k + 1)) * ((n - k) / (nf - n + k + 1))
end
@inline function skew_step(d::Hypergeometric)
    (ns, nf, n) = map(float, _hyper_params(d))
    total = ns + nf
    return total ≤ 2 ? zero(total) : ((nf - ns) / total) * ((total - 2 * n) / (total - 2))
end
