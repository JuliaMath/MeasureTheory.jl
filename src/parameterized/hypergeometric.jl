# Hypergeometric distribution
# Supports both `(ns, nf, n)` (population successes, population failures, draws — matching Distributions.jl)
# and `(N, K, n)` (population size N, population successes K, draws n — matching Wikipedia).

export Hypergeometric

@parameterized Hypergeometric(ns, nf, n)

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
@inline _hyper_params(d::Hypergeometric{(:N, :K, :n)}) = (d.K, d.N - d.K, d.n)

@inline _hyper_valid(ns, nf, n) =
    _is_int(ns) && _is_int(nf) && _is_int(n) && ns >= 0 && nf >= 0 && 0 <= n <= ns + nf

MeasureBase.mspace_flatsize(::Type{<:Hypergeometric}) = ()
MeasureBase.mspace_elsize(::Hypergeometric) = ()
MeasureBase.massof(::Hypergeometric) = static(1.0)
MeasureBase.basemeasure(::Hypergeometric) = CountingBase()

@inline function _hyper_bounds(d::Hypergeometric)
    (ns, nf, n) = _hyper_params(d)
    _hyper_valid(ns, nf, n) || return (0, 0)
    nsi, nfi, ni = round(Int, ns), round(Int, nf), round(Int, n)
    return (max(0, ni - nfi), min(ni, nsi))
end

function MeasureBase.testvalue(::Type{T}, d::Hypergeometric) where {T}
    (ns, nf, n) = _hyper_params(d)
    _hyper_valid(ns, nf, n) || return 0
    (lo, hi) = _hyper_bounds(d)
    tot = float(ns) + float(nf)
    tot <= 0 && return 0
    return clamp(round(Int, float(n) * float(ns) / tot), lo, hi)
end

@inline function MeasureBase.insupportof(d::Hypergeometric, x)
    (ns, nf, n) = _hyper_params(d)
    _hyper_valid(ns, nf, n) && _is_int(x) || return false
    return max(0, n - nf) <= x <= min(n, ns)
end

@inline _logchoose(m, k) = loggamma(m + 1) - loggamma(k + 1) - loggamma(m - k + 1)

@inline function MeasureBase.logdensity_def(d::Hypergeometric, x)
    (ns0, nf0, n0) = _hyper_params(d)
    T = float(promote_type(typeof(ns0), typeof(nf0), typeof(n0), x isa Real ? typeof(x) : Float64))
    _hyper_valid(ns0, nf0, n0) || return zero(T)
    ns, nf, n = T(ns0), T(nf0), T(n0)
    lo = max(zero(T), n - nf)
    hi = min(n, ns)
    _x = x isa Real && isfinite(x) ? clamp(T(x), lo, max(lo, hi)) : lo
    return convert(T, _logchoose(ns, _x) + _logchoose(nf, n - _x) - _logchoose(ns + nf, n))
end

function Base.rand(rng::AbstractRNG, ::Type{T}, d::Hypergeometric) where {T}
    (ns, nf, n) = _hyper_params(d)
    _hyper_valid(ns, nf, n) ||
        throw(DomainError(paramsof(d), "Invalid Hypergeometric parameters"))
    rng isa ConstantRNG && return testvalue(T, d)
    (lo, hi) = _hyper_bounds(d)
    lo == hi && return lo
    return _rand_hypergeometric(rng, round(Int, ns), round(Int, nf), round(Int, n))
end

function Statistics.mean(d::Hypergeometric)
    (ns, nf, n) = _hyper_params(d)
    tot = float(ns) + float(nf)
    iszero(tot) && return zero(tot)
    return float(n) * float(ns) / tot
end

function Statistics.var(d::Hypergeometric)
    (ns, nf, n) = _hyper_params(d)
    tot = float(ns) + float(nf)
    tot <= 1 && return zero(tot)
    p = float(ns) / tot
    return float(n) * p * (1 - p) * (tot - float(n)) / (tot - 1)
end
Statistics.std(d::Hypergeometric) = sqrt(var(d))

function MeasureBase.smf(d::Hypergeometric, x::Real)
    (ns, nf, n) = _hyper_params(d)
    (lo, hi) = _hyper_bounds(d)
    T = float(typeof(x))
    isnan(x) && return T(NaN)
    x < lo && return zero(T)
    x >= hi && return one(T)
    return convert(T, StatsFuns.hypercdf(round(Int, ns), round(Int, nf), round(Int, n), trunc(Int, floor(x))))
end

function _tail_smf(d::Hypergeometric, x::Real)
    (ns, nf, n) = _hyper_params(d)
    (lo, hi) = _hyper_bounds(d)
    T = float(typeof(x))
    isnan(x) && return T(NaN)
    x < lo && return one(T)
    x >= hi && return zero(T)
    return convert(T, StatsFuns.hyperccdf(round(Int, ns), round(Int, nf), round(Int, n), trunc(Int, floor(x))))
end

function MeasureBase.smf(d::Hypergeometric, x::Real, y::Real)
    T = float(promote_type(typeof(x), typeof(y)))
    (isnan(x) || isnan(y)) && return T(NaN)
    m = mean(d)
    if x >= m && y >= m
        return convert(T, _tail_smf(d, x) - _tail_smf(d, y))
    end
    return convert(T, smf(d, y) - smf(d, x))
end

function MeasureBase.invsmf(d::Hypergeometric, p::Real)
    isnan(p) && return NaN
    (ns, nf, n) = _hyper_params(d)
    _hyper_valid(ns, nf, n) ||
        throw(DomainError(paramsof(d), "Invalid Hypergeometric parameters"))
    (lo, hi) = _hyper_bounds(d)
    p <= zero(p) && return lo
    p >= one(p) && return hi
    lo == hi && return lo
    pf = Float64(p)
    q = StatsFuns.hyperinvcdf(round(Int, ns), round(Int, nf), round(Int, n), pf)
    k = clamp(trunc(Int, round(q)), lo, hi)
    while k > lo && smf(d, k - 1) >= p
        k -= 1
    end
    while k < hi && smf(d, k) < p
        k += 1
    end
    return k
end

function MeasureBase.invsmf(d::Hypergeometric, a::Real, Δp::Real)
    (isnan(a) || isnan(Δp)) && return NaN
    (ns, nf, n) = _hyper_params(d)
    _hyper_valid(ns, nf, n) ||
        throw(DomainError(paramsof(d), "Invalid Hypergeometric parameters"))
    (lo, hi) = _hyper_bounds(d)
    if iszero(Δp)
        a < lo && return lo
        a >= hi && return hi
        return clamp(trunc(Int, floor(a)), lo, hi)
    end
    lo == hi && return lo
    T = float(promote_type(typeof(a), typeof(Δp)))
    m = mean(d)
    if a >= m
        sa = _tail_smf(d, a)
        q_rem = sa - T(Δp)
        q_rem <= zero(T) && return hi
        q_rem >= one(T) && return lo
        k = invsmf(d, clamp(one(T) - q_rem, zero(T), one(T)))
    else
        fa = smf(d, a)
        target = fa + T(Δp)
        target <= zero(T) && return lo
        target >= one(T) && return hi
        k = invsmf(d, clamp(target, zero(T), one(T)))
    end
    tol = 4 * eps(T) * abs(T(Δp))
    if Δp > zero(Δp)
        ka = a < lo ? lo - 1 : (a >= hi ? hi : trunc(Int, floor(a)))
        thresh = max(T(Δp) - tol, T(Δp) / 2, nextfloat(zero(T)))
        while k > max(lo, ka + 1) && MeasureBase.smf(d, a, k - 1) >= thresh
            k -= 1
        end
        while k < hi && MeasureBase.smf(d, a, k) < thresh
            k += 1
        end
    else
        ka = a < lo ? lo : (a >= hi ? hi : trunc(Int, floor(a)))
        mdq = -T(Δp)
        while k < ka && MeasureBase.smf(d, k, a) > mdq + tol
            k += 1
        end
        while k > lo && MeasureBase.smf(d, k - 1, a) <= mdq + tol
            k -= 1
        end
    end
    return k
end
