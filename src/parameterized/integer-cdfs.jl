# CDFs and quantiles of measures on the integers

"""
    tails(d, k)
    logtails(d, k)
    quantile_guess(d, l)

A family with rule `IntegerTails()` has methods of `tails` and maybe `logtails`, for the probabilities of `x ≤ k` and
`x > k`, where `k` is an integer from the lowest point of the support to below the highest one. The smaller probability
should have a small relative error. Quantiles are the smallest integers that reach a level, so the inverses are exact
if they get the result of the function that they invert. The search for them starts from a guess for the quantile at
the [`Level`](@ref) `l`.
"""
function quantile_guess end

# Without a method, the guess is the quantile of a normal with the same mean and variance, corrected for the skewness
@inline function quantile_guess(d, l)
    z = stdconvert(StdNormal, StdLogistic, level_logit(l))
    return _primal_val(mean(d)) + _primal_val(std(d)) * z + _primal_val(skew_step(d)) * (z^2 - 1) / 6
end

"The skewness of `d` times its standard deviation, or a guess for it"
@inline skew_step(d) = 0

@inline _lattice_point(k::Integer) = k
@inline _lattice_point(x) = floor(float(x))

@inline _smf(r::IntegerTails, d, a, x) = invoke(smf, Tuple{Any,Any,Any}, d, a, x)

"""
    Level(tail, y)

A level that a quantile has to reach, as a value `y` of one of the functions `_lower`, `_upper`, `_loglower` and
`_logupper`. A guess for the quantile can use the probability below the quantile with `level_prob`, its log-odds with
`level_logit`, or the log of the probability above the quantile with `level_logupper`, whichever takes the least time.
"""
struct Level{F,T}
    tail::F
    y::T
end
const LowerLevel, UpperLevel, LogLowerLevel, LogUpperLevel =
    map(f -> Level{typeof(f)}, (_lower, _upper, _loglower, _logupper))

@inline is_reached(l::Union{LowerLevel,LogLowerLevel}, y) = y ≥ l.y
@inline is_reached(l::Union{UpperLevel,LogUpperLevel}, y) = y ≤ l.y

# The levels of the lowest and of the highest point of the support
@inline _end_levels(::LowerLevel) = (0, 1)
@inline _end_levels(::UpperLevel) = (1, 0)
@inline _end_levels(::LogLowerLevel) = (-Inf, 0)
@inline _end_levels(::LogUpperLevel) = (0, -Inf)

@inline level_prob(l::LowerLevel) = l.y
@inline level_prob(l::UpperLevel) = one(l.y) - l.y
@inline level_prob(l::LogLowerLevel) = exp(l.y)
@inline level_prob(l::LogUpperLevel) = -expm1(l.y)

@inline level_logit(l::LowerLevel) = _logit_of(l.y)
@inline level_logit(l::UpperLevel) = -_logit_of(l.y)
@inline level_logit(l::LogLowerLevel) = _logit_of_log(l.y)
@inline level_logit(l::LogUpperLevel) = -_logit_of_log(l.y)

@inline level_logupper(l::LowerLevel) = log1p(-l.y)
@inline level_logupper(l::UpperLevel) = log(l.y)
@inline level_logupper(l::LogLowerLevel) = log1mexp(l.y)
@inline level_logupper(l::LogUpperLevel) = l.y

@inline _logit_of(p) = log(p) - log1p(-p)
@inline _logit_of_log(l) = l - log1mexp(l)

@inline _invsmf(::IntegerTails, d, p) = _integer_quantile(d, Level(_lower, p))
@inline _invcsmf(::IntegerTails, d, q) = _integer_quantile(d, Level(_upper, q))
@inline _invlogsmf(::IntegerTails, d, lp) = _integer_quantile(d, Level(_loglower, lp))
@inline _invlogcsmf(::IntegerTails, d, lq) = _integer_quantile(d, Level(_logupper, lq))

# The result is an integer, except for an end of the support at infinity, and for `NaN` at a level that isn't between
# those of the ends
@inline function _integer_quantile(d, l)
    nan = _numtype(d, l.y)(NaN)
    at_lo, at_hi = _end_levels(l)
    if !(min(at_lo, at_hi) < l.y < max(at_lo, at_hi))
        lo, hi = support_ends(d)
        return l.y == at_lo ? lo : l.y == at_hi ? hi : nan
    end
    _check_params(d)
    return _first_reached(d, l)
end

@inline function _first_reached(d, l)
    # Before Julia 1.11, a closure that contains a type isn't inferred
    nan = _numtype(d, l.y)(NaN)
    return _first_integer(k -> is_reached(l, oftype(nan, l.tail(d, k))), quantile_guess(d, l), map(_to_int, support_ends(d))...)
end

# The `x` with `μ((a, x]) == p`, or `μ((x, a]) == -p`
function _invsmf(::IntegerTails, d, a, p)
    T = _numtype(d, a, p)
    F, S = smf(d, a), csmf(d, a)
    # The values of `smf(d, a, k)` for the lowest and the highest `k`. Because of rounding, they aren't always `-F` and `S`.
    least, most = S < F ? (S - one(S), S) : (-F, one(F) - F)
    min(least, -F) ≤ p ≤ max(most, S) || return T(NaN)
    _check_params(d)
    lo, hi = support_ends(d)
    iszero(p) && return clamp(_to_int(floor(a)), _to_int(lo), _to_int(hi))
    p ≤ least && return lo
    p ≥ most && return hi
    # These differences are the same as in `smf(d, a, k)`
    S < F || return _first_integer(k -> smf(d, k) - F ≥ p, quantile_guess(d, Level(_lower, F + p)), _to_int(lo), _to_int(hi))
    return _first_integer(k -> S - csmf(d, k) ≥ p, quantile_guess(d, Level(_upper, S - p)), _to_int(lo), _to_int(hi))
end

@inline _to_int(k::Integer) = Int(k)
@inline _to_int(x) = (y = Float64(x); y < 2.0^63 ? trunc(Int, max(y, -2.0^63)) : typemax(Int))

"""
    _first_integer(reached, guess, lo, hi)

The smallest integer `k` from `lo` to `hi` with `reached(k)`, or `hi` if there's none before it. `reached` has to be
increasing. The search goes away from the guess in steps that double, until it has the answer between two points, and
then it bisects.
"""
function _first_integer(reached::F, guess, lo::Int, hi::Int) where {F}
    k = clamp(isnan(guess) ? lo : _to_int(ceil(guess)), lo, max(lo, hi - 1))
    step = 1
    from_below = from_above = false
    # The answer is always between `lo` and `hi`. The distance between them can be larger than `typemax(Int)`.
    while lo < hi
        if reached(k)
            hi = k
            from_above = true
        else
            lo = k + 1
            from_below = true
        end
        width = (hi - lo) % UInt
        if from_below && from_above
            k = lo + (width >> 1) % Int
        elseif from_above
            k = width > step ? hi - step : lo
        else
            k = width > step ? lo + (step - 1) : hi - 1
        end
        step = min(2 * step, typemax(Int) >> 1)
    end
    return lo
end

"""
    _exact_quantile(tail, compare, guess, p)

The smallest integer `k` with `compare(tail(k), p)`, where `compare` is `≥` for a lower tail and `≤` for an upper one. The guess is a
quantile that can be wrong because of rounding, but not at the ends of the support, where the smallest `k` would be a
matter of rounding.
"""
@inline function _exact_quantile(tail::F, compare::C, guess::Integer, p) where {F,C}
    reached(k) = compare(oftype(float(p), tail(k)), p)
    !reached(-Inf) && reached(Inf) && p != tail(Inf) || return guess
    return _first_integer(reached, guess, -typemax(Int), typemax(Int))
end
@inline _exact_quantile(tail, compare, guess, p) = guess

###############################################################################
# Tails as sums of a density with a simple ratio

"""
    pmf_ratio(d, k)

`P(X = k + 1) / P(X = k)`. The tails of `d` can then be sums, which start with the largest term.
"""
function pmf_ratio end

function summed_logtails(d, k)
    lo, hi = support_ends(d)
    if k < mean(d)
        lF = _logsum_down(d, k, lo)
        # If `d` is very skewed, the probability above `k` can still be the small one
        return lF < -logtwo / 2 ? (lF, log1mexp(lF)) : (lF, _logsum_up(d, k + 1, hi))
    else
        lS = _logsum_up(d, k + 1, hi)
        return lS < -logtwo / 2 ? (log1mexp(lS), lS) : (_logsum_down(d, k, lo), lS)
    end
end

function _logsum_down(d, k, lo)
    ℓ = logdensityof(d, k)
    total = term = one(ℓ)
    while k > lo
        k -= 1
        term /= pmf_ratio(d, k)
        total += term
        _primal_val(term) < eps(typeof(_primal_val(term))) * _primal_val(total) && break
    end
    return min(ℓ + log(total), zero(ℓ))
end

function _logsum_up(d, k, hi)
    ℓ = logdensityof(d, k)
    total = term = one(ℓ)
    while k < hi
        term *= pmf_ratio(d, k)
        k += 1
        total += term
        _primal_val(term) < eps(typeof(_primal_val(term))) * _primal_val(total) && break
    end
    return min(ℓ + log(total), zero(ℓ))
end
