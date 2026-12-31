# Reductions as accumulators. A monoid defines
#
#   first_acc(m, x)       accumulator after the first element `x`
#   step(m, acc, x)       accumulator after one more element
#   result(m, acc, x)     value of the reduction; `x` has the promoted type of the elements
#   neutral(m)            value of the empty reduction
#
# and `reduce_over` is the one loop that runs them all.

abstract type AbstractMonoid end

"Add at least in double precision; the sum has the type of the elements."
struct SumMonoid <: AbstractMonoid end
struct ProdMonoid <: AbstractMonoid end
struct MaxMonoid <: AbstractMonoid end
struct MinMonoid <: AbstractMonoid end
struct AllTrueMonoid <: AbstractMonoid end
struct LogSumExpMonoid <: AbstractMonoid end

"`Σ log(xᵢ)` with a single `log`: multiplies the `xᵢ`, moving their exponents to a counter."
struct SumLogMonoid <: AbstractMonoid end

"Count, mean and centered sum of squares of the elements, as [`Moments`](@ref)."
struct WelfordMonoid <: AbstractMonoid end

"Several reductions of a tuple-valued map in one loop."
struct ProductMonoid{M<:Tuple{Vararg{AbstractMonoid}}} <: AbstractMonoid
    monoids::M
end
ProductMonoid(ms::AbstractVector{<:AbstractMonoid}) = ProductMonoid(Tuple(ms))

@inline first_acc(::AbstractMonoid, x) = x
@inline result(::AbstractMonoid, acc, _) = acc

# Integers sum as in `sum`: `Bool`s count, small integers don't wrap around
@inline _summand(x) = Base.reduce_first(Base.add_sum, x)
@inline _summand(x::Union{Float16,Float32}) = Float64(x)
@inline first_acc(::SumMonoid, x) = _summand(x)
@inline step(::SumMonoid, acc, x) = acc + _summand(x)
@inline result(::SumMonoid, acc, _) = acc
@inline result(::SumMonoid, acc, x::Union{Float16,Float32}) = oftype(x, acc)
neutral(::SumMonoid) = 0.0

@inline step(::ProdMonoid, acc, x) = acc * x
neutral(::ProdMonoid) = 1.0
@inline step(::MaxMonoid, acc, x) = max(acc, x)
neutral(::MaxMonoid) = -Inf
@inline step(::MinMonoid, acc, x) = min(acc, x)
neutral(::MinMonoid) = Inf
@inline first_acc(::AllTrueMonoid, x) = Bool(x)
@inline step(::AllTrueMonoid, acc, x) = acc & Bool(x)
neutral(::AllTrueMonoid) = true

# `(m, s)` stands for `m + log(s)`, with `m` the largest element so far
@inline first_acc(::LogSumExpMonoid, x) = (float(x), one(float(x)))
@inline function step(::LogSumExpMonoid, (m, s), x)
    y = float(x)
    isnan(y - m) && return (m + y, s + 1)      # NaN, or both infinite
    return y < m ? (m, s + exp(y - m)) : (y, s * exp(m - y) + 1)
end
@inline result(::LogSumExpMonoid, (m, s), _) = m + log(s)
neutral(::LogSumExpMonoid) = -Inf

# `(p, e)` stands for `log(p) + e * log(2)`. `p` stays within `2^±256` between steps unless
# it is zero, infinite or NaN; those stay what they are under multiplication, as they should.
const _BIG, _SMALL = 2.0^256, 2.0^-256
@inline first_acc(m::SumLogMonoid, x) = step(m, (one(wide(x)), 0), x)
@inline function step(::SumLogMonoid, (p, e), x)
    q = p * wide(x)
    _SMALL < q < _BIG && return (q, e)
    return _renormalize(p, e, wide(x))
end
@noinline function _renormalize(p, e, x)
    x < 0 && return (p * _nan(x), e)
    p, ep = _split_exponent(p)
    x, ex = _split_exponent(x)
    p, epx = _split_exponent(p * x)
    return (p, e + ep + ex + epx)
end
# `(y, k)` with `x == y * 2^k` and `y` within `2^±256`
function _split_exponent(x)
    k = 0
    # Not `0 < x < Inf`, which is true for a dual number with value 0 and a positive derivative
    isfinite(log(x)) || return (x, k)
    while x >= _BIG
        x, k = x * _SMALL, k + 256
    end
    while x <= _SMALL
        x, k = x * _BIG, k - 256
    end
    return (x, k)
end
@inline result(::SumLogMonoid, (p, e), x) = _narrow(log(p) + e * log(oftype(p, 2)), x)
neutral(::SumLogMonoid) = 0.0

@inline _narrow(y, _) = y
@inline _narrow(y::Float64, x::Union{Float16,Float32}) = oftype(x, y)

"""
    Moments(n, anchor, shift, m2)

Count, mean `anchor + shift` and centered sum of squares `m2` of some numbers. The anchor is
the first of them, so `anchor - μ` is as accurate as `xᵢ - μ` even if both are large.
"""
struct Moments{T}
    n::Int
    anchor::T
    shift::T
    m2::T
end
@inline usable(m::Moments) = usable(m.anchor) && usable(m.shift) && usable(m.m2)
@inline first_acc(::WelfordMonoid, x) = (y = wide(x); Moments(1, y, zero(y), zero(y)))
@inline step(m::WelfordMonoid, acc::Moments, x) = _welford(acc, wide(x))
@inline function _welford(acc::Moments, x)
    n = acc.n + 1
    δ = (x - acc.anchor) - acc.shift
    shift = acc.shift + δ / n
    q = δ * ((x - acc.anchor) - shift)
    return Moments(n, promote(acc.anchor, shift, acc.m2 + _checked(q, !has_zero_value(δ)))...)
end
neutral(::WelfordMonoid) = Moments(0, 0.0, 0.0, 0.0)
Moments(n::Int, anchor, shift, m2) = Moments(n, promote(anchor, shift, m2)...)

@inline first_acc(m::ProductMonoid, xs::Tuple) = map(first_acc, m.monoids, xs)
@inline step(m::ProductMonoid, accs::Tuple, xs::Tuple) = map(step, m.monoids, accs, xs)
@inline result(m::ProductMonoid, accs::Tuple, xs::Tuple) = map(result, m.monoids, accs, xs)
neutral(m::ProductMonoid) = map(neutral, m.monoids)

# A value with the promoted type of the elements seen so far
@inline _common(::T, x::T) where {T} = x
@inline _common(a, b) = _promoted(b, promote_type(typeof(a), typeof(b)))
@inline _common(a::Tuple, b::Tuple) = map(_common, a, b)
@inline _common(a::T, b::T) where {T<:Tuple} = b
@inline _promoted(x, ::Type{T}) where {T} = x
@inline _promoted(x::Number, ::Type{T}) where {T<:Number} = convert(T, x)

"""
    NonEmpty(domain)

A domain known to have an element. The neutral element of a reduction may not have the type of
the other values, so knowing that it isn't needed helps inference.
"""
struct NonEmpty{D}
    domain::D
end
Base.iterate(d::NonEmpty, state...) = iterate(d.domain, state...)
Base.IteratorSize(::Type{NonEmpty{D}}) where {D} = Base.IteratorSize(D)
Base.length(d::NonEmpty) = length(d.domain)
value_if_empty(m, _) = neutral(m)
@noinline value_if_empty(_, d::NonEmpty) = throw(ArgumentError("Expected a domain with an element, got $(d.domain)"))

"""
    loop_code(M::Type{<:AbstractMonoid}, monoid, domain, i::Symbol, body) -> Expr

Code that reduces `body` over `i ∈ domain`. An index that occurs twice counts twice.

This is the only definition of the loop. [`reduce_over`](@ref) runs it for a function, and
generated code contains it, since calls of generated functions nested in each other are not
inferred. It refers to functions by value and to its own variables by names with a `#`, so it
means the same wherever it is used.
"""
loop_code(::Type{<:AbstractMonoid}, m, domain, i::Symbol, body) = quote
    let var"#domain" = $domain, var"#acc" = nothing, var"#x" = nothing
        for $i in var"#domain"
            local var"#y" = $body
            var"#acc" = var"#acc" === nothing ? $first_acc($m, var"#y") : $step($m, var"#acc", var"#y")
            var"#x" = var"#x" === nothing ? var"#y" : $_common(var"#x", var"#y")
        end
        var"#acc" === nothing ? $value_if_empty($m, var"#domain") : $result($m, var"#acc", var"#x")
    end
end
loop_code(::Type{AllTrueMonoid}, _, domain, i::Symbol, body) = quote
    let var"#ok" = true
        for $i in $domain
            var"#ok" = Bool($body)
            var"#ok" || break
        end
        var"#ok"
    end
end

"""
    reduce_over(monoid, domain, f)

Reduce `f(i)` over `i ∈ domain`.
"""
function reduce_over end
for M in (AbstractMonoid, AllTrueMonoid)
    @eval @inline reduce_over(m::$M, domain, f::F) where {F} = $(loop_code(M, :m, :domain, :i, :(f(i))))
end

"""
    reduce_guarded(monoids::Tuple, domain, guard, f)

One pass that checks `guard(i)` before it computes the tuple `f(i)`, and gives up at the
first `i` that fails, so that `f` never sees data outside the support. Returns
`(true, values...)` or `(false, neutral elements...)`.
"""
function reduce_guarded(monoids::Tuple, domain, guard::G, f::F) where {G,F}
    m = ProductMonoid(monoids)
    failed = (false, neutral(m)...)
    next = iterate(domain)
    next === nothing && return (true, neutral(m)...)
    guard(next[1]) || return failed
    x = f(next[1])
    acc = first_acc(m, x)
    next = iterate(domain, next[2])
    while next !== nothing
        guard(next[1]) || return failed
        y = f(next[1])
        acc = step(m, acc, y)
        x = _common(x, y)
        next = iterate(domain, next[2])
    end
    return (true, result(m, acc, x)...)
end
