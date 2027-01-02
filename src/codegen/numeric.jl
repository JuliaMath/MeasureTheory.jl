# Arithmetic for rewritten code.
#
# A rewritten expression may only be used where it equals the original one. Rather than
# proving that for every input, each operation below gives NaN where the rewrite it serves
# would go wrong, and a plan that produces anything but a finite number is evaluated
# again from its definition (see `BoundStagedCallable`). So a rewrite rule must satisfy just this:
#
#     if the rewritten expression is finite, it equals the original up to rounding.
#
# In particular a rule may not discard a subexpression (`x * 0 → 0` hides `x = Inf`), and
# code that regroups products has to notice when a product underflows.
#
# Integers are the hard case, since their arithmetic depends on the type: `-x`, `x - y` and `x * y`
# can wrap around. The model's own arithmetic is always computed as it is written. All arithmetic that
# a rewrite or a formula adds is done with floating point numbers: `wide` and `inexact` convert what
# it starts from.

@inline _nan(x) = oftype(float(x), NaN)

"""
    total(f)

`f` extended by NaN to all real arguments, for functions that throw a `DomainError` on some.
"""
total(f) = f

@inline _log(x::Real) = x >= 0 ? log(x) : _nan(x)
@inline _log1p(x::Real) = x >= -1 ? log1p(x) : _nan(x)
@inline _sqrt(x::Real) = x >= 0 ? sqrt(x) : _nan(x)
@inline _loggamma(x::Real) = x > 0 ? loggamma(x) : _nan(x)
@inline _logbeta(a::Real, b::Real) = (a > 0) & (b > 0) ? logbeta(a, b) : _nan(a + b)
@inline _xlogy(x::Real, y::Real) = y >= 0 ? xlogy(x, y) : _nan(x + y)
@inline _xlog1py(x::Real, y::Real) = y >= -1 ? xlog1py(x, y) : _nan(x + y)
for (f, g) in (
    (:log, :_log), (:log1p, :_log1p), (:sqrt, :_sqrt), (:loggamma, :_loggamma), (:logbeta, :_logbeta),
    (:xlogy, :_xlogy), (:xlog1py, :_xlog1py), (:^, :_pow),
)
    @eval total(::typeof($f)) = $g
    @eval @inline $g(args...) = $f(args...)    # not numbers: leave it to `f`
end

# NaN must survive every operation that `total` code is built from
@inline _pow(x::Real, y::Integer) = isnan(x) ? _nan(x) : float(x)^y
@inline _pow(x::Integer, y::Integer) = y >= 0 || abs(x) == 1 ? x^y : _nan(x)
@inline _pow(x::Real, y::Real) =
    (x >= 0 || isinteger(y)) && !isnan(x + y) ? float(x)^y : _nan(x + y)

"""
    never_throws(f) -> Bool

Whether `total(f)` can be called on any numbers, and gives NaN when an argument is NaN. Calls
to such functions may be moved out of the branch that protects them. Unknown functions are
assumed to throw.
"""
never_throws(_) = false
for f in (
    :+, :-, :*, :/, :inv, :^, :abs, :abs2, :min, :max, :float, :exp, :expm1, :log, :log1p, :sqrt,
    :logistic, :log1pexp, :logaddexp, :xlogy, :xlog1py, :loggamma, :logbeta,
)
    @eval never_throws(::typeof($f)) = true
end

"""
    wide(x)

`x` as a floating point number, in at least double precision. That costs nothing next to the memory
access, and for single precision input nothing overflows or loses digits. The final result is
converted back (see `result_type`). An integer that isn't exactly a `Float64` gives NaN.
"""
@inline wide(x) = x
@inline wide(x::Real) = float(x)
@inline wide(x::Union{Base.BitInteger,Bool,Float16,Float32}) = Float64(x)
@inline function wide(x::Union{Int64,UInt64,Int128,UInt128})
    y = Float64(x)
    return ifelse(abs(y) < maxintfloat(Float64), y, NaN)
end

"""
    inexact(x)

`x`, but NaN for an integer. Rewriting an expression that depends on parameters assumes that these
are floating point numbers. With integers, the original may wrap around where the result of the
rewrite doesn't.
"""
@inline inexact(x) = x
@inline inexact(::Integer) = NaN

"Whether the value of `x` is zero. `iszero` also looks at the derivatives of a dual number."
@inline has_zero_value(x) = iszero(x)

# `x`, unless it is the product of nonzero factors that vanished or lost digits
@inline _checked(x, nonzero::Bool) = ifelse(nonzero & (abs(x) < floatmin(typeof(x))), _nan(x), x)

"""
    checked_mul(a, b)
    checked_div(a, b)
    checked_pow(a, k)

Products and powers that the original expression does not contain, such as the `a * b` in
`(a * b) * Σ xᵢ` for `Σ (a * xᵢ) * b`. Overflow shows up as `Inf`; underflow gives NaN.
"""
@inline function checked_mul(a, b)
    x, y = wide(a), wide(b)
    return _checked(x * y, !has_zero_value(x) & !has_zero_value(y))
end
@inline function checked_div(a, b)
    x, y = wide(a), wide(b)
    return _checked(x / y, !has_zero_value(x) & !isinf(y))
end
@inline function checked_pow(a, k)
    x = wide(a)
    return _checked(_pow(x, k), !has_zero_value(x) & !isinf(x))
end
never_throws(::Union{typeof(wide),typeof(inexact),typeof(checked_mul),typeof(checked_div),typeof(checked_pow)}) = true

"""
    matched(v, axis)

`v`, after checking that it has one element for each index in `axis`. Rewriting `dot(u, v)`
as a sum over the elements of `u` keeps the error that `dot` gives for a longer `v`.
"""
@inline function matched(v, axis)
    eachindex(v) == axis ||
        throw(DimensionMismatch("expected a vector with indices $axis, got one with indices $(eachindex(v))"))
    return v
end

"""
    precision(x)

The floating point type that `x` brings to a computation: `Union{}` for integers, which don't
affect it, and `Any` if it can't be told from the type of `x`.
"""
precision(x) = _precision(typeof(x))
_precision(::Type) = Any
_precision(::Type{Union{}}) = Union{}
_precision(::Type{T}) where {T<:Real} = isconcretetype(T) ? float(T) : Any
_precision(::Type{<:Union{Integer,AbstractIrrational}}) = Union{}
_precision(::Type{<:Union{Symbol,AbstractString,Function,Type,Nothing,Colon}}) = Union{}
_precision(::Type{<:AbstractArray{T}}) where {T} = _precision(T)
_precision(::Type{T}) where {T<:Tuple} =
    isconcretetype(T) ? promote_type(map(_precision, fieldtypes(T))...) : Any
_precision(::Type{NamedTuple{N,T}}) where {N,T} = _precision(T)

"""
    result_type(T, args...)

The type of a log-density whose data and literals have precision `T`, for parameters `args`.
"""
@inline result_type(::Type{T}, args...) where {T} = _result_type(T, map(typeof, args)...)
# This depends only on types, but inference doesn't work it out for types such as dual numbers
Base.@assume_effects :foldable function _result_type(::Type{T}, args::Type...) where {T}
    R = promote_type(T, map(_precision, args)...)
    return R === Union{} ? Float64 : R
end

"Whether all numbers and their derivatives in a fast result are finite."
@inline usable(x) = false
@inline usable(x::Number) = isfinite(x)
@inline usable(xs::Union{Tuple,NamedTuple,AbstractArray}) = all(usable, xs)

"Whether double precision is enough for a result of type `T`. The constants in rewritten code have no more."
@inline fits_double(::Type) = true
@inline fits_double(::Type{T}) where {T<:AbstractFloat} = eps(T) >= eps(Float64)
