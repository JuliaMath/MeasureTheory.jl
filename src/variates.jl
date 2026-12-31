# Variates of the wrong type
#
# A variate of the wrong type is an error, and not just a point outside of the support. A measure that checks this has
# methods for `is_variate`, `describe_variate` and
#
#     MeasureBase.logdensityof_impl(d::MyMeasure, x) = _checked_logdensityof(d, x)
#
# and `_logdensityof_variate` for a faster density than the general one. MeasureBase checks the size of arrays.

@inline _checked_logdensityof(d, x) = is_variate(d, x) ? _logdensityof_variate(d, x) : _logdensityof_other(d, x)

"Whether something of the type of `x` can be a variate of `d`. For measures that we know nothing about, it's `true`."
@inline is_variate(d, x) = true

"What a variate of `d` is, for the error message"
describe_variate(d) = "a point of its space"

"The same for measures on the numbers, or on arrays of numbers with a certain number of dimensions"
@inline _fits_space(d, x) = _has_ndims(x, MeasureBase.mspace_ndims(typeof(d)))
@inline _has_ndims(x, n) = n == 0 ? x isa Number && !(x isa Complex) : x isa AbstractArray{<:Number} && ndims(x) == n
@inline _has_ndims(x, ::MeasureBase.NoMSpaceElementSize) = true

_describe_space(d) = _describe_ndims(MeasureBase.mspace_ndims(typeof(d)))
_describe_ndims(n) = n == 0 ? "a real number" : n == 1 ? "a vector of real numbers" : "a matrix of real numbers"

@inline _logdensityof_variate(d, x) = invoke(MeasureBase.logdensityof_impl, Tuple{AbstractMeasure,Any}, d, x)

@noinline _logdensityof_other(d, x) = _throw_wrong_variate(d, x)
# The compiler might not know the type of the elements, so look at them
@noinline function _logdensityof_other(d, x::AbstractArray)
    y = map(identity, x)
    return is_variate(d, y) ? logdensityof(d, y) : _throw_wrong_variate(d, x)
end

_throw_wrong_variate(d, x) =
    throw(ArgumentError("A variate of `$(nameof(typeof(d)))` is $(describe_variate(d)), but this is a `$(typeof(x))`"))
