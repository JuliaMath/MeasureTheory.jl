# Fingerprints decide whether a summary computed earlier may be used again, so equal ones must
# mean that nothing changed. `hash` isn't made for that: for an array it only samples large ones,
# for a struct that holds an array it only sees which array it is, and a number type may define it
# to ignore a part, such as the derivatives of a dual number. So it is only used for types of which
# it's known that it covers everything. A value that we can't look into completely has no
# fingerprint (`nothing`), and what depends on it is always computed again.

const FloatBits = Union{Float16,Float32,Float64}
const NumberBits = Union{FloatBits,Base.BitInteger64,Bool}

@inline _bits(x::Union{Base.BitInteger64,Bool}) = x % UInt64
@inline _bits(x::FloatBits) = reinterpret(Unsigned, x) % UInt64

# For fixed `h` this is a bijection of `x`, and for fixed `x` of `h`, so editing one element
# of an array always changes the result
@inline _mix64(h::UInt64, x::UInt64) = bitrotate((h ⊻ x) * 0x9e3779b97f4a7c15, 29)

"""
    fingerprint(value, h::UInt) -> Union{UInt,Nothing}

A hash of all of `value`, including its type and `h`, or `nothing` if that can't be computed.
"""
# `objectid` covers all bits of a value without references
fingerprint(v, h::UInt) = isbits(v) ? hash(objectid(v), h) : nothing
fingerprint(v::NumberBits, h::UInt) = _mix64(hash(typeof(v), h), _bits(v)) % UInt
fingerprint(v::Union{BigInt,AbstractString,Symbol,Type}, h::UInt) = hash(v, hash(typeof(v), h))
fingerprint(v::BigFloat, h::UInt) = hash(v, hash(Base.precision(v), hash(BigFloat, h)))
fingerprint(v::Union{Tuple,NamedTuple}, h::UInt) = _fingerprint_each(v, hash(typeof(v), h))

# `objectid` is included because a summary may share memory with the array
_array_fingerprint(v, h) = hash(objectid(v), hash(axes(v), hash(typeof(v), h)))
function fingerprint(v::AbstractArray, h::UInt)
    h = _array_fingerprint(v, h)
    return isbits(v) ? h : _fingerprint_each(v, h)
end

function _fingerprint_each(v, h)
    for x in v
        hx = fingerprint(x, h)
        hx === nothing && return nothing
        h = hx
    end
    return h
end

# Four independent lanes keep this cheap next to one pass of a summary
function fingerprint(v::DenseArray{<:NumberBits}, h::UInt)
    h = _array_fingerprint(v, h)
    isconcretetype(eltype(v)) || return _fingerprint_each(v, h)
    h64 = h % UInt64
    a, b, c, d = h64, ~h64, bitrotate(h64, 16), bitrotate(h64, 32)
    n = length(v)
    n4 = n - n % 4
    @inbounds for i in 1:4:n4
        a = _mix64(a, _bits(v[i]))
        b = _mix64(b, _bits(v[i + 1]))
        c = _mix64(c, _bits(v[i + 2]))
        d = _mix64(d, _bits(v[i + 3]))
    end
    @inbounds for i in (n4 + 1):n
        a = _mix64(a, _bits(v[i]))
    end
    return hash(_mix64(_mix64(_mix64(a, b), c), d), h)
end
