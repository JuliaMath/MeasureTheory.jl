# Fingerprints decide whether a summary computed earlier may be used again, so they cover
# every element: `hash` of an array only samples large ones, and `hash` of a struct that holds
# an array only sees which array it is. A value that we can't look into completely has no
# fingerprint (`nothing`), and what depends on it is always computed again.

# For fixed `h` this is a bijection of `x`, and for fixed `x` of `h`, so editing one element
# of an array always changes the result
@inline _mix64(h::UInt64, x::UInt64) = bitrotate((h ⊻ x) * 0x9e3779b97f4a7c15, 29)

fingerprint(v::Union{Number,AbstractString,Symbol,Type}, h::UInt) = hash(v, hash(typeof(v), h))
fingerprint(v, h::UInt) = isbits(v) ? hash(objectid(v), h) : nothing
fingerprint(v::Union{Tuple,NamedTuple}, h::UInt) = _fingerprint_each(v, hash(typeof(v), h))

# `objectid` is included because a summary may share memory with the array
function fingerprint(v::AbstractArray, h::UInt)
    h = hash(objectid(v), hash(size(v), h))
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
function fingerprint(v::DenseArray{<:Union{Float64,Int64,UInt64}}, h::UInt)
    h64 = hash(objectid(v), hash(size(v), h)) % UInt64
    a, b, c, d = h64, ~h64, bitrotate(h64, 16), bitrotate(h64, 32)
    n = length(v)
    n4 = n - n % 4
    @inbounds for i in 1:4:n4
        a = _mix64(a, reinterpret(UInt64, v[i]))
        b = _mix64(b, reinterpret(UInt64, v[i + 1]))
        c = _mix64(c, reinterpret(UInt64, v[i + 2]))
        d = _mix64(d, reinterpret(UInt64, v[i + 3]))
    end
    @inbounds for i in (n4 + 1):n
        a = _mix64(a, reinterpret(UInt64, v[i]))
    end
    return hash(_mix64(_mix64(_mix64(a, b), c), d), h)
end
