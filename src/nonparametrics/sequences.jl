# Lazy infinite sequences and utilities for nonparametric measures

export AbstractInfiniteVector
export InfiniteVector, InfiniteFill, InfiniteSampleVector, IIDSample, InfiniteIndexed
export BroadcastedInfiniteVector
export prefix, extend!, ensure_samples!, logprod

"""
    sample_xoshiro(rng::AbstractRNG) -> Random.Xoshiro

Fork an independent `Xoshiro` random number stream from `rng` so lazy
sequences can extend on demand reproducibly without mutating `rng` later.
"""
function sample_xoshiro(rng::AbstractRNG)
    return Random.Xoshiro(
        rand(rng, UInt64),
        rand(rng, UInt64),
        rand(rng, UInt64),
        rand(rng, UInt64),
        rand(rng, UInt64),
    )
end

function sample_xoshiro(::ConstantRNG)
    return Random.Xoshiro(one(UInt64), one(UInt64), one(UInt64), one(UInt64), one(UInt64))
end

sample_xoshiro() = sample_xoshiro(Random.default_rng())

"""
    logprod(x)

Compute `sum(log, x)` for positive numbers while accumulating significands and
binary exponents separately to avoid intermediate product underflow or overflow.
"""
logprod(x) = _logprod(eltype(x), x)

_logprod(::Type, x) = sum(log, x)

function _logprod(::Type{T}, x) where {T<:AbstractFloat}
    sig = one(T)
    ex = zero(exponent(one(T)))
    bound = floatmax(T) / 2

    saw_zero = false
    saw_inf = false
    saw_nan = false
    for xj in x
        if zero(T) < xj < T(Inf)
            sig *= significand(xj)
            ex += exponent(xj)
            if sig > bound
                sig, b = significand(sig), exponent(sig)
                ex += b
            end
        elseif iszero(xj)
            saw_zero = true
        elseif xj == T(Inf)
            saw_inf = true
        elseif isnan(xj)
            saw_nan = true
        elseif xj < zero(T)
            throw(DomainError(xj, "Negative value encountered in logprod"))
        end
    end

    if saw_nan || (saw_zero && saw_inf)
        return T(NaN)
    elseif saw_zero
        return T(-Inf)
    elseif saw_inf
        return T(Inf)
    else
        return muladd(ex, T(logtwo), log(sig))
    end
end

###############################################################################
# AbstractInfiniteVector

"""
    AbstractInfiniteVector{T}

Abstract supertype for lazy countably infinite sequences `(v[1], v[2], ...)`
with element type `T`.

Subtypes typically store a realized finite `prefix(v)` and extend on demand via
`extend!(v)` / `default_element(v, index)`. Loading `InfiniteArrays` enables
`ℵ₀` length and `OneToInf()` axes integration via `MeasureTheoryInfiniteArraysExt`.
"""
abstract type AbstractInfiniteVector{T} end

Base.eltype(::Type{<:AbstractInfiniteVector{T}}) where {T} = T
Base.eltype(v::AbstractInfiniteVector) = eltype(typeof(v))

"""
    prefix(v::AbstractInfiniteVector)

Return the currently realized finite prefix `Vector` of a lazy infinite sequence `v`.
"""
function prefix(v::AbstractInfiniteVector)
    throw(MethodError(prefix, (v,)))
end

function default_element(v::AbstractInfiniteVector, index::Int)
    throw(MethodError(default_element, (v, index)))
end

function default_element(v::AbstractInfiniteVector)
    return default_element(v, length(prefix(v)) + 1)
end

"""
    extend!(v::AbstractInfiniteVector)

Realize and append the next element of the lazy infinite sequence `v`.
"""
function extend!(v::AbstractInfiniteVector)
    p = prefix(v)
    push!(p, default_element(v, length(p) + 1))
    return v
end

ensure_samples!(::Any, ::Int) = nothing

"""
    ensure_samples!(v::AbstractInfiniteVector, n::Int)

Extend `v` in place until at least `n` prefix elements have been realized.
"""
function ensure_samples!(v::AbstractInfiniteVector, n::Int)
    p = prefix(v)
    while length(p) < n
        extend!(v)
    end
    return v
end

function Base.getindex(v::AbstractInfiniteVector, n::Int)
    n ≥ 1 || throw(BoundsError(v, n))
    ensure_samples!(v, n)
    return @inbounds prefix(v)[n]
end

function Base.getindex(v::AbstractInfiniteVector, r::AbstractUnitRange{<:Integer})
    isempty(r) && return eltype(v)[]
    first(r) ≥ 1 || throw(BoundsError(v, r))
    n = Int(last(r))
    ensure_samples!(v, n)
    return prefix(v)[Int(first(r)):n]
end

function Base.getindex(v::AbstractInfiniteVector, inds::AbstractVector{<:Integer})
    isempty(inds) && return eltype(v)[]
    lo, hi = extrema(inds)
    lo ≥ 1 || throw(BoundsError(v, inds))
    ensure_samples!(v, Int(hi))
    p = prefix(v)
    return [p[Int(i)] for i in inds]
end

function Base.setindex!(v::AbstractInfiniteVector, x, n::Int)
    n ≥ 1 || throw(BoundsError(v, n))
    ensure_samples!(v, n)
    @inbounds prefix(v)[n] = x
    return v
end

Base.first(v::AbstractInfiniteVector) = v[1]
Base.first(v::AbstractInfiniteVector, n::Integer) = v[1:Int(n)]

function Base.view(v::AbstractInfiniteVector, r::AbstractUnitRange{<:Integer})
    if !isempty(r)
        first(r) ≥ 1 || throw(BoundsError(v, r))
        ensure_samples!(v, Int(last(r)))
    end
    return view(prefix(v), Int(first(r)):Int(last(r)))
end

function Base.show(io::IO, v::AbstractInfiniteVector{T}) where {T}
    print(io, nameof(typeof(v)), "{", T, "}(…)")
end

function Base.show(io::IO, ::MIME"text/plain", v::AbstractInfiniteVector{T}) where {T}
    n_preview = 10
    vals = v[1:n_preview]
    println(io, "ℵ₀-element ", typeof(v), ":")
    for val in vals
        println(io, " ", val)
    end
    print(io, " ⋮")
end

###############################################################################
# InfiniteFill

"""
    InfiniteFill{T} <: AbstractInfiniteVector{T}

A lazy infinite sequence filled with a constant `value`.
"""
struct InfiniteFill{T} <: AbstractInfiniteVector{T}
    value::T
end

ensure_samples!(v::InfiniteFill, ::Int) = v
Base.getindex(v::InfiniteFill, n::Int) = (n ≥ 1 || throw(BoundsError(v, n)); v.value)
function Base.getindex(v::InfiniteFill, r::AbstractUnitRange{<:Integer})
    isempty(r) || first(r) ≥ 1 || throw(BoundsError(v, r))
    return FillArrays.Fill(v.value, length(r))
end

###############################################################################
# InfiniteVector

"""
    InfiniteVector{T,F<:Function} <: AbstractInfiniteVector{T}

An infinite sequence storing a finite `prefix` and generating subsequent
elements on demand via `make_default(index::Int)`.
"""
struct InfiniteVector{T,F<:Function} <: AbstractInfiniteVector{T}
    make_default::F
    prefix::Vector{T}

    function InfiniteVector(make_default::F, prefix::Vector{T}) where {T,F<:Function}
        return new{T,F}(make_default, prefix)
    end
end

# Later elements can have other types than the first one, like the draws of `missing_at_random`
@inline _elementtype(::Type{R}, first_element) where {R} =
    first_element isa R ? R : Union{R,Core.Typeof(first_element)}

function InfiniteVector(make_default::F) where {F<:Function}
    firstval = make_default(1)
    T = _elementtype(Core.Compiler.return_type(make_default, Tuple{Int}), firstval)
    return InfiniteVector(make_default, T[firstval])
end

prefix(v::InfiniteVector) = v.prefix
default_element(v::InfiniteVector, n::Int) = v.make_default(n)

###############################################################################
# InfiniteIndexed

"""
    InfiniteIndexed{T,V,I} <: AbstractInfiniteVector{T}

Lazy composition `values[indices]` of two infinite sequences.
"""
struct InfiniteIndexed{T,V<:AbstractInfiniteVector{T},I<:AbstractInfiniteVector{<:Integer}} <:
       AbstractInfiniteVector{T}
    values::V
    indices::I
end

ensure_samples!(v::InfiniteIndexed, n::Int) = (ensure_samples!(v.indices, n); v)

function Base.getindex(v::InfiniteIndexed, n::Int)
    n ≥ 1 || throw(BoundsError(v, n))
    return v.values[v.indices[n]]
end

function Base.getindex(v::InfiniteIndexed, r::AbstractUnitRange{<:Integer})
    return v.values[v.indices[r]]
end

function Base.getindex(v::AbstractInfiniteVector, indices::AbstractInfiniteVector{<:Integer})
    return InfiniteIndexed(v, indices)
end

###############################################################################
# InfiniteSampleVector & IIDSample

"""
    InfiniteSampleVector{S,M,P} <: AbstractInfiniteVector{S}

An infinite sequence of lazy random draws `rand(rng, P, measures[i])` backed by
an independent forked `Xoshiro` stream.
"""
struct InfiniteSampleVector{S,M<:AbstractInfiniteVector,P} <: AbstractInfiniteVector{S}
    rng::Random.Xoshiro
    measures::M
    prefix::Vector{S}

    function InfiniteSampleVector(
        rng::AbstractRNG,
        ::Type{T},
        measures::M,
        sample = nothing,
    ) where {T,M<:AbstractInfiniteVector}
        forked = sample_xoshiro(rng)
        first_sample = isnothing(sample) ? rand(forked, T, measures[1]) : sample
        S = _elementtype(Core.Compiler.return_type(rand, Tuple{Random.Xoshiro,Type{T},eltype(M)}), first_sample)
        return new{S,M,T}(forked, measures, S[first_sample])
    end
end

InfiniteSampleVector(rng::AbstractRNG, measures::AbstractInfiniteVector) =
    InfiniteSampleVector(rng, Float64, measures)

prefix(s::InfiniteSampleVector) = s.prefix

function default_element(s::InfiniteSampleVector{S,M,P}, index::Int) where {S,M,P}
    return rand(s.rng, P, s.measures[index])
end

"""
    IIDSample{S,M,P}

Alias for `InfiniteSampleVector{S,InfiniteFill{M},P}`, representing a lazy
infinite sequence of independent draws from `measure::M` (returned by `rand(iid(μ))`).
"""
const IIDSample{S,M,P} = InfiniteSampleVector{S,InfiniteFill{M},P}

function IIDSample(rng::AbstractRNG, ::Type{T}, measure::M) where {T,M<:AbstractMeasure}
    return InfiniteSampleVector(rng, T, InfiniteFill(measure))
end

IIDSample(rng::AbstractRNG, measure::AbstractMeasure) = IIDSample(rng, Float64, measure)

###############################################################################
# Broadcasting over AbstractInfiniteVector

struct InfiniteVectorStyle <: Broadcast.BroadcastStyle end

Base.broadcastable(v::AbstractInfiniteVector) = v
Base.BroadcastStyle(::Type{<:AbstractInfiniteVector}) = InfiniteVectorStyle()
Base.BroadcastStyle(::InfiniteVectorStyle, ::Broadcast.DefaultArrayStyle{0}) =
    InfiniteVectorStyle()

"""
    BroadcastedInfiniteVector{F,Args,T} <: AbstractInfiniteVector{T}

Lazy elementwise broadcast over one or more [`AbstractInfiniteVector`](@ref)s.
"""
struct BroadcastedInfiniteVector{F,Args<:Tuple,T} <: AbstractInfiniteVector{T}
    f::F
    args::Args
end

Base.copy(biv::BroadcastedInfiniteVector) = biv
Broadcast.materialize(biv::BroadcastedInfiniteVector) = biv

@inline _infvec_arg(arg::AbstractInfiniteVector, i::Int) = arg[i]
@inline _infvec_arg(arg::Base.RefValue, ::Int) = arg[]
@inline _infvec_arg(arg, ::Int) = arg

@inline _infvec_eltype(arg::AbstractInfiniteVector) = eltype(arg)
@inline _infvec_eltype(arg::Base.RefValue) = typeof(arg[])
@inline _infvec_eltype(arg) = typeof(arg)

function Broadcast.broadcasted(::InfiniteVectorStyle, f, args...)
    T = Core.Compiler.return_type(f, Tuple{map(_infvec_eltype, args)...})
    return BroadcastedInfiniteVector{Core.Typeof(f),typeof(args),T}(f, args)
end

function ensure_samples!(biv::BroadcastedInfiniteVector, n::Int)
    foreach(arg -> ensure_samples!(arg, n), biv.args)
    return biv
end

function Base.getindex(biv::BroadcastedInfiniteVector{F,Args,T}, i::Int) where {F,Args,T}
    i ≥ 1 || throw(BoundsError(biv, i))
    return biv.f(map(arg -> _infvec_arg(arg, i), biv.args)...)::T
end

function Base.getindex(biv::BroadcastedInfiniteVector{F,Args,T}, r::AbstractUnitRange{<:Integer}) where {F,Args,T}
    isempty(r) && return T[]
    first(r) ≥ 1 || throw(BoundsError(biv, r))
    ensure_samples!(biv, Int(last(r)))
    return T[biv[Int(i)] for i in r]
end

function Broadcast.broadcasted(
    ::InfiniteVectorStyle,
    ::typeof(rand),
    measures::AbstractInfiniteVector{<:AbstractMeasure},
)
    return InfiniteSampleVector(Random.default_rng(), Float64, measures)
end

function Broadcast.broadcasted(
    ::InfiniteVectorStyle,
    ::typeof(rand),
    rng::AbstractRNG,
    measures::AbstractInfiniteVector{<:AbstractMeasure},
)
    return InfiniteSampleVector(rng, Float64, measures)
end

function Broadcast.broadcasted(
    ::InfiniteVectorStyle,
    ::typeof(rand),
    ::Type{T},
    measures::AbstractInfiniteVector{<:AbstractMeasure},
) where {T}
    return InfiniteSampleVector(Random.default_rng(), T, measures)
end

function Broadcast.broadcasted(
    ::InfiniteVectorStyle,
    ::typeof(rand),
    rng::AbstractRNG,
    ::Type{T},
    measures::AbstractInfiniteVector{<:AbstractMeasure},
) where {T}
    return InfiniteSampleVector(rng, T, measures)
end
