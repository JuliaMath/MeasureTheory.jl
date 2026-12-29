# Multi-sorted symbolic mathematical variables for MeasureTheory.Symbolic.
# Zero dependency on Tilde or Metatheory EGraphs.

abstract type SymTerm end

@enum SymSort begin
    SORT_POINT
    SORT_MAP
    SORT_PREDICATE
    SORT_POTENTIAL
    SORT_LOGPOTENTIAL
    SORT_MEASURE
    SORT_KERNEL
    SORT_QUERY
end

"""
    Variable(id::UInt64, name::Symbol)

A mathematical variable with a globally unique identity `id` and a human-readable
display `name`. Two `Variable`s are equal iff their `id`s match. Use
[`variable`](@ref) to allocate fresh mathematical variables.
"""
struct Variable <: SymTerm
    id::UInt64
    name::Symbol
end

const _VAR_COUNTER = Threads.Atomic{UInt64}(0)

"""
    variable(name::Symbol = :x) -> Variable

Allocate a fresh mathematical `Variable` with a unique `UInt64` identity.
"""
function variable(name::Symbol = :x)::Variable
    id = Threads.atomic_add!(_VAR_COUNTER, UInt64(1)) + UInt64(1)
    return Variable(id, name)
end

@inline var_id(v::Variable)::UInt64 = getfield(v, :id)
@inline var_name(v::Variable)::Symbol = getfield(v, :name)

Base.:(==)(a::Variable, b::Variable) = var_id(a) == var_id(b)
Base.isequal(a::Variable, b::Variable) = var_id(a) == var_id(b)
Base.hash(v::Variable, h::UInt) = hash(var_id(v), xor(h, 0x53796d566172 % UInt))

sortof(::Variable) = SORT_POINT

function Base.show(io::IO, v::Variable)
    print(io, var_name(v), "#", var_id(v))
end
