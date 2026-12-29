# Symbolic map, container, indexing, and potential expressions.

import LogExpFunctions
import SpecialFunctions
using LinearAlgebra: dot
using LogExpFunctions: logistic, log1pexp
using SpecialFunctions: logbeta, loggamma

"""
    SymCall(op, args::Vector{Any})

Transparent mathematical operator/function application (e.g. `+`, `*`, `exp`, `log`, `logistic`).
"""
struct SymCall <: SymTerm
    op::Any
    args::Vector{Any}

    SymCall(op, args::AbstractVector) = new(op, Any[tosym(a) for a in args])
end

sortof(::SymCall) = SORT_POINT

function Base.show(io::IO, c::SymCall)
    op_str = (c.op isa Function || c.op isa Type) ? string(nameof(c.op)) : string(c.op)
    print(io, op_str, "(")
    join(io, c.args, ", ")
    print(io, ")")
end

"""
    GetIndex(arr, indices::Vector{Any})

Symbolic indexing `arr[i, ...]`.
"""
struct GetIndex <: SymTerm
    arr::Any
    indices::Vector{Any}

    GetIndex(arr, indices::AbstractVector) = new(tosym(arr), Any[tosym(i) for i in indices])
end

sortof(::GetIndex) = SORT_POINT

function Base.show(io::IO, g::GetIndex)
    print(io, g.arr, "[")
    join(io, g.indices, ", ")
    print(io, "]")
end

"""
    GetField(obj, field::Symbol)

Symbolic named-field projection `obj.field` (`symfield(obj, :field)`).
"""
struct GetField <: SymTerm
    obj::Any
    field::Symbol

    GetField(obj, field::Symbol) = new(tosym(obj), field)
end

symfield(obj, field::Symbol) = GetField(obj, field)
sortof(::GetField) = SORT_POINT
Base.show(io::IO, g::GetField) = print(io, g.obj, ".", g.field)

"""
    TupleTerm(elems::Vector{Any})

Symbolic tuple expression `(e1, e2, ...)`, used e.g. for diagonal maps `x ↦ (x, x)`.
"""
struct TupleTerm <: SymTerm
    elems::Vector{Any}

    TupleTerm(elems::AbstractVector) = new(Any[tosym(e) for e in elems])
end

sortof(::TupleTerm) = SORT_POINT

function Base.show(io::IO, t::TupleTerm)
    print(io, "(")
    join(io, t.elems, ", ")
    length(t.elems) == 1 && print(io, ",")
    print(io, ")")
end

"""
    NamedTupleTerm(names::Tuple{Vararg{Symbol}}, vals::Vector{Any})

Symbolic `NamedTuple` expression `(k1 = v1, k2 = v2, ...)`.
"""
struct NamedTupleTerm <: SymTerm
    names::Tuple{Vararg{Symbol}}
    vals::Vector{Any}

    function NamedTupleTerm(names::Tuple{Vararg{Symbol}}, vals::AbstractVector)
        length(names) == length(vals) ||
            throw(ArgumentError("NamedTupleTerm names and vals must have equal length"))
        return new(names, Any[tosym(v) for v in vals])
    end
end

sortof(::NamedTupleTerm) = SORT_POINT

function Base.show(io::IO, nt::NamedTupleTerm)
    print(io, "(")
    for (idx, (k, v)) in enumerate(zip(nt.names, nt.vals))
        idx > 1 && print(io, ", ")
        print(io, k, " = ", v)
    end
    length(nt.names) == 1 && print(io, ",")
    print(io, ")")
end

"""
    IfTerm(cond, then_branch, else_branch)

Symbolic conditional `ifelse(cond, then_branch, else_branch)`.
"""
struct IfTerm <: SymTerm
    cond::Any
    then_branch::Any
    else_branch::Any

    IfTerm(c, t, e) = new(tosym(c), tosym(t), tosym(e))
end

sortof(t::IfTerm) = sortof(t.then_branch)
Base.show(io::IO, t::IfTerm) = print(io, "IfTerm(", t.cond, ", ", t.then_branch, ", ", t.else_branch, ")")

"""
    LogMonomialPotential(var, a, b, c)

Structured log-potential `a * log(var) + b * log(1 - var) + c` on `(0, 1)`.
Forms an additive algebra: `L(p, a1, b1, c1) + L(p, a2, b2, c2) == L(p, a1 + a2, b1 + b2, c1 + c2)`.
"""
struct LogMonomialPotential <: SymTerm
    var::Any
    a::Any
    b::Any
    c::Any

    LogMonomialPotential(v, a, b, c) = new(tosym(v), tosym(a), tosym(b), tosym(c))
end

sortof(::LogMonomialPotential) = SORT_LOGPOTENTIAL

"""
    QuadraticPotential1D(var, J, h, c)

Structured 1D Gaussian information log-potential `-0.5 * J * var^2 + h * var + c`.
Forms an additive algebra: `Q(x, J1, h1, c1) + Q(x, J2, h2, c2) == Q(x, J1 + J2, h1 + h2, c1 + c2)`.
"""
struct QuadraticPotential1D <: SymTerm
    var::Any
    J::Any
    h::Any
    c::Any

    QuadraticPotential1D(v, J, h, c) = new(tosym(v), tosym(J), tosym(h), tosym(c))
end

sortof(::QuadraticPotential1D) = SORT_LOGPOTENTIAL

###############################################################################
# Natural Julia operator overloads on `SymTerm` (zero piracy: always ≥1 `SymTerm`)

Base.:+(a::SymTerm) = a
Base.:-(a::SymTerm) = SymCall(-, Any[a])

for op in (:+, :-, :*, :/)
    @eval begin
        Base.$op(a::SymTerm, b::SymTerm) = SymCall(Base.$op, Any[a, b])
        Base.$op(a::SymTerm, b::Number) = SymCall(Base.$op, Any[a, b])
        Base.$op(a::Number, b::SymTerm) = SymCall(Base.$op, Any[a, b])
    end
end

Base.:^(a::SymTerm, b::SymTerm) = _sym_pow(a, b)
Base.:^(a::SymTerm, b::Integer) = _sym_pow(a, b)
Base.:^(a::SymTerm, b::Real) = _sym_pow(a, b)
Base.:^(a::Number, b::SymTerm) = SymCall(Base.:^, Any[a, b])

function _sym_pow(a::SymTerm, b)
    sortof(a) === SORT_MEASURE && return Power(a, b)
    return SymCall(Base.:^, Any[a, b])
end

for fn in (:exp, :log, :sqrt, :inv, :abs, :abs2)
    @eval Base.$fn(a::SymTerm) = SymCall(Base.$fn, Any[a])
end

LogExpFunctions.logistic(a::SymTerm) = SymCall(logistic, Any[a])
LogExpFunctions.log1pexp(a::SymTerm) = SymCall(log1pexp, Any[a])
SpecialFunctions.loggamma(a::SymTerm) = SymCall(loggamma, Any[a])
SpecialFunctions.logbeta(a::SymTerm, b::SymTerm) = SymCall(logbeta, Any[a, b])
SpecialFunctions.logbeta(a::SymTerm, b::Real) = SymCall(logbeta, Any[a, b])
SpecialFunctions.logbeta(a::Real, b::SymTerm) = SymCall(logbeta, Any[a, b])

LinearAlgebra.dot(a::SymTerm, b::SymTerm) = SymCall(dot, Any[a, b])
LinearAlgebra.dot(a::SymTerm, b::AbstractArray) = SymCall(dot, Any[a, b])
LinearAlgebra.dot(a::AbstractArray, b::SymTerm) = SymCall(dot, Any[a, b])

Base.length(a::SymTerm) = SymCall(Base.length, Any[a])
Base.eachindex(a::SymTerm) = SymCall(Base.eachindex, Any[a])
Base.sum(a::SymTerm) = SymCall(Base.sum, Any[a])
(::Base.Colon)(a::Integer, b::SymTerm) = SymCall(Colon(), Any[a, b])
(::Base.Colon)(a::SymTerm, b::Integer) = SymCall(Colon(), Any[a, b])
(::Base.Colon)(a::SymTerm, b::SymTerm) = SymCall(Colon(), Any[a, b])

Base.getindex(a::SymTerm, idx...) = GetIndex(a, collect(Any, idx))
Base.getindex(a::AbstractArray, i::SymTerm) = GetIndex(a, Any[i])
Base.getindex(a::AbstractArray, i::SymTerm, j, rest...) = GetIndex(a, Any[i, j, rest...])
Base.getindex(a::AbstractArray, i, j::SymTerm, rest...) = GetIndex(a, Any[i, j, rest...])
Base.view(a::SymTerm, idx...) = SymCall(Base.view, Any[a, idx...])
Base.view(a::AbstractArray, i::SymTerm, rest...) = SymCall(Base.view, Any[a, i, rest...])
Base.view(a::AbstractArray, i, j::SymTerm, rest...) = SymCall(Base.view, Any[a, i, j, rest...])
