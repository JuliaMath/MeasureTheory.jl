# Symbolic terms: variables, binders (`Lambda`, `@λ`, `LetTerm`), calls and indexing, the
# `TermInterface` v2 protocol, and the traversals that must respect binders (free variables,
# substitution, beta reduction, alpha canonicalization).

import TermInterface as TI
import LinearAlgebra
import LogExpFunctions
import SpecialFunctions
using LinearAlgebra: dot, qr
using LogExpFunctions: logistic, log1pexp, logaddexp, xlogy, xlog1py
using SpecialFunctions: logbeta, loggamma
using Base.ScopedValues: ScopedValue, with

"Supertype of all symbolic terms. Terms are immutable, and `isequal` compares them as expressions."
abstract type SymTerm end

"""
What a term stands for: `SORT_POINT` (a number, an array or another value), `SORT_MAP` (a function),
`SORT_MEASURE`, `SORT_KERNEL` (a function that gives a measure) or `SORT_QUERY` (a question about a
measure, such as its mass).
"""
@enum SymSort begin
    SORT_POINT
    SORT_MAP
    SORT_MEASURE
    SORT_KERNEL
    SORT_QUERY
end

"""
    sortof(term) -> SymSort

What `term` stands for. See [`SymSort`](@ref).
"""
sortof(::Any) = SORT_POINT

"""
    tosym(x)

`x` as a term, if it depends on a variable or if there is a term for values of its type.
Otherwise `x` itself, which is then a constant. A downstream module adds a method for each type
that it represents by terms.
"""
tosym(x::SymTerm) = x
tosym(x) = x

"""
    contains_sym(x) -> Bool

Whether `tosym(x)` turns `x` into a term. A downstream module adds a method for each type
it lifts, so that tuples holding such values are lifted too.
"""
contains_sym(_) = false
contains_sym(::SymTerm) = true
contains_sym(t::Union{Tuple,NamedTuple}) = any(contains_sym, t)

tosym(t::Tuple) = contains_sym(t) ? TupleTerm(collect(Any, t)) : t
tosym(nt::NamedTuple{N}) where {N} = contains_sym(nt) ? NamedTupleTerm(N, collect(Any, values(nt))) : nt

function sym_measure_pow end
sym_pow(a::SymTerm, b) = sortof(a) === SORT_MEASURE ? sym_measure_pow(a, b) : SymCall(Base.:^, Any[a, b])

###############################################################################
# `Variable`: globally unique mathematical variable identity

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
const _CANON_TAG = UInt64(1) << 62

"""
    variable(name::Symbol = :x) -> Variable

Allocate a fresh mathematical `Variable` with a unique `UInt64` identity.
"""
function variable(name::Symbol = :x)::Variable
    id = Threads.atomic_add!(_VAR_COUNTER, UInt64(1)) + UInt64(1)
    return Variable(id, name)
end

"The number that identifies a [`Variable`](@ref)"
@inline var_id(v::Variable)::UInt64 = getfield(v, :id)
"The name that a [`Variable`](@ref) is shown with. Other variables may have the same name."
@inline var_name(v::Variable)::Symbol = getfield(v, :name)

Base.isequal(a::Variable, b::Variable) = var_id(a) == var_id(b)
Base.hash(v::Variable, h::UInt) = hash(var_id(v), xor(h, 0x53796d566172 % UInt))

sortof(::Variable) = SORT_POINT

function Base.show(io::IO, v::Variable)
    if (var_id(v) & _CANON_TAG) != 0
        print(io, var_name(v))
    else
        print(io, var_name(v), "#", var_id(v))
    end
end

###############################################################################
# Binders: `Lambda`, `@λ`, `Apply`, `OpaqueMap`, `LetTerm`

"""
    Lambda(vars::Vector{Variable}, body)

A transparent mathematical binder `vars ↦ body`. Parameters bind simultaneously
and must have distinct identities. They can share a display name.
"""
struct Lambda <: SymTerm
    vars::Vector{Variable}
    body::Any

    function Lambda(vars::Vector{Variable}, body)
        allunique(vars) || throw(ArgumentError("Lambda parameters must have distinct identities"))
        return new(vars, tosym(body))
    end
end

Lambda(v::Variable, body) = Lambda(Variable[v], body)
Lambda(vars::Tuple{Vararg{Variable}}, body) = Lambda(Variable[vars...], body)

sortof(l::Lambda) = sortof(l.body) === SORT_MEASURE ? SORT_KERNEL : SORT_MAP

function Base.show(io::IO, l::Lambda)
    print(io, "(@λ (")
    join(io, l.vars, ", ")
    print(io, ") -> ", l.body, ")")
end

"""
    @λ x -> body
    @λ (x, y, ...) -> body

Construct a transparent mathematical [`Lambda`](@ref) with fresh [`Variable`](@ref)
binders bound in `body`.
"""
macro λ(ex)
    if !(ex isa Expr && ex.head === :(->) && length(ex.args) == 2)
        throw(ArgumentError("@λ expects an arrow expression `x -> body` or `(x, y) -> body`, got `$ex`"))
    end
    lhs, rhs = ex.args[1], ex.args[2]
    syms = if lhs isa Symbol
        Symbol[lhs]
    elseif lhs isa Expr && lhs.head === :tuple && all(a -> a isa Symbol, lhs.args)
        Symbol[a::Symbol for a in lhs.args]
    elseif lhs isa Expr && lhs.head === :block
        filt = filter(a -> !(a isa LineNumberNode), lhs.args)
        length(filt) == 1 && filt[1] isa Symbol ||
            throw(ArgumentError("@λ parameter list must be symbols, got `$lhs`"))
        Symbol[filt[1]::Symbol]
    else
        throw(ArgumentError("@λ parameter list must be a symbol or tuple of symbols, got `$lhs`"))
    end

    allunique(syms) || throw(ArgumentError("@λ parameters must have distinct names, got `$lhs`"))
    lets = Expr[:($(esc(s)) = $variable($(QuoteNode(s)))) for s in syms]
    vars = Expr(:tuple, map(esc, syms)...)
    return Expr(:let, Expr(:block, lets...), :($Lambda($vars, $(esc(rhs)))))
end

"""
    Apply(fn, args::Vector{Any})

Symbolic application of a map or kernel `fn` to the argument list `args`.
For a single vector argument `x`, use `fn(x)` or `Apply(fn, Any[x])`.
"""
struct Apply <: SymTerm
    fn::Any
    args::Vector{Any}

    Apply(fn, args::AbstractVector) = new(tosym(fn), Any[tosym(a) for a in args])
end

Apply(fn, arg) = Apply(fn, Any[arg])

function sortof(a::Apply)
    a.fn isa Lambda && return sortof(a.fn.body)
    return SORT_POINT
end

"""
    OpaqueMap(f, name = nameof(f))

A map wrapped around an opaque Julia callable `f`.
"""
struct OpaqueMap{F} <: SymTerm
    f::F
    name::Symbol
end

OpaqueMap(f) = OpaqueMap(f, f isa Function ? nameof(f) : :opaque)

sortof(::OpaqueMap) = SORT_MAP

Base.isequal(a::OpaqueMap, b::OpaqueMap) = a.f === b.f && a.name === b.name
Base.hash(m::OpaqueMap, h::UInt) = hash(objectid(m.f), hash(m.name, xor(h, 0x4f706171 % UInt)))
Base.show(io::IO, m::OpaqueMap) = print(io, "OpaqueMap(", m.name, ")")

(l::Lambda)(args...) = Apply(l, collect(Any, args))
(m::OpaqueMap)(args...) = Apply(m, collect(Any, args))

"""
    LetTerm(bindings::Vector{Pair{Variable,Any}}, body)

Sequential lexical `let` binding `let v₁ = e₁, v₂ = e₂, …; body end` used for
scope-safe DAG materialization, CSE, and loop-invariant code motion.
"""
struct LetTerm <: SymTerm
    vars::Vector{Variable}
    rhss::Vector{Any}
    body::Any

    function LetTerm(vars::Vector{Variable}, rhss::AbstractVector, body)
        length(vars) == length(rhss) ||
            throw(ArgumentError("LetTerm vars and rhss must have equal length"))
        return new(vars, Any[tosym(r) for r in rhss], tosym(body))
    end
end

function LetTerm(bindings::AbstractVector{<:Pair{Variable}}, body)
    vars = Variable[p.first for p in bindings]
    rhss = Any[p.second for p in bindings]
    return LetTerm(vars, rhss, body)
end

sortof(lt::LetTerm) = sortof(lt.body)

function Base.show(io::IO, lt::LetTerm)
    print(io, "(let ")
    for i in eachindex(lt.vars)
        i > 1 && print(io, ", ")
        print(io, lt.vars[i], " = ", lt.rhss[i])
    end
    print(io, "; ", lt.body, " end)")
end

###############################################################################
# Core expression nodes: `SymCall`, `GetIndex`, `GetField`, `TupleTerm`, `NamedTupleTerm`, `IfTerm`

"""
    SymCall(f, args::Union{AbstractVector,Tuple})

The call `f(args...)`. Arithmetic on terms makes these, and so do common functions such as `exp` or
`dot`. For any other function, write the `SymCall` yourself.
"""
struct SymCall <: SymTerm
    op::Any
    args::Vector{Any}

    SymCall(op, args::Union{AbstractVector,Tuple}) = new(op, Any[tosym(a) for a in args])
end

sortof(::SymCall) = SORT_POINT

function Base.show(io::IO, c::SymCall)
    op_str = (c.op isa Function || c.op isa Type) ? string(nameof(c.op)) : string(c.op)
    print(io, op_str, "(")
    join(io, c.args, ", ")
    print(io, ")")
end

"""
    GetIndex(array, indices::Vector)

An element of an array. Also written `array[indices...]`.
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
    GetField(object, name::Symbol)
    symfield(object, name::Symbol)

The field `object.name`.
"""
struct GetField <: SymTerm
    obj::Any
    field::Symbol

    GetField(obj, field::Symbol) = new(tosym(obj), field)
end

@doc (@doc GetField) symfield(obj, field::Symbol) = GetField(obj, field)
sortof(::GetField) = SORT_POINT
Base.show(io::IO, g::GetField) = print(io, g.obj, ".", g.field)

"""
    TupleTerm(elements::Vector)

A tuple with symbolic elements. A tuple that has terms in it becomes one of these.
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
    NamedTupleTerm(names::Tuple{Vararg{Symbol}}, values::Vector)

A `NamedTuple` with symbolic values. A `NamedTuple` that has terms in it becomes one of these.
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
    IfTerm(condition, yes, no)

`condition ? yes : no`. Only the branch that is taken is evaluated.
"""
struct IfTerm <: SymTerm
    cond::Any
    then_branch::Any
    else_branch::Any

    IfTerm(c, t, e) = new(tosym(c), tosym(t), tosym(e))
end

sortof(t::IfTerm) = sortof(t.then_branch)

###############################################################################
# Structural equality and hashing, field by field

# Literals must have the same type: `Dual(1.0, 0.0) == 1.0`, but they are different terms
_same_field(a, b) = typeof(a) === typeof(b) && isequal(a, b)
_same_field(a::SymTerm, b::SymTerm) = isequal(a, b)
_same_field(a::AbstractVector, b::AbstractVector) =
    typeof(a) === typeof(b) && length(a) == length(b) && all(((x, y),) -> _same_field(x, y), zip(a, b))

_hash_field(x, h::UInt) = hash(x, h)
_hash_field(xs::Vector{<:Any}, h::UInt) = foldl((acc, x) -> _hash_field(x, acc), xs; init = hash(length(xs), h))

Base.isequal(a::T, b::T) where {T<:SymTerm} =
    all(i -> _same_field(getfield(a, i), getfield(b, i)), 1:fieldcount(T))
Base.isequal(::SymTerm, ::SymTerm) = false
Base.isequal(::SymTerm, ::Number) = false
Base.isequal(::Number, ::SymTerm) = false

Base.hash(x::T, h::UInt) where {T<:SymTerm} =
    foldl((acc, i) -> _hash_field(getfield(x, i), acc), 1:fieldcount(T); init = hash(nameof(T), h))

const _TRACING = ScopedValue(false)

"""
    SymbolicComparisonError(a, b)

Thrown when a function called through [`trace_call`](@ref) uses `==` on symbolic values
whose equality depends on the values they will take.
"""
struct SymbolicComparisonError <: Exception
    a::Any
    b::Any
end
Base.showerror(io::IO, e::SymbolicComparisonError) =
    print(io, "SymbolicComparisonError: `", e.a, " == ", e.b, "` depends on a symbolic value")

"""
    trace_call(f, args...)

Call the user's function `f` on symbolic arguments. Elsewhere `==` compares terms as
expressions, so a branch such as `i == 1 ? a : b` would always take `b`. While `f` runs,
`==` throws a [`SymbolicComparisonError`](@ref) unless both sides are the same expression.
"""
trace_call(f, args...) = with(() -> f(args...), _TRACING => true)

"""
    untraced(f)

Run library code `f()` with the usual structural `==`, even inside a [`trace_call`](@ref).
"""
untraced(f) = is_tracing() ? with(f, _TRACING => false) : f()
"Whether we are inside a [`trace_call`](@ref), where `==` on terms may throw"
is_tracing() = _TRACING[]

_structural_eq(same::Bool, a, b) =
    same || !is_tracing() ? same : throw(SymbolicComparisonError(a, b))
Base.:(==)(a::SymTerm, b::SymTerm) = _structural_eq(isequal(a, b), a, b)
Base.:(==)(a::SymTerm, b::Number) = _structural_eq(false, a, b)
Base.:(==)(a::Number, b::SymTerm) = _structural_eq(false, a, b)

###############################################################################
# Natural Julia operator overloads on `SymTerm` (zero piracy, Aqua-clean)

Base.:+(a::SymTerm) = a
Base.:-(a::SymTerm) = SymCall(-, Any[a])

for op in (:+, :-, :*, :/)
    @eval begin
        Base.$op(a::SymTerm, b::SymTerm) = SymCall(Base.$op, Any[a, b])
        Base.$op(a::SymTerm, b::Number) = SymCall(Base.$op, Any[a, b])
        Base.$op(a::Number, b::SymTerm) = SymCall(Base.$op, Any[a, b])
    end
end

for op in (:+, :-)
    @eval begin
        Base.$op(a::SymTerm, b::AbstractVector{<:Real}) = SymCall(Base.$op, (a, b))
        Base.$op(a::AbstractVector{<:Real}, b::SymTerm) = SymCall(Base.$op, (a, b))
    end
end
Base.:*(A::AbstractMatrix{<:Real}, x::SymTerm) = SymCall(*, (A, x))

Base.:\(a::SymTerm, b::Union{SymTerm,Number}) = b / a
Base.:\(a::Number, b::SymTerm) = b / a

Base.:^(a::SymTerm, b::SymTerm) = sym_pow(a, b)
Base.:^(a::SymTerm, b::Integer) = sym_pow(a, b)
Base.:^(a::SymTerm, b::Real) = sym_pow(a, b)
Base.:^(a::Number, b::SymTerm) = SymCall(Base.:^, Any[a, b])

for fn in (:exp, :log, :log1p, :expm1, :sqrt, :inv, :abs, :abs2, :sin, :cos, :tanh, :zero, :one, :max, :min)
    if fn in (:max, :min)
        @eval begin
            Base.$fn(a::SymTerm, b::SymTerm) = SymCall(Base.$fn, Any[a, b])
            Base.$fn(a::SymTerm, b::Real) = SymCall(Base.$fn, Any[a, b])
            Base.$fn(a::Real, b::SymTerm) = SymCall(Base.$fn, Any[a, b])
        end
    else
        @eval Base.$fn(a::SymTerm) = SymCall(Base.$fn, Any[a])
    end
end

# Conditions on values. The operators can't mean this, since `==` compares terms as expressions
for (name, op) in
    ((:symeq, :(==)), (:symgt, :>), (:symge, :>=), (:symlt, :<), (:symle, :<=), (:symand, :&), (:symin, :in))
    doc = """
        $name(a, b)

    The condition `a $op b` as a term, for the values that `a` and `b` will have.
    """
    @eval @doc $doc $name(a, b) = SymCall($op, Any[a, b])
end

LogExpFunctions.logistic(a::SymTerm) = SymCall(logistic, Any[a])
LogExpFunctions.log1pexp(a::SymTerm) = SymCall(log1pexp, Any[a])
LogExpFunctions.logaddexp(a::SymTerm, b::SymTerm) = SymCall(logaddexp, Any[a, b])
LogExpFunctions.logaddexp(a::SymTerm, b::Real) = SymCall(logaddexp, Any[a, b])
LogExpFunctions.logaddexp(a::Real, b::SymTerm) = SymCall(logaddexp, Any[a, b])
LogExpFunctions.xlogy(a::SymTerm, b::SymTerm) = SymCall(xlogy, Any[a, b])
LogExpFunctions.xlogy(a::SymTerm, b::Real) = SymCall(xlogy, Any[a, b])
LogExpFunctions.xlogy(a::Real, b::SymTerm) = SymCall(xlogy, Any[a, b])
LogExpFunctions.xlog1py(a::SymTerm, b::SymTerm) = SymCall(xlog1py, Any[a, b])
LogExpFunctions.xlog1py(a::SymTerm, b::Real) = SymCall(xlog1py, Any[a, b])
LogExpFunctions.xlog1py(a::Real, b::SymTerm) = SymCall(xlog1py, Any[a, b])

SpecialFunctions.loggamma(a::SymTerm) = SymCall(loggamma, Any[a])
SpecialFunctions.logbeta(a::SymTerm, b::SymTerm) = SymCall(logbeta, Any[a, b])
SpecialFunctions.logbeta(a::SymTerm, b::Real) = SymCall(logbeta, Any[a, b])
SpecialFunctions.logbeta(a::Real, b::SymTerm) = SymCall(logbeta, Any[a, b])

LinearAlgebra.dot(a::SymTerm, b::SymTerm) = SymCall(dot, Any[a, b])
LinearAlgebra.dot(a::SymTerm, b::AbstractArray) = SymCall(dot, Any[a, b])
LinearAlgebra.dot(a::AbstractArray, b::SymTerm) = SymCall(dot, Any[a, b])

Base.lastindex(a::SymTerm) = SymCall(Base.lastindex, Any[a])
Base.lastindex(a::SymTerm, d::Integer) = SymCall(Base.lastindex, Any[a, d])
Base.mod1(a::SymTerm, b::Union{Integer,SymTerm}) = SymCall(mod1, Any[a, b])
Base.clamp(a::SymTerm, lo::Union{Real,SymTerm}, hi::Union{Real,SymTerm}) = SymCall(clamp, Any[a, lo, hi])
Base.length(a::SymTerm) = SymCall(Base.length, Any[a])
Base.size(a::SymTerm, d::Integer) = SymCall(Base.size, Any[a, d])
Base.axes(a::SymTerm, d::Integer) = SymCall(Base.axes, Any[a, d])
Base.eachindex(a::SymTerm) = SymCall(Base.eachindex, Any[a])
Base.sum(a::SymTerm) = SymCall(Base.sum, Any[a])
(::Base.Colon)(a::Integer, b::SymTerm) = SymCall(Colon(), Any[a, b])
(::Base.Colon)(a::SymTerm, b::Integer) = SymCall(Colon(), Any[a, b])
(::Base.Colon)(a::SymTerm, b::SymTerm) = SymCall(Colon(), Any[a, b])

Base.getindex(a::SymTerm, idx...) = GetIndex(a, collect(Any, idx))
Base.getindex(a::Array, i::SymTerm) = GetIndex(a, Any[i])
Base.getindex(a::Array, i::SymTerm, j::SymTerm) = GetIndex(a, Any[i, j])
Base.getindex(a::Array, i::SymTerm, j::Union{Real,Colon}) = GetIndex(a, Any[i, j])
Base.getindex(a::Array, i::Union{Real,Colon}, j::SymTerm) = GetIndex(a, Any[i, j])
Base.view(a::SymTerm, idx...) = SymCall(Base.view, Any[a, idx...])
"""
    symview(array, indices...)

The term `view(array, indices...)`, also for an array that isn't symbolic.
"""
symview(a, idx...) = SymCall(Base.view, Any[a, idx...])
Base.adjoint(a::SymTerm) = SymCall(adjoint, Any[a])

###############################################################################
# `TermInterface.jl` v2 open protocol (`construct_term`)

TI.isexpr(::Variable) = false
TI.isexpr(::OpaqueMap) = false
TI.isexpr(::SymTerm) = true

TI.iscall(t::SymTerm) = TI.isexpr(t)

# Unless it has methods of its own, a term is a call of its type with its fields
TI.operation(::T) where {T<:SymTerm} = T
TI.arguments(t::T) where {T<:SymTerm} = Any[getfield(t, k) for k in 1:fieldcount(T)]

function Base.show(io::IO, t::SymTerm)
    print(io, nameof(typeof(t)), "(")
    join(io, TI.arguments(t), ", ")
    print(io, ")")
end

TI.operation(c::SymCall) = c.op
TI.arguments(c::SymCall) = c.args

TI.arguments(l::Lambda) = Any[Tuple(l.vars), l.body]

TI.arguments(a::Apply) = Any[a.fn, a.args...]

TI.arguments(lt::LetTerm) = Any[Tuple(lt.vars), lt.body, lt.rhss...]

TI.arguments(g::GetIndex) = Any[g.arr, g.indices...]

TI.arguments(t::TupleTerm) = t.elems

TI.arguments(nt::NamedTupleTerm) = Any[nt.names, nt.vals...]

TI.head(t::SymTerm) = TI.operation(t)
TI.children(t::SymTerm) = Any[TI.operation(t), TI.arguments(t)...]
TI.metadata(::SymTerm) = nothing

construct_term(op, args) = SymCall(op, collect(Any, args))
construct_term(::Type{T}, args) where {T<:SymTerm} = T(args...)
construct_term(::Type{Lambda}, args) = Lambda(Variable[v for v in args[1]], args[2])
construct_term(::Type{Apply}, args) = Apply(args[1], collect(Any, @view args[2:end]))
construct_term(::Type{LetTerm}, args) =
    LetTerm(Variable[v for v in args[1]], collect(Any, @view args[3:end]), args[2])
construct_term(::Type{GetIndex}, args) = GetIndex(args[1], collect(Any, @view args[2:end]))
construct_term(::Type{TupleTerm}, args) = TupleTerm(collect(Any, args))
construct_term(::Type{NamedTupleTerm}, args) =
    NamedTupleTerm(args[1]::Tuple{Vararg{Symbol}}, collect(Any, @view args[2:end]))

TI.maketerm(::Type{<:SymTerm}, op, args, _) = construct_term(op, args)

"""
    rebuild(f, term)

`term` with `f` applied to each argument, or `term` itself if `f` changes none of them.
Leaves and literals are returned as they are.
"""
rebuild(_, x) = x
function rebuild(f, t::SymTerm)
    TI.isexpr(t) || return t
    old = TI.arguments(t)
    new = Any[f(a) for a in old]
    return all(map(===, old, new)) ? t : construct_term(TI.operation(t), new)
end

###############################################################################
# Free variables, capture-avoiding substitution, beta reduction, alpha canonicalization
#
# Each traversal has one method for variables, one for each binder (`Lambda`, `LetTerm`),
# and one for all other terms.

"""
    freevars(term) -> Set{Variable}

Return the set of free mathematical `Variable`s occurring in `term`.
"""
freevars(term)::Set{Variable} = _freevars!(Set{Variable}(), term, Variable[])

# The same, in order of first occurrence
ordered_freevars(term) = _freevars!(Variable[], term, Variable[])

_freevars!(out, _, _) = out
_freevars!(out::Set, v::Variable, bound) = v in bound ? out : push!(out, v)
_freevars!(out::Vector, v::Variable, bound) = v in bound || v in out ? out : push!(out, v)
function _freevars!(counts::Dict{Variable,Int}, v::Variable, bound)
    v in bound || (counts[v] = get(counts, v, 0) + 1)
    return counts
end
_uses(t) = _freevars!(Dict{Variable,Int}(), t, Variable[])
_freevars!(out, l::Lambda, bound) = _freevars!(out, l.body, vcat(bound, l.vars))
function _freevars!(out, lt::LetTerm, bound)
    for (v, rhs) in zip(lt.vars, lt.rhss)
        _freevars!(out, rhs, bound)
        bound = vcat(bound, v)
    end
    return _freevars!(out, lt.body, bound)
end
function _freevars!(out, t::SymTerm, bound)
    TI.isexpr(t) && foreach(a -> _freevars!(out, a, bound), TI.arguments(t))
    return out
end

"""
    substitute(term, subs::AbstractDict{Variable,<:Any})
    substitute(term, pairs::Pair{Variable,<:Any}...)

Capture-avoiding substitution of free variables in `term`.
"""
substitute(term, pairs::Pair{Variable,<:Any}...) =
    substitute(term, Dict{Variable,Any}(k => tosym(v) for (k, v) in pairs))
substitute(x, ::AbstractDict{Variable,<:Any}) = x
substitute(v::Variable, subs::AbstractDict{Variable,<:Any}) = get(subs, v, v)
substitute(t::SymTerm, subs::AbstractDict{Variable,<:Any}) = rebuild(a -> substitute(a, subs), t)

function substitute(l::Lambda, subs::AbstractDict{Variable,<:Any})
    free = freevars(l)
    active = Dict{Variable,Any}(p for p in subs if p.first in free)
    isempty(active) && return l
    vars = _bind_fresh!(active, l.vars)
    return Lambda(vars, substitute(l.body, active))
end

function substitute(lt::LetTerm, subs::AbstractDict{Variable,<:Any})
    active = Dict{Variable,Any}(subs)
    vars, rhss = Variable[], Any[]
    for (v, rhs) in zip(lt.vars, lt.rhss)
        push!(rhss, substitute(rhs, active))
        delete!(active, v)
        append!(vars, _bind_fresh!(active, [v]))
    end
    return LetTerm(vars, rhss, substitute(lt.body, active))
end

# Before moving another expression into a let's scope, give the bindings
# private names. A variable is in scope in the later definitions only.
function _open_let(t::LetTerm)
    names = Dict{Variable,Variable}()
    bindings = Pair{Variable,Any}[]
    for (v, rhs) in zip(t.vars, t.rhss)
        y = variable(var_name(v))
        push!(bindings, y => substitute(rhs, names))
        names[v] = y
    end
    return bindings, substitute(t.body, names)
end

# Binders for `vars` that capture nothing `active` is about to insert under them. A renamed
# binder is added to `active`.
function _bind_fresh!(active::Dict{Variable,Any}, vars::Vector{Variable})
    inserted = foldl((acc, t) -> _freevars!(acc, t, Variable[]), values(active); init = Set{Variable}())
    return map(vars) do v
        v in inserted || return v
        active[v] = variable(var_name(v))
    end
end

"""
    beta_reduce(term)

Reduce applications of transparent lambdas. An argument used several times is evaluated
once, in a `LetTerm`. The same instantiation is used by the e-graph's application rule.
"""
beta_reduce(t) = rebuild(beta_reduce, t)
beta_reduce(t::Apply) = _beta_apply(beta_reduce(t.fn), Any[beta_reduce(a) for a in t.args])

_beta_apply(fn, args) = Apply(fn, args)
_beta_apply(fn::Lambda, args) = beta_reduce(_instantiate(fn.vars, fn.body, args))

# Arguments have simultaneous scope, whereas a let binds sequentially. Fresh names keep
# a binding from capturing a free variable in a later argument or in the body.
function _instantiate(vars, body, args)
    length(vars) == length(args) ||
        throw(ArgumentError("Lambda arity mismatch: expected $(length(vars)), got $(length(args))"))
    uses = _uses(body)
    subs = Dict{Variable,Any}()
    shared = Pair{Variable,Any}[]
    for (v, arg) in zip(vars, args)
        if _share(arg, v, uses, body)
            name = variable(var_name(v))
            push!(shared, name => arg)
            subs[v] = name
        else
            subs[v] = arg
        end
    end
    result = substitute(body, subs)
    return isempty(shared) ? result : LetTerm(shared, result)
end
_compound(t) = t isa SymTerm && TI.isexpr(t)

# A call and a let both evaluate arguments eagerly. Dropping an unused argument,
# or moving it behind a condition, must not swallow e.g. a domain or bounds error.
_discardable(t) = !_compound(t)
_discardable(::Lambda) = true
_discardable(t::TupleTerm) = all(_discardable, t.elems)
_discardable(t::NamedTupleTerm) = all(_discardable, t.vals)
function _discardable(t::SymCall)
    # A variable can be a vector or matrix. Scaling a numeric input by a
    # literal has no shape constraint. Adding arrays or multiplying two
    # unknowns can fail even if neither operand throws on its own.
    t.op === (*) && length(t.args) == 2 || return false
    a, b = t.args
    return a isa Real && b isa Variable || b isa Real && a isa Variable
end

_eager(_, _) = false
_eager(t::Variable, v) = t == v
_eager(::Lambda, _) = false
_eager(t::IfTerm, v) = _eager(t.cond, v)
_eager(t::SymTerm, v) = TI.isexpr(t) && any(a -> _eager(a, v), TI.arguments(t))
function _eager(t::LetTerm, v)
    for (name, rhs) in zip(t.vars, t.rhss)
        _eager(rhs, v) && return true
        name == v && return false
    end
    return _eager(t.body, v)
end

function _share(arg, v, uses, body)
    _compound(arg) || return false
    n = get(uses, v, 0)
    return n > 1 || !(_discardable(arg) || n == 1 && _eager(body, v))
end

"""
    alphacanonicalize(term)

`term` with bound variables renamed, so that terms that differ only in the names of bound variables
become equal. That holds for subterms as well: a binder is numbered by how many binders are nested
in it, not by its place in the whole term. Names that are free in `term` are skipped.
"""
alphacanonicalize(term) = _canonicalize(term, ())
function _canonicalize(term, reserved)
    taken = freevars(term)
    names = Variable[]
    k = UInt64(0)
    depth = _binder_depth(term)
    while length(names) < depth
        k += 1
        v = Variable(_CANON_TAG | k, Symbol(:_b, k))
        v in taken || v in reserved || push!(names, v)
    end
    return _canonicalize(term, Dict{Variable,Variable}(), names)
end

# The number of variables bound by the longest chain of nested binders
_binder_depth(_) = 0
_binder_depth(l::Lambda) = length(l.vars) + _binder_depth(l.body)
_binder_depth(t::SymTerm) = TI.isexpr(t) ? maximum(_binder_depth, TI.arguments(t); init = 0) : 0
_binder_depth(t::LetTerm) = first(_binder_depths(t))
# For each binding of a `let`, the depth from there on
function _binder_depths(t::LetTerm)
    depths = [_binder_depth(t.body)]
    foreach(rhs -> pushfirst!(depths, max(first(depths) + 1, _binder_depth(rhs))), reverse(t.rhss))
    return depths
end

_canonicalize(x, _, _) = x
_canonicalize(v::Variable, renamed, _) = get(renamed, v, v)
_canonicalize(t::SymTerm, renamed, names) = rebuild(a -> _canonicalize(a, renamed, names), t)
function _canonicalize(l::Lambda, renamed, names)
    inner = _binder_depth(l.body)
    vars = names[(inner + 1):(inner + length(l.vars))]
    return Lambda(vars, _canonicalize(l.body, merge(renamed, Dict(zip(l.vars, vars))), names))
end
function _canonicalize(t::LetTerm, renamed, names)
    vars = Variable[names[depth + 1] for depth in _binder_depths(t)[2:end]]
    rhss = Any[]
    for (v, new, rhs) in zip(t.vars, vars, t.rhss)
        push!(rhss, _canonicalize(rhs, renamed, names))
        renamed = merge(renamed, Dict(v => new))
    end
    return LetTerm(vars, rhss, _canonicalize(t.body, renamed, names))
end

"""
    alphaequiv(a, b) -> Bool

Return `true` iff `a` and `b` are equal up to alpha-renaming of bound variables.
"""
alphaequiv(a, b)::Bool = isequal(alphacanonicalize(tosym(a)), alphacanonicalize(tosym(b)))
