# Domain-independent symbolic variables, binders (`Lambda`, `@λ`, `LetTerm`),
# container/indexing maps, `TermInterface` v2 protocol, free-variable analysis,
# capture-avoiding substitution, beta reduction, and capture-proof idempotent
# alpha canonicalization.
#
# Zero dependency on `MeasureBase`, `MeasureTheory`, or `Tilde`.

import TermInterface as TI
import LinearAlgebra
import LogExpFunctions
import SpecialFunctions
using LinearAlgebra: dot, qr
using LogExpFunctions: logistic, log1pexp, logaddexp, xlogy, xlog1py
using SpecialFunctions: logbeta, loggamma
using Base.ScopedValues: ScopedValue, with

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
    SORT_REDUCTION
end

sortof(::Any) = SORT_POINT

# Open extension hooks for downstream modules (e.g. `MeasureTheory.Symbolic`)
tosym(x::SymTerm) = x
tosym(x) = x

function _contains_sym_core(x)::Bool
    x isa SymTerm && return true
    if x isa Tuple || x isa NamedTuple
        return any(_contains_sym_core, x)
    end
    return contains_ext_sym(x)
end
contains_ext_sym(_) = false

function tosym(t::Tuple)
    any(_contains_sym_core, t) || return t
    return TupleTerm(Any[tosym(e) for e in t])
end

function tosym(nt::NamedTuple{N}) where {N}
    any(_contains_sym_core, values(nt)) || return nt
    return NamedTupleTerm(N, Any[tosym(v) for v in values(nt)])
end

function sym_measure_pow end
sym_pow(a::SymTerm, b) = sortof(a) === SORT_MEASURE ? sym_measure_pow(a, b) : SymCall(Base.:^, Any[a, b])
eval_ext_term(t, _env::Dict) = t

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

@inline var_id(v::Variable)::UInt64 = getfield(v, :id)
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

A transparent mathematical binder `vars ↦ body`.
"""
struct Lambda <: SymTerm
    vars::Vector{Variable}
    body::Any

    Lambda(vars::Vector{Variable}, body) = new(vars, tosym(body))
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

    lets = Expr[:($(esc(s)) = $variable($(QuoteNode(s)))) for s in syms]
    vars_vec = Expr(:vect, [esc(s) for s in syms]...)
    return Expr(:let, Expr(:block, lets...), :($Lambda($vars_vec, $(esc(rhs)))))
end

"""
    Apply(fn, args::Vector{Any})

Symbolic application of a map or kernel `fn` to `args`.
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

function Base.show(io::IO, a::Apply)
    print(io, "Apply(", a.fn, ", [")
    join(io, a.args, ", ")
    print(io, "])")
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

struct GetField <: SymTerm
    obj::Any
    field::Symbol

    GetField(obj, field::Symbol) = new(tosym(obj), field)
end

symfield(obj, field::Symbol) = GetField(obj, field)
sortof(::GetField) = SORT_POINT
Base.show(io::IO, g::GetField) = print(io, g.obj, ".", g.field)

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

struct IfTerm <: SymTerm
    cond::Any
    then_branch::Any
    else_branch::Any

    IfTerm(c, t, e) = new(tosym(c), tosym(t), tosym(e))
end

sortof(t::IfTerm) = sortof(t.then_branch)
Base.show(io::IO, t::IfTerm) = print(io, "IfTerm(", t.cond, ", ", t.then_branch, ", ", t.else_branch, ")")

###############################################################################
# Structural `==`, `isequal`, and `hash` helper macro

_eq(a, b) = typeof(a) === typeof(b) && isequal(a, b)
_eq(a::SymTerm, b::SymTerm) = isequal(a, b)
function _eq(a::AbstractVector, b::AbstractVector)
    length(a) == length(b) || return false
    @inbounds for i in eachindex(a, b)
        _eq(a[i], b[i]) || return false
    end
    return true
end

function _h(x, h::UInt)::UInt
    if x isa AbstractVector
        acc = hash(length(x), h)
        for el in x
            acc = _h(el, acc)
        end
        return acc
    end
    return hash(x, h)
end

@generated function _struct_symterm_eq(a::T, b::T) where {T<:SymTerm}
    fnames = fieldnames(T)
    isempty(fnames) && return :(true)
    eq_exprs = [:(_eq(getfield(a, $(QuoteNode(f))), getfield(b, $(QuoteNode(f))))) for f in fnames]
    return foldr((x, y) -> :($x && $y), eq_exprs)
end

@generated function _struct_symterm_hash(x::T, h::UInt) where {T<:SymTerm}
    fnames = fieldnames(T)
    tag = hash(nameof(T), 0x53796d5465726d % UInt)
    return foldl((acc, f) -> :(_h(getfield(x, $(QuoteNode(f))), $acc)), fnames; init = :(xor(h, $tag)))
end

Base.isequal(a::T, b::T) where {T<:SymTerm} = _struct_symterm_eq(a, b)
Base.isequal(::SymTerm, ::SymTerm) = false
Base.isequal(::SymTerm, ::Number) = false
Base.isequal(::Number, ::SymTerm) = false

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
is_tracing() = _TRACING[]

_structural_eq(same::Bool, a, b) =
    same || !is_tracing() ? same : throw(SymbolicComparisonError(a, b))
Base.:(==)(a::SymTerm, b::SymTerm) = _structural_eq(isequal(a, b), a, b)
Base.:(==)(a::SymTerm, b::Number) = _structural_eq(false, a, b)
Base.:(==)(a::Number, b::SymTerm) = _structural_eq(false, a, b)
Base.hash(x::SymTerm, h::UInt) = _struct_symterm_hash(x, h)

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

Base.:^(a::SymTerm, b::SymTerm) = sym_pow(a, b)
Base.:^(a::SymTerm, b::Integer) = sym_pow(a, b)
Base.:^(a::SymTerm, b::Real) = sym_pow(a, b)
Base.:^(a::Number, b::SymTerm) = SymCall(Base.:^, Any[a, b])

for fn in (:exp, :log, :log1p, :expm1, :sqrt, :inv, :abs, :abs2, :max, :min)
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

# Symbolic predicate builders (keep `==` as structural equality on `SymTerm`!)
symeq(a, b) = SymCall(==, Any[a, b])
symgt(a, b) = SymCall(>, Any[a, b])
symge(a, b) = SymCall(>=, Any[a, b])
symlt(a, b) = SymCall(<, Any[a, b])
symle(a, b) = SymCall(<=, Any[a, b])
symand(a, b) = SymCall(&, Any[a, b])
symor(a, b) = SymCall(|, Any[a, b])
symin(a, b) = SymCall(Base.in, Any[a, b])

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

Base.length(a::SymTerm) = SymCall(Base.length, Any[a])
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
symgetindex(a, idx...) = GetIndex(a, collect(Any, idx))
Base.view(a::SymTerm, idx...) = SymCall(Base.view, Any[a, idx...])
symview(a, idx...) = SymCall(Base.view, Any[a, idx...])

###############################################################################
# `TermInterface.jl` v2 open protocol (`construct_term`)

TI.isexpr(::Variable) = false
TI.isexpr(::OpaqueMap) = false
TI.isexpr(::SymTerm) = true

TI.iscall(::Variable) = false
TI.iscall(::OpaqueMap) = false
TI.iscall(::SymTerm) = true

TI.operation(c::SymCall) = c.op
TI.arguments(c::SymCall) = c.args

TI.operation(::Lambda) = Lambda
TI.arguments(l::Lambda) = Any[Tuple(l.vars), l.body]

TI.operation(::Apply) = Apply
TI.arguments(a::Apply) = Any[a.fn, a.args...]

TI.operation(::LetTerm) = LetTerm
TI.arguments(lt::LetTerm) = Any[Tuple(lt.vars), lt.body, lt.rhss...]

TI.operation(::GetIndex) = GetIndex
TI.arguments(g::GetIndex) = Any[g.arr, g.indices...]

TI.operation(::GetField) = GetField
TI.arguments(g::GetField) = Any[g.obj, g.field]

TI.operation(::TupleTerm) = TupleTerm
TI.arguments(t::TupleTerm) = t.elems

TI.operation(::NamedTupleTerm) = NamedTupleTerm
TI.arguments(nt::NamedTupleTerm) = Any[nt.names, nt.vals...]

TI.operation(::IfTerm) = IfTerm
TI.arguments(t::IfTerm) = Any[t.cond, t.then_branch, t.else_branch]

TI.head(t::SymTerm) = TI.operation(t)
TI.children(t::SymTerm) = Any[TI.operation(t), TI.arguments(t)...]
TI.metadata(::SymTerm) = nothing

construct_term(op, args) = SymCall(op, collect(Any, args))
construct_term(::Type{Lambda}, args) = Lambda(Variable[v for v in args[1]], args[2])
construct_term(::Type{Apply}, args) = Apply(args[1], collect(Any, @view args[2:end]))
construct_term(::Type{LetTerm}, args) =
    LetTerm(Variable[v for v in args[1]], collect(Any, @view args[3:end]), args[2])
construct_term(::Type{GetIndex}, args) = GetIndex(args[1], collect(Any, @view args[2:end]))
construct_term(::Type{GetField}, args) = GetField(args[1], args[2]::Symbol)
construct_term(::Type{TupleTerm}, args) = TupleTerm(collect(Any, args))
construct_term(::Type{NamedTupleTerm}, args) =
    NamedTupleTerm(args[1]::Tuple{Vararg{Symbol}}, collect(Any, @view args[2:end]))
construct_term(::Type{IfTerm}, args) = IfTerm(args[1], args[2], args[3])

TI.maketerm(::Type{<:SymTerm}, op, args, _) = construct_term(op, args)

###############################################################################
# Free variables, capture-avoiding substitution, beta reduction, alpha canonicalization

"""
    freevars(term) -> Set{Variable}

Return the set of free mathematical `Variable`s occurring in `term`.
"""
function freevars(term)::Set{Variable}
    out = Set{Variable}()
    _collect_freevars!(out, term, Set{Variable}())
    return out
end

function _collect_freevars!(out::Set{Variable}, t, bound::Set{Variable})
    if t isa Variable
        t in bound || push!(out, t)
    elseif t isa Lambda
        inner_bound = union(bound, Set{Variable}(t.vars))
        _collect_freevars!(out, t.body, inner_bound)
    elseif t isa LetTerm
        cur_bound = copy(bound)
        for (v, rhs) in zip(t.vars, t.rhss)
            _collect_freevars!(out, rhs, cur_bound)
            push!(cur_bound, v)
        end
        _collect_freevars!(out, t.body, cur_bound)
    elseif t isa SymTerm && TI.isexpr(t)
        for a in TI.arguments(t)
            _collect_freevars!(out, a, bound)
        end
    elseif t isa Tuple || t isa NamedTuple
        for a in t
            _collect_freevars!(out, a, bound)
        end
    end
    return nothing
end

"""
    substitute(term, subs::AbstractDict{Variable,<:Any})
    substitute(term, pairs::Pair{Variable,<:Any}...)

Capture-avoiding substitution of free variables in `term`.
"""
function substitute(term, pairs::Pair{Variable,<:Any}...)
    isempty(pairs) && return term
    d = Dict{Variable,Any}(k => tosym(v) for (k, v) in pairs)
    return substitute(term, d)
end

function substitute(t, subs::AbstractDict{Variable,<:Any})
    isempty(subs) && return t
    if t isa Variable
        return get(subs, t, t)
    elseif t isa Lambda
        active = Dict{Variable,Any}()
        for (k, v) in subs
            k in t.vars || (active[k] = v)
        end
        isempty(active) && return t
        fv_body = freevars(t.body)
        any(k -> k in fv_body, keys(active)) || return t

        rhs_fvs = Set{Variable}()
        for (k, v) in active
            k in fv_body && union!(rhs_fvs, freevars(v))
        end

        new_vars = copy(t.vars)
        for (i, bv) in enumerate(new_vars)
            if bv in rhs_fvs
                fresh = variable(var_name(bv))
                new_vars[i] = fresh
                active[bv] = fresh
            end
        end
        return Lambda(new_vars, substitute(t.body, active))
    elseif t isa LetTerm
        active = Dict{Variable,Any}(k => v for (k, v) in subs)
        rhs_fvs = Set{Variable}()
        for (_, v) in active
            union!(rhs_fvs, freevars(v))
        end
        new_vars = Vector{Variable}(undef, length(t.vars))
        new_rhss = Vector{Any}(undef, length(t.rhss))
        for i in eachindex(t.vars)
            new_rhss[i] = substitute(t.rhss[i], active)
            bv = t.vars[i]
            delete!(active, bv)
            if bv in rhs_fvs
                fresh = variable(var_name(bv))
                new_vars[i] = fresh
                active[bv] = fresh
            else
                new_vars[i] = bv
            end
        end
        return LetTerm(new_vars, new_rhss, substitute(t.body, active))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        old_args = TI.arguments(t)
        changed = false
        new_args = Vector{Any}(undef, length(old_args))
        for i in eachindex(old_args)
            na = substitute(old_args[i], subs)
            changed |= (na !== old_args[i])
            new_args[i] = na
        end
        return changed ? construct_term(op, new_args) : t
    end
    return t
end

symrename(term, p::Pair{Variable,Variable}) = substitute(term, p)

"""
    beta_reduce(term)

Recursively reduce `Apply(Lambda(vars, body), args)` redexes via capture-avoiding
substitution.
"""
function beta_reduce(t)
    if t isa Apply
        fn = beta_reduce(t.fn)
        args = Any[beta_reduce(a) for a in t.args]
        if fn isa Lambda
            length(fn.vars) == length(args) ||
                throw(ArgumentError("Lambda arity mismatch: expected $(length(fn.vars)), got $(length(args))"))
            subs = Dict{Variable,Any}(v => a for (v, a) in zip(fn.vars, args))
            return beta_reduce(substitute(fn.body, subs))
        end
        return Apply(fn, args)
    elseif t isa Lambda
        return Lambda(t.vars, beta_reduce(t.body))
    elseif t isa LetTerm
        return LetTerm(t.vars, Any[beta_reduce(r) for r in t.rhss], beta_reduce(t.body))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        new_args = Any[beta_reduce(a) for a in TI.arguments(t)]
        return construct_term(op, new_args)
    end
    return t
end

function _next_canon_var!(counter::Base.RefValue{UInt64}, forbidden_ids::Set{UInt64})::Variable
    while true
        counter[] += UInt64(1)
        k = counter[]
        cid = _CANON_TAG | k
        if !(cid in forbidden_ids)
            return Variable(cid, Symbol(:_b, k))
        end
    end
end

"""
    alphacanonicalize(term)

Renumber all bound `Variable`s deterministically in a dedicated `_CANON_TAG` namespace
while skipping any `Variable` occurring free in `term`.
- Idempotent: `alphacanonicalize(alphacanonicalize(t)) == alphacanonicalize(t)`
- Capture-proof on subterms containing free outer canonical binders
- Distinguishes nested binder roles (`Σ_i Σ_j f(i, j) != Σ_i Σ_j f(j, i)`)
"""
function alphacanonicalize(term)
    fvs = freevars(term)
    forbidden = Set{UInt64}(var_id(v) for v in fvs)
    counter = Ref{UInt64}(0)
    return _alpha_walk(term, Dict{Variable,Variable}(), counter, forbidden)
end

function _alpha_walk(
    t,
    env::Dict{Variable,Variable},
    counter::Base.RefValue{UInt64},
    forbidden::Set{UInt64},
)
    if t isa Variable
        return get(env, t, t)
    elseif t isa Lambda
        inner_env = copy(env)
        canon_vars = Vector{Variable}(undef, length(t.vars))
        for (i, bv) in enumerate(t.vars)
            cv = _next_canon_var!(counter, forbidden)
            canon_vars[i] = cv
            inner_env[bv] = cv
        end
        return Lambda(canon_vars, _alpha_walk(t.body, inner_env, counter, forbidden))
    elseif t isa LetTerm
        cur_env = copy(env)
        canon_vars = Vector{Variable}(undef, length(t.vars))
        canon_rhss = Vector{Any}(undef, length(t.rhss))
        for i in eachindex(t.vars)
            canon_rhss[i] = _alpha_walk(t.rhss[i], cur_env, counter, forbidden)
            cv = _next_canon_var!(counter, forbidden)
            canon_vars[i] = cv
            cur_env[t.vars[i]] = cv
        end
        return LetTerm(canon_vars, canon_rhss, _alpha_walk(t.body, cur_env, counter, forbidden))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        new_args = Any[_alpha_walk(a, env, counter, forbidden) for a in TI.arguments(t)]
        return construct_term(op, new_args)
    end
    return t
end

"""
    alphaequiv(a, b) -> Bool

Return `true` iff `a` and `b` are equal up to alpha-renaming of bound variables.
"""
alphaequiv(a, b)::Bool = alphacanonicalize(tosym(a)) == alphacanonicalize(tosym(b))
