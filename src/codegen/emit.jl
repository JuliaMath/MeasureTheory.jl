# Julia code for terms

"""
    Closure(f, captures)

The value of a [`Lambda`](@ref) in generated code: `f` is compiled from its body, and takes
the values of the free variables as a tuple. Runtime generated functions can't contain
ordinary closures.
"""
struct Closure{F,C<:Tuple} <: Function
    f::F
    captures::C
end
@inline (c::Closure{F,C})(args::Vararg{Any,N}) where {F,C,N} = c.f(c.captures, args...)

"""
    emit_julia_expr(term, names::Dict{Variable,Any}) -> Expr

A Julia expression for the value of `term`, given an expression for each free variable. It
calls the same functions as [`eval_scalar`](@ref).
"""
emit_julia_expr(term, names::Dict{Variable,Any}) = _emit(tosym(term), names, Ref(0))

# Names are numbered, not `gensym`ed, so equal terms give equal code, which is compiled once
_new_name(counter) = Symbol("#", counter[] += 1)

# Equal arrays can change independently, even when they are inside a tuple
# or a closure. Keep the identity of a captured value in both the e-graph
# and the serialized expression used as a RuntimeGeneratedFunctions cache
# key. The latter matters even when optimization is turned off.
struct CapturedLiteral{T}
    id::UInt
    value::T
end
CapturedLiteral(x) = CapturedLiteral(objectid(x), x)
_captured_value(x::CapturedLiteral) = x.value

_needs_identity(x) = !isbits(x) && !(x isa Union{Symbol,Type,AbstractString,Variable})
_needs_identity(xs::Union{Tuple,NamedTuple}) = any(_needs_identity, xs)
_capture_literals(x) = _needs_identity(x) ? SymCall(_captured_value, Any[CapturedLiteral(x)]) : x
_capture_literals(t::SymTerm) = rebuild(_capture_literals, t)
_capture_literals(t::SymCall) = _needs_identity(t.op) ?
    Apply(_capture_literals(t.op), map(_capture_literals, t.args)) : rebuild(_capture_literals, t)

_emit(x, _, _) = _literal(x)
_literal(x::CapturedLiteral) = QuoteNode(x)
function _literal(x)
    _needs_identity(x) && return Expr(:call, _captured_value, QuoteNode(CapturedLiteral(x)))
    return x isa Union{Number,Function,Type,AbstractString} ? x : QuoteNode(x)
end
_emit(v::Variable, names, _) = _lookup(names, v)
_emit(m::OpaqueMap, _, _) = _literal(m.f)
_emit(t::IfTerm, names, counter) =
    Expr(:if, _emit(t.cond, names, counter), _emit(t.then_branch, names, counter), _emit(t.else_branch, names, counter))
_emit(t::LetTerm, names, counter) =
    _emit_bindings(t.vars, t.rhss, t.body, names, counter; sequential = true)
function _emit(t::Apply, names, counter)
    l = t.fn
    l isa Lambda && length(l.vars) == length(t.args) ||
        return invoke(_emit, Tuple{SymTerm,Any,Any}, t, names, counter)
    # The unoptimized definition can contain direct calls. Nesting generated
    # functions here can defeat inference even for a two-argument subtraction.
    # Emit every argument once in the caller's scope, including unused ones.
    return _emit_bindings(l.vars, t.args, l.body, names, counter; sequential = false)
end
function _emit_bindings(vars, rhss, body, names, counter; sequential)
    inner = copy(names)
    block = Expr(:block)
    for (v, rhs) in zip(vars, rhss)
        code = _emit(rhs, sequential ? inner : names, counter)
        inner[v] = _new_name(counter)
        push!(block.args, :($(inner[v]) = $code))
    end
    push!(block.args, _emit(body, inner, counter))
    return block
end
function _emit(t::SymTerm, names, counter)
    f, args = runtime(t)
    return Expr(:call, _literal(f), Any[_emit(a, names, counter) for a in args]...)
end
# Loops go directly in the code, rather than taking a function
_emit(t::Reduction, names, counter) = _emit_loop(t, t.map, names, counter)
_emit_loop(t, _, names, counter) = invoke(_emit, Tuple{SymTerm,Any,Any}, t, names, counter)
function _emit_loop(t, l::Lambda, names, counter)
    domain, i = _emit(t.domain, names, counter), _new_name(counter)
    body = _emit(l.body, merge(names, Dict(only(l.vars) => i)), counter)
    return loop_code(typeof(t.monoid), t.monoid, domain, i, body)
end
function _emit(l::Lambda, names, _)
    captured = ordered_freevars(l)
    f = compile_function([captured, l.vars...], l.body)
    return :($Closure($f, ($(Any[_lookup(names, v) for v in captured]...),)))
end

"""
    compile_function(arguments, body)

Compile `body` as a function. Each argument is a [`Variable`](@ref), or a vector of them for an
argument that is a tuple of their values.
"""
function compile_function(arguments, body)
    names, counter = Dict{Variable,Any}(), Ref(0)
    code = Expr(:block)
    args = map(a -> _bind_argument!(code, names, counter, a), arguments)
    push!(code.args, _emit(body, names, counter))
    mod = @__MODULE__
    f = RuntimeGeneratedFunctions.RuntimeGeneratedFunction(
        mod, mod, Expr(:->, Expr(:tuple, args...), code); opaque_closures = false,
    )
    return RuntimeGeneratedFunctions.drop_expr(f)
end

_bind_argument!(_, names, counter, v::Variable) = names[v] = _new_name(counter)
function _bind_argument!(code, names, counter, vars::Vector{Variable})
    tuple = _new_name(counter)
    for (k, v) in enumerate(vars)
        names[v] = _new_name(counter)
        push!(code.args, :($(names[v]) = $tuple[$k]))
    end
    return tuple
end
