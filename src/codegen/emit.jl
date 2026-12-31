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

# Two arrays with equal contents may later be edited independently. Preserve
# their identity both in the e-graph and in the serialized expression used
# by RuntimeGeneratedFunctions as its cache key, even with optimize=false.
struct ArrayLiteral{A}
    id::UInt
    value::A
end
ArrayLiteral(a) = ArrayLiteral(objectid(a), a)
_array_value(a::ArrayLiteral) = a.value
_capture_arrays(x) = rebuild(_capture_arrays, x)
_capture_arrays(a::AbstractArray) = isbits(a) ? a : SymCall(_array_value, Any[ArrayLiteral(a)])

_emit(x, _, _) = _literal(x)
_emit(a::AbstractArray, _, _) = isbits(a) ? _literal(a) : Expr(:call, _array_value, QuoteNode(ArrayLiteral(a)))
_literal(x::Union{Number,Function,Type,AbstractString}) = x
_literal(x) = QuoteNode(x)
_emit(v::Variable, names, _) = _lookup(names, v)
_emit(m::OpaqueMap, _, _) = _literal(m.f)
_emit(t::IfTerm, names, counter) =
    Expr(:if, _emit(t.cond, names, counter), _emit(t.then_branch, names, counter), _emit(t.else_branch, names, counter))
function _emit(t::LetTerm, names, counter)
    names = copy(names)
    block = Expr(:block)
    for (v, rhs) in zip(t.vars, t.rhss)
        code = _emit(rhs, names, counter)
        names[v] = _new_name(counter)
        push!(block.args, :($(names[v]) = $code))
    end
    push!(block.args, _emit(t.body, names, counter))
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
