# Mathematical binders (`Lambda`, `@λ`), function application (`Apply`),
# and black-box measurable maps (`OpaqueMap`).

"""
    Lambda(vars::Vector{Variable}, body)

A transparent mathematical binder `vars ↦ body`, used for measurable maps,
potentials, and Markov/transition kernels (`x ↦ K(x)`).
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

A measurable map or kernel wrapped around an opaque Julia callable `f`.
Remains a valid mathematical object while inhibiting only rewrites that
require inspecting `f`'s internal expression tree.
"""
struct OpaqueMap{F} <: SymTerm
    f::F
    name::Symbol
end

OpaqueMap(f) = OpaqueMap(f, f isa Function ? nameof(f) : :opaque)

sortof(::OpaqueMap) = SORT_MAP

Base.:(==)(a::OpaqueMap, b::OpaqueMap) = a.f === b.f && a.name === b.name
Base.isequal(a::OpaqueMap, b::OpaqueMap) = a.f === b.f && a.name === b.name
Base.hash(m::OpaqueMap, h::UInt) = hash(objectid(m.f), hash(m.name, xor(h, 0x4f706171 % UInt)))

Base.show(io::IO, m::OpaqueMap) = print(io, "OpaqueMap(", m.name, ")")

(l::Lambda)(args...) = Apply(l, collect(Any, args))
(m::OpaqueMap)(args...) = Apply(m, collect(Any, args))
