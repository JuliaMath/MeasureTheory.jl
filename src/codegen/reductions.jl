# Reductions and tables as symbolic terms, and the interpreter for terms.

"""
    Reduction(monoid, domain, map)

`map(i)` combined over `i ∈ domain`. An index that occurs twice in `domain` counts twice:
`Sum([1, 1, 2], f) == 2 * f(1) + f(2)`.
"""
struct Reduction <: SymTerm
    monoid::AbstractMonoid
    domain::Any
    map::Any
    Reduction(m::AbstractMonoid, domain, map) = new(m, tosym(domain), tosym(map))
end

# Constructors that take `(domain, @λ i -> body)` or `(i::Variable, domain, body)`
for (name, monoid, meaning) in (
    (:Sum, SumMonoid, "The sum of `body`"),
    (:Prod, ProdMonoid, "The product of `body`"),
    (:Maximum, MaxMonoid, "The largest value of `body`"),
    (:Minimum, MinMonoid, "The smallest value of `body`"),
    (:LogSumExp, LogSumExpMonoid, "The logarithm of the sum of `exp(body)`"),
    (:AllTrue, AllTrueMonoid, "Whether `body` is true"),
    (:SumLog, SumLogMonoid, "The sum of `log(body)`"),
    (:WelfordSummary, WelfordMonoid, "The number, mean and squared deviations of the values of `body`"),
)
    doc = """
        $name(domain, @λ i -> body)
        $name(i::Variable, domain, body)

    $meaning for all `i ∈ domain`. This is a [`Reduction`](@ref).
    """
    @eval @doc $doc $name(domain, fn) = Reduction($monoid(), domain, fn)
    @eval $name(i::Variable, domain, body) = Reduction($monoid(), domain, Lambda(i, body))
    @eval reduction_name(::$monoid) = $(string(name))
end
reduction_name(m::AbstractMonoid) = "Reduction{$m}"

Base.show(io::IO, r::Reduction) = print(io, reduction_name(r.monoid), "(", r.domain, ", ", r.map, ")")

"""
    GuardedReduction(monoids::Tuple, domain, guard, body)

Several reductions of the tuple `body(i)` in one pass that stops at the first `i` for which
`guard(i)` is false. See `reduce_guarded`.
"""
struct GuardedReduction <: SymTerm
    monoids::Tuple{Vararg{AbstractMonoid}}
    domain::Any
    guard_map::Any
    body_map::Any
    GuardedReduction(ms::Tuple{Vararg{AbstractMonoid}}, domain, guard, body) =
        new(ms, tosym(domain), tosym(guard), tosym(body))
end

"""
    Tabulate(domain, map)
    Tabulate(domains::Tuple, map)

The array of `map(j...)` for `j` in the product of the domains.
"""
struct Tabulate <: SymTerm
    domains::Vector{Any}
    map::Any
    Tabulate(domains::Tuple, map) = new(Any[tosym(d) for d in domains], tosym(map))
end
Tabulate(domain, map) = Tabulate((domain,), map)
TI.arguments(t::Tabulate) = Any[t.domains..., t.map]
construct_term(::Type{Tabulate}, args) = Tabulate(Tuple(args[1:(end - 1)]), args[end])

###############################################################################
# The value of a term
#
# `runtime(t) = (f, args)` says that the value of `t` is `f` of the values of `args`. The
# interpreter below and the code generator both use it, so they can't disagree. Terms that
# bind variables or evaluate only some of their arguments have methods of their own.

runtime(t::SymTerm) = throw(ArgumentError("`$t` has no value that could be computed"))
runtime(t::SymCall) = _runtime_call(t.op, t.args)
_runtime_call(op, args) = (op, args)
_runtime_call(::typeof(l2_qr_eval_ssq), args) = (identity, Any[least_squares_term(args...)])
runtime(t::GetIndex) = (getindex, Any[t.arr, t.indices...])
runtime(t::GetField) = (getproperty, Any[t.obj, t.field])
runtime(t::TupleTerm) = (tuple, t.elems)
runtime(t::NamedTupleTerm) = (WithNames{t.names}(), t.vals)
runtime(t::Apply) = (_apply, Any[t.fn, t.args...])
runtime(t::Reduction) = (reduce_over, TI.arguments(t))
runtime(t::GuardedReduction) = (reduce_guarded, TI.arguments(t))
runtime(t::Tabulate) = (tabulate, Any[t.map, t.domains...])

"The value of [`l2_qr_eval_ssq`](@ref) as loops over the rows and columns of the triangular factor"
function least_squares_term(S, s, θ...)
    summary, scale, k = variable(:S), variable(:s), variable(:k)
    row = GetIndex(GetField(summary, :projection), Any[k])
    magnitude = 0.0
    offset = 0      # columns before the current block
    for (b, coef) in enumerate(θ)
        element(c) = GetIndex(GetField(summary, :triangle), Any[offset + c, k])
        norm(c) = GetIndex(GetField(summary, :column_norms), Any[offset + c])
        if coef isa Lambda
            J, c = GetIndex(GetField(summary, :axes), Any[b]), variable(:c)
            # A row is zero before the diagonal
            nonzero = SymCall(clamp, Any[k - offset, 1, length(J)]):length(J)
            θc = SymCall(wide, Any[beta_reduce(Apply(coef, GetIndex(J, Any[c])))])
            row += Sum(c, SymCall(NonEmpty, Any[nonzero]), element(c) * θc)
            magnitude += Sum(c, SymCall(NonEmpty, Any[1:length(J)]), norm(c) * abs(θc))
            offset += length(J)
        else
            θc = SymCall(wide, Any[coef])
            row += element(1) * θc
            magnitude += norm(1) * abs(θc)
            offset += 1
        end
    end
    scaled_square(r) = SymCall(checked_pow, Any[SymCall(checked_div, Any[r, scale]), 2])
    rows = SymCall(NonEmpty, Any[SymCall(eachindex, Any[GetField(summary, :projection)])])
    total = scaled_square(GetField(summary, :rest)) + Sum(k, rows, scaled_square(row))
    return LetTerm([summary => S, scale => s], SymCall(_checked_ssq, Any[total, scale, magnitude]))
end

struct WithNames{names} end
(::WithNames{names})(xs...) where {names} = NamedTuple{names}(xs)
_apply(f::F, args...) where {F} = f(args...)

"""
    eval_scalar(term, env = Dict{Variable,Any}(); kwargs...)

The value of `term`, computed exactly as it is written. Values of free variables are given by
variable in `env`, or by name as keyword arguments.
"""
function eval_scalar(raw_term, env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)
    term = tosym(raw_term)
    full_env = Dict{Variable,Any}(env)
    free = isempty(kwargs) ? Variable[] : ordered_freevars(term)
    for (name, value) in kwargs
        named = filter(v -> var_name(v) === name, free)
        length(named) > 1 && throw(ArgumentError("`$name` is the name of several variables; pass `Variable => value`"))
        foreach(v -> full_env[v] = value, named)
    end
    return _eval(term, full_env)
end

_lookup(env, v::Variable) = get(() -> throw(ArgumentError("No value for variable `$v`")), env, v)

_eval(x, _) = x
_eval(v::Variable, env) = _lookup(env, v)
_eval(m::OpaqueMap, _) = m.f
_eval(l::Lambda, env) = InterpretedLambda(l, copy(env))
_eval(t::IfTerm, env) = _eval(_eval(t.cond, env) ? t.then_branch : t.else_branch, env)
function _eval(t::LetTerm, env)
    inner = copy(env)
    for (v, rhs) in zip(t.vars, t.rhss)
        inner[v] = _eval(rhs, inner)
    end
    return _eval(t.body, inner)
end
function _eval(t::SymTerm, env)
    f, args = runtime(t)
    return f(Any[_eval(a, env) for a in args]...)
end

struct InterpretedLambda <: Function
    lambda::Lambda
    env::Dict{Variable,Any}
end
function (f::InterpretedLambda)(args...)
    length(args) == length(f.lambda.vars) ||
        throw(ArgumentError("Expected $(length(f.lambda.vars)) arguments, got $(length(args))"))
    env = copy(f.env)
    foreach((v, a) -> env[v] = a, f.lambda.vars, args)
    return _eval(f.lambda.body, env)
end
