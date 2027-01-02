# Rewriting a sum over data as summaries of the data and functions of the parameters.
#
# Everything here is a function from terms to equal terms, in the sense explained in
# `numeric.jl`: where the result is finite, it is the value of the original up to rounding.

###############################################################################
# Constant folding

_is_number(x) = x isa Number

"""
    fold_scalar_constants(term)

Compute the calls in `term` whose arguments are all literals, and take the branch of a condition that
is known. Nothing else is simplified: `x + 0` can have another type than `x`, and `x * 0` is NaN for
`x = Inf`.
"""
fold_scalar_constants(t) = _fold(rebuild(fold_scalar_constants, t))

_fold(t) = t
_fold(t::IfTerm) = t.cond isa Bool ? (t.cond ? t.then_branch : t.else_branch) : t
_field_projection(_, _) = nothing
function _field_projection(obj::NamedTupleTerm, field)
    k = findfirst(==(field), obj.names)
    return k === nothing ? nothing : _projection(obj.vals, k)
end
function _projection(values, k)
    k isa Bool && return nothing
    1 <= k <= length(values) || return nothing
    all(i -> i == k || is_discardable(values[i]), eachindex(values)) || return nothing
    return values[k]
end
function _fold(t::SymCall)
    never_throws(t.op) && all(_is_number, t.args) || return _fold_call(t.op, t.args, t)
    x = total(t.op)(t.args...)
    return isfinite(x) ? x : t
end
_fold_call(_, _, t) = t
function _fold_call(::typeof(&), args, t)
    false in args && return false
    rest = filter(a -> a !== true, args)
    return length(rest) == length(args) ? t : isempty(rest) ? true : length(rest) == 1 ? only(rest) : SymCall(&, rest)
end

_is(x, n) = x isa Number && x == n

"""
    fold_float_arithmetic(term)

[`fold_scalar_constants`](@ref) for a term whose variables all stand for floating point numbers. There,
adding zero and multiplying by one doesn't change the type, so these can be dropped.
"""
fold_float_arithmetic(t) = _drop_neutral(rebuild(fold_float_arithmetic, t))
_drop_neutral(t) = _fold(t)
function _drop_neutral(t::SymCall)
    folded = _fold(t)
    return folded === t ? _without_neutral(t, t.op, t.args...) : folded
end
_without_neutral(t, _, _...) = t
_without_neutral(t, ::typeof(+), a, b) = _is(a, 0) ? b : _is(b, 0) ? a : t
_without_neutral(_, ::typeof(-), a) = _negated(a)
_without_neutral(t, ::typeof(-), a, b) = _is(a, 0) ? _negated(b) : _is(b, 0) ? a : t
_without_neutral(t, ::Union{typeof(*),typeof(checked_mul)}, a, b) =
    _is(a, 1) ? b : _is(b, 1) ? a : _is(a, -1) ? _negated(b) : _is(b, -1) ? _negated(a) : t
_without_neutral(t, ::Union{typeof(/),typeof(checked_div)}, a, b) = _is(b, 1) ? a : t
_negated(x) = -x
_negated(x::SymCall) = x.op === (-) && length(x.args) == 1 ? x.args[1] : SymCall(-, Any[x])

# The arithmetic of rewrites. The arguments are literals or floating point numbers.
_call(op, args...) = _drop_neutral(SymCall(op, collect(Any, args)))

###############################################################################
# Which terms are floating point numbers

# These give an integer for integers, and all others that `never_throws` allows a floating point number
const _KeepsIntegers = Union{
    typeof(+),typeof(-),typeof(*),typeof(^),typeof(abs),typeof(abs2),typeof(min),typeof(max),
}

"Whether `t` is certainly not an integer"
is_inexact(_) = false
is_inexact(::AbstractFloat) = true
is_inexact(t::SymCall) = never_throws(t.op) && (!(t.op isa _KeepsIntegers) || any(is_inexact, t.args))
is_inexact(t::IfTerm) = is_inexact(t.then_branch) && is_inexact(t.else_branch)
is_inexact(t::Reduction) = t.monoid isa SumMonoid && t.map isa Lambda && is_inexact(t.map.body)

"Whether `t` is certainly a floating point number in at least double precision"
is_wide(_) = false
is_wide(::Float64) = true
is_wide(t::SymCall) = never_throws(t.op) &&
    (t.op isa Union{typeof(wide),typeof(checked_mul),typeof(checked_div),typeof(checked_pow)} ||
     any(is_wide, t.args) && all(a -> is_wide(a) || _is_number(a), t.args))
is_wide(t::IfTerm) = is_wide(t.then_branch) && is_wide(t.else_branch)
is_wide(t::Reduction) = t.monoid isa SumMonoid && t.map isa Lambda && is_wide(t.map.body)

"The term for [`wide`](@ref) or [`inexact`](@ref) of `t`, or `t` itself where it makes no difference"
wide_term(t) = is_wide(t) ? t : _fold(SymCall(wide, Any[t]))
inexact_term(t) = is_inexact(t) ? t : SymCall(inexact, Any[t])
_length(D) = wide_term(SymCall(length, Any[D]))

###############################################################################
# Linear algebra as sums

"""
    desugar(term)

`dot(u, v)`, `X[i, :]' * β`, or an element of `X * β` or of a broadcast over it, as a
[`Sum`](@ref), so that the sum over `j` can be exchanged with a sum over the rows. Returns
`nothing` for other terms. The sum is NaN if both arrays have integers, since then the
original is an integer of the same type.
"""
desugar(_) = nothing
desugar(t::SymCall) = _desugar_call(t.op, t.args...)
desugar(t::GetIndex) = length(t.indices) == 1 ? _element(t.arr, t.indices[1]) : nothing
_desugar_call(_, _...) = nothing
_desugar_call(::typeof(dot), u, v) = _row(u) === nothing && _row(v) !== nothing ? _dot_as_sum(v, u) : _dot_as_sum(u, v)
_desugar_call(::typeof(*), u::SymCall, v) = u.op === adjoint && _row(only(u.args)) !== nothing ? _dot_as_sum(only(u.args), v) : nothing

_dot_as_sum(u, v) = _row_times(_elements(_row(u), u)..., v)

# `(X, i)` for `X[i, :]` or a view of it
_row(_) = nothing
_row(u::GetIndex) = _row(u.arr, u.indices...)
_row(u::SymCall) = u.op === view ? _row(u.args...) : nothing
_row(X, i, ::Colon) = (X, i)
_row(_, _, _...) = nothing

# The domain of a vector, and its elements as a function
_elements((X, i)::Tuple, _) = SymCall(axes, Any[X, 2]), j -> GetIndex(X, Any[i, j])
_elements(::Nothing, u) = SymCall(eachindex, Any[u]), j -> GetIndex(u, Any[j])

function _row_times(axis, element, v)
    j = variable(:j)
    return Sum(j, axis, inexact_term(element(j) * GetIndex(SymCall(matched, Any[v, axis]), Any[j])))
end

# Element `i` of an array expression, or `nothing` if it isn't one that is understood. A
# broadcast may have only one array argument: others could have a different shape.
_element(_, _) = nothing
_element(t::SymCall, i) = _element_of(t.op, t.args, i)
_element_of(_, _, _) = nothing
function _element_of(::typeof(*), args, i)
    length(args) == 2 && all(a -> a isa Variable, args) || return nothing
    X, β = args
    return _row_times(SymCall(axes, Any[X, 2]), j -> GetIndex(X, Any[i, j]), β)
end
_element_of(::typeof(Base.Broadcast.materialize), (t,), i) = _element(t, i)
function _element_of(::typeof(Base.Broadcast.broadcasted), (f, args...), i)
    count(!_is_number, args) == 1 || return nothing
    elements = Any[_is_number(a) ? a : _element(a, i) for a in args]
    return nothing in elements ? nothing : SymCall(f, elements)
end

"""
    scalar_broadcasts(term)

`term` with an element of a broadcast over an array and other arguments, as in `(α .+ X * β)[i]`,
written as the function of the elements, `α + (X * β)[i]`. That is only true if the other
arguments are numbers, which becomes a condition: the result is `IfTerm(condition, rewritten, -Inf)`,
where `-Inf` means that the definition is evaluated instead (see [`is_fallback`](@ref)).
"""
function scalar_broadcasts(t)
    guards = Any[]
    rewritten = _scalar_broadcasts!(guards, t, Variable[])
    return isempty(guards) ? t : IfTerm(foldl(symand, guards), rewritten, -Inf)
end

_scalar_broadcasts!(_, t, _) = t
function _scalar_broadcasts!(guards, t::SymTerm, bound)
    TI.isexpr(t) || return t
    inner = t isa Union{Lambda,LetTerm} ? vcat(bound, t.vars) : bound
    t = rebuild(a -> _scalar_broadcasts!(guards, a, inner), t)
    t isa GetIndex && length(t.indices) == 1 || return t
    found = _broadcast_element(t.arr, only(t.indices))
    found === nothing && return t
    element, scalars = found
    # The conditions are checked once, so they can't depend on a loop variable. Without
    # them, linear summaries can use `desugar` directly.
    (isempty(scalars) || any(s -> !isdisjoint(freevars(s), bound), scalars)) && return t
    for s in scalars
        g = SymCall(isa, Any[s, Number])
        g in guards || push!(guards, g)
    end
    return element
end

# `(element, scalars)` for element `i` of a broadcast with one array argument, or `nothing`. An
# array is another broadcast or one that `_element` understands. The other arguments that aren't
# numbers are the `scalars`.
_broadcast_element(_, _) = nothing
_broadcast_element(t::SymCall, i) = _broadcast_element(t.op, t.args, i)
_broadcast_element(_, _, _) = nothing
_broadcast_element(::typeof(Base.Broadcast.materialize), (t,), i) = _broadcast_element(t, i)
function _broadcast_element(::typeof(Base.Broadcast.broadcasted), (f, args...), i)
    elements, scalars, arrays = Any[], Any[], 0
    for a in args
        found = _is_number(a) ? nothing : _array_element(a, i)
        if found === nothing
            push!(elements, a)
            _is_number(a) || push!(scalars, a)
        else
            push!(elements, first(found))
            append!(scalars, last(found))
            arrays += 1
        end
    end
    return arrays == 1 ? (SymCall(f, elements), scalars) : nothing
end
function _array_element(a, i)
    found = _broadcast_element(a, i)
    found === nothing || return found
    return _element(a, i) === nothing ? nothing : (GetIndex(a, Any[i]), Any[])
end

###############################################################################
# Separation of variables

"""
    Part(coef, data, atom, axis)

The product `coef * data(i) * atom(i)` in a sum over `i`: `coef` does not depend on `i`, `data`
depends only on `i` and data, and `atom` is anything else, or `nothing`. If `axis` is a pair
`j => J`, the part is the sum of `coef(j) * data(i, j)` over `j ∈ J`. Such a part has no atom, because
its loop over `j` would then have to stay within the loop over `i`.

All three are 1 or terms for floating point numbers, whatever the types in the original term are.
"""
struct Part
    coef::Any
    data::Any
    atom::Any
    axis::Union{Nothing,Pair{Variable,Any}}

    function Part(coef, data, atom = nothing, axis = nothing)
        atom === nothing || axis === nothing || throw(ArgumentError("A sum over $axis can't be moved out of a loop with `$atom`"))
        return new(coef, data, atom, axis)
    end
end
_atom(t) = [Part(1, 1, inexact_term(t), nothing)]

is_separated(p::Part) = p.atom === nothing
_is_monomial(parts) = length(parts) == 1 && is_separated(parts[1]) && parts[1].axis === nothing

"""
    LoopScope(i, isdata, indices)

Where terms are being separated: in a loop over `i`, and inner loops over `indices`.
`isdata(v)` tells whether the value of a free variable `v` is known before evaluation.
"""
struct LoopScope{F}
    i::Variable
    isdata::F
    indices::Vector{Variable}
end
LoopScope(i, isdata) = LoopScope(i, isdata, Variable[])
within(scope::LoopScope, j::Variable) = LoopScope(scope.i, scope.isdata, vcat(scope.indices, j))
is_known(t, scope) = all(v -> v == scope.i || v in scope.indices || scope.isdata(v), ordered_freevars(t))

"""
    separate(term, scope::LoopScope) -> Vector{Part}

`term` as a sum of [`Part`](@ref)s.
"""
function separate(t, scope::LoopScope)
    known = is_known(t, scope)
    scope.i in ordered_freevars(t) || return [Part(known ? wide_term(t) : inexact_term(t), 1)]
    return known ? [Part(1, wide_term(t))] : _separate(t, scope)
end

_separate(t, _) = _atom(t)
_separate(t::GetIndex, scope) = _separate_desugared(t, scope)
_separate(t::SymCall, scope) = _separate_call(t.op, t.args, t, scope)

function _separate_desugared(t, scope)
    sum = desugar(t)
    parts = sum === nothing ? _atom(t) : separate(sum, scope)
    return all(is_separated, parts) ? parts : _atom(t)
end

function _separate(t::IfTerm, scope)
    is_known(t.cond, scope) || return _atom(t)
    # Coefficients are computed whether or not the condition ever holds
    isempty(symdiff(_may_throw(t.then_branch, scope), _may_throw(t.else_branch, scope))) || return _atom(t)
    parts = Part[]
    for (branch, keep) in ((t.then_branch, d -> IfTerm(t.cond, d, 0.0)), (t.else_branch, d -> IfTerm(t.cond, 0.0, d)))
        # The other branch can be a floating point number where this one is an integer, which matters
        # for what is done with the result
        maybe_integer = is_known(branch, scope) && !_is_number(branch)
        for p in separate(maybe_integer ? inexact_term(branch) : branch, scope)
            is_separated(p) && p.axis === nothing || return _atom(t)
            _is(p.coef, 0) || push!(parts, Part(p.coef, keep(wide_term(p.data))))
        end
    end
    return parts
end

# The largest subterms that depend on parameters and can't be computed for arbitrary numbers
_may_throw(_, _) = Any[]
_may_throw(::Variable, _) = Any[]
_may_throw(t::SymTerm, scope) = is_known(t, scope) ? Any[] :
    t isa SymCall && never_throws(t.op) ? unique!(mapreduce(a -> _may_throw(a, scope), vcat, t.args; init = Any[])) : Any[t]

function _separate(t::Reduction, scope)
    j = t.map isa Lambda && t.monoid isa SumMonoid ? only(t.map.vars) : nothing
    # Exchanging the sums needs a domain that is known, and the same for every `i`
    j !== nothing && all(scope.isdata, ordered_freevars(t.domain)) || return _atom(t)
    parts = map(p -> _sum_over_axis(p, j, t.domain), separate(t.map.body, within(scope, j)))
    return nothing in parts ? _atom(t) : parts
end

function _sum_over_axis(p::Part, j, J)
    is_separated(p) && p.axis === nothing || return nothing
    j_in_coef, j_in_data = j in freevars(p.coef), j in freevars(p.data)
    j_in_coef && j_in_data && return Part(p.coef, p.data, nothing, j => J)
    j_in_coef && return Part(Sum(j, J, p.coef), p.data)
    j_in_data && return Part(p.coef, Sum(j, J, p.data))
    return Part(_call(checked_mul, _length(J), p.coef), p.data)
end

_separate_call(_, _, t, _) = _atom(t)
# The parts are floating point numbers anyway
function _separate_call(::Union{typeof(wide),typeof(inexact)}, (a,), t, scope)
    parts = separate(a, scope)
    return length(parts) == 1 && isequal(parts[1].atom, inexact_term(a)) ? _atom(t) : parts
end
_separate_call(::typeof(dot), _, t, scope) = _separate_desugared(t, scope)
_separate_call(::typeof(+), args, _, scope) = mapreduce(a -> separate(a, scope), vcat, args)
function _separate_call(::typeof(-), args, _, scope)
    negated = map(p -> Part(_call(-, p.coef), p.data, p.atom, p.axis), separate(last(args), scope))
    return length(args) == 1 ? negated : vcat(separate(args[1], scope), negated)
end

function _separate_call(::typeof(*), args, t, scope)
    desugar(t) === nothing || return _separate_desugared(t, scope)
    products = foldl((as, bs) -> _times(as, bs), Any[separate(a, scope) for a in args])
    return something(products, _atom(t))
end
# Only a single term is distributed. Expanding `(a + b) * (c + d)` would create terms that
# are larger than the product, and cancel.
_data_product(a, b) = _call(checked_mul, a, b)
_times(::Nothing, _, product = _data_product) = nothing
function _times(as, bs, product = _data_product)
    length(as) == 1 || length(bs) == 1 || return nothing
    products = Any[_times(a, b, product) for a in as for b in bs]
    return nothing in products ? nothing : Part[products...]
end
function _times(a::Part, b::Part, product = _data_product)
    a.axis === nothing || b.axis === nothing || return nothing
    atom = a.atom === nothing ? b.atom : b.atom === nothing ? a.atom : a.atom * b.atom
    axis = something(a.axis, b.axis, Some(nothing))
    atom === nothing || axis === nothing || return nothing
    return Part(_call(checked_mul, a.coef, b.coef), product(a.data, b.data), atom, axis)
end

function _separate_call(::typeof(/), (a, b), t, scope)
    divisor = separate(b, scope)
    _is_monomial(divisor) || return _atom(t)
    q = only(divisor)
    return map(separate(a, scope)) do p
        Part(_call(checked_div, p.coef, q.coef), _call(checked_div, p.data, q.data), p.atom, p.axis)
    end
end
_separate_call(::typeof(inv), (a,), t, scope) = _separate_call(/, (1, a), t, scope)

function _separate_call(::typeof(^), (a, k), t, scope)
    base = separate(a, scope)
    k isa Integer && _is_monomial(base) || return _atom(t)
    p = only(base)
    return [Part(_call(checked_pow, p.coef, k), _call(checked_pow, p.data, k))]
end
_separate_call(::typeof(abs2), (a,), t, scope) = _separate_call(^, (a, 2), a^2, scope)

# `abs(p * d) == abs(p) * abs(d)`, which matters for a scale such as `s[i] * σ` in `log(abs(s[i] * σ))`
function _separate_call(::typeof(abs), (a,), t, scope)
    factors = separate(a, scope)
    _is_monomial(factors) || return _atom(t)
    p = only(factors)
    return [Part(_call(abs, p.coef), _call(abs, p.data))]
end

# `log(p * d) == log(p) + log(d)` where the right side isn't NaN
function _separate_call(::typeof(log), (a,), t, scope)
    factors = separate(a, scope)
    _is_monomial(factors) || return _atom(t)
    p = only(factors)
    return [Part(_call(log, p.coef), 1), Part(1, _call(log, p.data))]
end
_separate_call(::typeof(xlogy), (a, b), t, scope) = _separate_xlog(a, separate(SymCall(log, Any[b]), scope), t, scope)
_separate_call(::typeof(xlog1py), (a, b), t, scope) = _separate_xlog(a, separate(SymCall(log1p, Any[b]), scope), t, scope)

function _separate_xlog(a, logs, t, scope)
    products = _times(separate(a, scope), logs, _data_xlog)
    return products !== nothing && all(is_separated, products) ? products : _atom(t)
end

# Only the log from the second argument has xlogy's zero convention. Looking
# for a product after dropping a factor of one could instead turn an ordinary
# `0 * log(0)` inside the first argument from NaN into zero.
_data_xlog(a, b) = _data_product(a, b)
function _data_xlog(a, b::SymCall)
    _is(a, 1) && return b
    t = b.op === wide ? only(b.args) : b
    if t isa SymCall
        t.op === log && return xlogy(a, only(t.args))
        t.op === log1p && return xlog1py(a, only(t.args))
    end
    return _data_product(a, b)
end

###############################################################################
# Sums of parts

_rebuild_product(p::Part) = _call(checked_mul, _call(checked_mul, p.coef, p.data), something(p.atom, 1))

"The sum over `i ∈ domain` of a separated part"
function sum_part(p::Part, domain, i::Variable)
    p.axis === nothing && return _call(checked_mul, _sum_data(domain, i, p.data), p.coef)
    j, J = p.axis
    k = variable(:k)
    totals = Tabulate(J, Lambda(j, _sum_data(domain, i, p.data)))
    coef = substitute(p.coef, j => GetIndex(J, Any[k]))
    return Sum(k, SymCall(eachindex, Any[J]), GetIndex(totals, Any[k]) * coef)
end

function _sum_data(domain, i, d)
    i in freevars(d) || return _call(checked_mul, _length(domain), d)
    x = _log_argument(d)
    return x === nothing ? Sum(i, domain, d) : SumLog(i, domain, x)
end
_log_argument(_) = nothing
_log_argument(d::SymCall) = d.op === wide ? _log_argument(only(d.args)) : d.op === log ? wide_term(only(d.args)) : nothing

"""
    separate_sum(domain, i, body, isdata)

`Σ body` with the parts that separate moved out of the loop, or `nothing` if none do.
"""
function separate_sum(domain, i::Variable, body, isdata)
    parts = separate(body, LoopScope(i, isdata))
    moved, rest = Any[], Any[]
    for p in parts
        if is_separated(p)
            push!(moved, sum_part(p, domain, i))
        elseif least_squares(domain, i, _call(checked_mul, p.data, p.atom), isdata) !== nothing
            _is(p.coef, 1) && length(parts) == 1 && return nothing
            push!(moved, _call(checked_mul, p.coef, Sum(i, domain, _call(checked_mul, p.data, p.atom))))
        else
            push!(rest, _rebuild_product(p))
        end
    end
    isempty(moved) && return nothing
    isempty(rest) || push!(moved, Sum(i, domain, foldl(+, rest)))
    return foldl(+, moved)
end

"""
    partition_sum(domain, i, body, isdata)

Split a conditional sum on a data-only predicate. Both sums go back into
the e-graph, so ordinary rows can use a summary while e.g. censored rows
still use a loop. A branch with no rows must not evaluate its parameters.
"""
partition_sum(_, _, _, _) = nothing
function partition_sum(domain, i, t::IfTerm, isdata)
    scope = LoopScope(i, isdata)
    i in freevars(t.cond) && is_known(t.cond, scope) || return nothing
    # Two full passes over disjoint subsets save no row visits. Require at
    # least one branch to have an evaluation independent of the row count.
    collapses(p) = is_separated(p) || least_squares(domain, i, _call(checked_mul, p.data, p.atom), isdata) !== nothing
    any(b -> all(collapses, separate(b, scope)), (t.then_branch, t.else_branch)) || return nothing
    indices = SymCall(partition_rows, (domain, Lambda(i, t.cond)))
    function branch(body, take)
        _is(body, 0) && return 0.
        D = SymCall(selected_rows, (indices, take))
        return IfTerm(SymCall(is_nonempty, (D,)), Sum(i, D, inexact_term(body)), 0.)
    end
    return _call(+, branch(t.then_branch, true), branch(t.else_branch, false))
end

###############################################################################
# Sums of squares

"A multiple of the sum over `i` of `((response(i) + Σ_b θ_b * column_b(i)) / scale)²`"
struct LinearResidual{F,Y,S}
    factor::F
    response::Y
    scale::S
    columns::Vector{Part}
end

"""
    least_squares(domain, i, body, isdata)

`body` as the square of a [`LinearResidual`](@ref), or `nothing`.
"""
function least_squares(domain, i::Variable, body, isdata)
    square = _as_square(body)
    square === nothing && return nothing
    weight, u = square
    scope = LoopScope(i, isdata)
    is_known(weight, scope) || return nothing
    numerator, scale = _split_scale(u, scope)
    parts = separate(numerator, scope)
    all(is_separated, parts) || return nothing
    known(p) = p.axis === nothing && all(isdata, ordered_freevars(p.coef))
    # A Gaussian log likelihood has a *negative* coefficient. Only take
    # square roots of weights that actually vary by row.
    factor, root = i in freevars(weight) ? (1, _call(sqrt, weight)) : (weight, 1)
    scaled(p) = _call(checked_mul, root, p.data)
    response = _sum_of(_call(checked_mul, p.coef, scaled(p)) for p in parts if known(p))
    columns = [Part(p.coef, scaled(p), nothing, p.axis) for p in parts if !known(p)]
    return LinearResidual(factor, response, scale, columns)
end

# `(w, u)` such that the term is `w * u²`
_as_square(_) = nothing
_as_square(t::SymCall) = _as_square(t.op, t.args...)
_as_square(_, _...) = nothing
_as_square(::typeof(^), u, k) = _is(k, 2) ? (1, u) : nothing
_as_square(::typeof(abs2), u) = (1, u)
_as_square(::Union{typeof(wide),typeof(inexact)}, t) = _as_square(t)
_as_square(::typeof(checked_mul), a, b) = _as_square(*, a, b)
function _as_square(::typeof(*), a, b)
    isequal(a, b) && return (1, a)
    left, right = _as_square(a), _as_square(b)
    right !== nothing && return (_call(checked_mul, wide_term(a), right[1]), right[2])
    return left === nothing ? nothing : (_call(checked_mul, left[1], wide_term(b)), left[2])
end
function _as_square(::typeof(/), a, b)
    square = _as_square(a)
    return square === nothing ? nothing : (_call(checked_div, square[1], wide_term(b)), square[2])
end

# `(v, s)` such that `u == v / s` and `s` does not depend on `i`. Dividing the residual, not
# its parts, keeps the result accurate at any scale.
_split_scale(u, _) = (u, 1)
_split_scale(u::SymCall, scope) = _split_scale(u.op, u, scope)
_split_scale(_, u::SymCall, _) = (u, 1)
function _split_scale(::typeof(/), u::SymCall, scope)
    a, b = u.args
    divisor = separate(b, scope)
    _is_monomial(divisor) || return (u, 1)
    q = only(divisor)
    return (_is(q.data, 1) ? a : a / q.data, q.coef)
end

"The mean `μ` for which the residual is `(response(i) - μ) / scale`, or `nothing`"
function _location(r::LinearResidual)
    all(p -> _is(p.data, 1) && p.axis === nothing, r.columns) || return nothing
    return _call(-, _sum_of(p.coef for p in r.columns))
end
_sum_of(terms) = foldl((a, b) -> _call(+, a, b), terms; init = 0.0)

function _location_sum(domain, i, r::LinearResidual)
    μ = _location(r)
    return μ === nothing ? nothing : SymCall(sumsq_about, Any[WelfordSummary(i, domain, r.response), μ, r.scale])
end

_block(p::Part, i) = p.axis === nothing ? Lambda(i, p.data) :
                     TupleTerm(Any[last(p.axis), Lambda([i, first(p.axis)], p.data)])
_coefficients(p::Part) = p.axis === nothing ? p.coef : Lambda(first(p.axis), p.coef)

function _least_squares_sum(domain, i, r::LinearResidual; store_factorization)
    blocks = Any[_block(p, i) for p in r.columns]
    z = Lambda(i, r.response)
    S = store_factorization ? SymCall(l2_qr_project, Any[SymCall(l2_qr_design, Any[domain, blocks...]), domain, z]) :
        SymCall(l2_triangle, Any[domain, z, blocks...])
    return SymCall(l2_qr_eval_ssq, Any[S, r.scale, map(_coefficients, r.columns)...])
end

"""
    square_sum(domain, i, body, isdata; store_factorization)

`Σ body` for a `body` that is the square of a [`LinearResidual`](@ref), computed from moments
or a least-squares summary. Otherwise `nothing`.
"""
function square_sum(domain, i::Variable, body, isdata; store_factorization::Bool)
    r = least_squares(domain, i, body, isdata)
    r === nothing && return nothing
    ssq = _location_sum(domain, i, r)
    ssq === nothing && (ssq = _least_squares_sum(domain, i, r; store_factorization))
    return _call(checked_mul, r.factor, ssq)
end

###############################################################################
# Sums by group

"""
    grouped_sum(domain, i, body, isdata; any_key)

`Σ body` as a sum over groups of `i`, for a `body` in which the parameters depend on `i` only
through a key that is known, such as `g[i]` in `θ[g[i]]`. Otherwise `nothing`. With `any_key`
the key may be anything, such as a row of a matrix, which is worthwhile if many are equal.
"""
function grouped_sum(domain, i::Variable, body, isdata; any_key::Bool)
    scope = LoopScope(i, isdata)
    keys = Any[]
    _collect_keys!(keys, body, scope, any_key)
    isempty(keys) && return nothing

    # With the keys as variables, the body has to separate completely
    vars = [variable(:key) for _ in keys]
    keyed = _replace(body, Dict{Any,Any}(zip(keys, vars)))
    parts = separate(keyed, scope)
    tbl = SymCall(group_by, Any[domain, Lambda(i, TupleTerm(keys))])
    k = variable(:k)
    total = 0.0
    for p in parts
        s = _group_total(p, tbl, domain, i, k, isdata)
        s === nothing && return nothing
        total = _call(+, total, s)
    end
    first_index = GetIndex(GetField(tbl, :unique_keys), Any[k])
    at_first = Dict{Variable,Any}(v => substitute(key, i => first_index) for (v, key) in zip(vars, keys))
    return Sum(k, SymCall(groups, Any[tbl]), substitute(total, at_first))
end

function _group_total(p::Part, tbl, domain, i, k, isdata)
    p.axis === nothing || return nothing
    reduced(m, d) = GetIndex(SymCall(reduce_grouped, Any[m, tbl, domain, Lambda(i, d)]), Any[k])
    if is_separated(p)
        counts = wide_term(GetIndex(GetField(tbl, :counts), Any[k]))
        known = is_known(p.data, LoopScope(i, isdata))
        known || return nothing
        return _call(checked_mul, p.coef, i in freevars(p.data) ? reduced(SumMonoid(), p.data) : _call(checked_mul, counts, p.data))
    end
    r = least_squares(domain, i, _call(checked_mul, p.data, p.atom), isdata)
    r === nothing && return nothing
    factor = _call(checked_mul, p.coef, r.factor)
    μ = _location(r)
    if μ !== nothing
        return _call(checked_mul, factor, SymCall(sumsq_about, (reduced(WelfordMonoid(), r.response), μ, r.scale)))
    end
    blocks = map(c -> _block(c, i), r.columns)
    summaries = SymCall(grouped_triangles, (tbl, domain, Lambda(i, r.response), blocks...))
    ssq = SymCall(l2_qr_eval_ssq, (GetIndex(summaries, [k]), r.scale, map(_coefficients, r.columns)...))
    return _call(checked_mul, factor, ssq)
end

# The largest known subterms that depend on `i` and are used as an index, as in `θ[g[i]]`. With
# `any_key`, also those that are the argument of a function that doesn't separate.
_collect_keys!(keys, _, _, _, _ = false) = keys
function _collect_keys!(keys, t::SymTerm, scope, any_key, is_key = false)
    scope.i in ordered_freevars(t) || return keys
    if is_known(t, scope)
        is_key && t != scope.i && !(t in keys) && push!(keys, t)
    elseif TI.isexpr(t)
        inside = any_key && (is_key || !_separates(t))
        foreach(((a, is_index),) -> _collect_keys!(keys, a, scope, any_key, is_index || inside), _with_role(t))
    end
    return keys
end
_with_role(t) = Any[(a, false) for a in TI.arguments(t)]
_with_role(t::GetIndex) = Any[(t.arr, false); [(a, true) for a in t.indices]]

_separates(_) = false
_separates(::IfTerm) = true
_separates(t::SymCall) =
    t.op in (+, -, *, /, inv, ^, abs2, log, xlogy, xlog1py, wide, inexact, checked_mul, checked_div, checked_pow)

_replace(t, map::Dict) = get(() -> rebuild(a -> _replace(a, map), t), map, t)

###############################################################################
# The size of a domain

"""
    is_finite_domain(domain) -> Union{Bool,Nothing}

Whether a domain has finitely many elements, or `nothing` if that isn't known.
"""
is_finite_domain(_) = nothing
is_finite_domain(::Union{AbstractArray,Tuple}) = true
is_finite_domain(t::SymCall) = _is_finite_domain(t.op, t.args)
_is_finite_domain(_, _) = nothing
_is_finite_domain(::Colon, args) = !any(a -> a isa Real && isinf(a), args)
_is_finite_domain(::Union{typeof(eachindex),typeof(axes),typeof(groups),typeof(selected_rows)}, _) = true

"""
    domain_length_expr(domain)

The number of elements in a domain, as a term.
"""
domain_length_expr(D) = length(D)
domain_length_expr(D::SymCall) = _domain_length(D.op, D.args, D)
_domain_length(_, _, D) = length(D)
_domain_length(::typeof(eachindex), args, _) = length(tosym(args[1]))
