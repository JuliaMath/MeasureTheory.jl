# Rewriting a sum over data as summaries of the data and functions of the parameters.
#
# Everything here is a function from terms to equal terms, in the sense explained in
# `numeric.jl`: where the result is finite, it is the value of the original up to rounding.

###############################################################################
# Constant folding

_is_number(x) = x isa Number

"""
    fold_scalar_constants(term)

Compute the calls in `term` whose arguments are all numbers, and drop additions of zero and
multiplications by one. A subexpression is never dropped, since `x * 0` is NaN for `x = Inf`.
"""
fold_scalar_constants(t) = _fold(rebuild(fold_scalar_constants, t))

_fold(t) = t
_fold(t::IfTerm) = t.cond isa Bool ? (t.cond ? t.then_branch : t.else_branch) : t
_fold(t::GetField) = _fold_field(t.obj, t)
_fold_field(_, t) = t
function _fold_field(obj::NamedTupleTerm, t)
    k = findfirst(==(t.field), obj.names)
    return k === nothing ? t : obj.vals[k]
end
function _fold(t::SymCall)
    if never_throws(t.op) && all(_is_number, t.args)
        x = total(t.op)(t.args...)
        return isfinite(x) ? x : t
    end
    return length(t.args) == 2 ? _fold_neutral(t.op, t.args..., t) : _fold_call(t.op, t.args, t)
end

_fold_call(_, _, t) = t
_fold_call(::typeof(-), (x,), t) = _negated(x)
_negated(x) = -x
_negated(x::SymCall) = x.op === (-) && length(x.args) == 1 ? x.args[1] : SymCall(-, Any[x])

_is(x, n) = x isa Number && x == n
_fold_neutral(_, _, _, t) = t
_fold_neutral(::typeof(+), a, b, t) = _is(a, 0) ? b : _is(b, 0) ? a : t
_fold_neutral(::typeof(-), a, b, t) = _is(a, 0) ? _negated(b) : _is(b, 0) ? a : t
_fold_neutral(::Union{typeof(*),typeof(checked_mul)}, a, b, t) =
    _is(a, 1) ? b : _is(b, 1) ? a : _is(a, -1) ? _negated(b) : _is(b, -1) ? _negated(a) : t
_fold_neutral(::Union{typeof(/),typeof(checked_div)}, a, b, t) = _is(b, 1) ? a : t
function _fold_neutral(::typeof(&), a, b, t)
    (a === false || b === false) && return false
    return a === true ? b : b === true ? a : t
end

_call(op, args...) = _fold(SymCall(op, collect(Any, args)))

###############################################################################
# Linear algebra as sums

"""
    desugar(term)

`dot(u, v)`, `X[i, :]' * β`, or an element of `X * β` or of a broadcast over it, as a
[`Sum`](@ref), so that the sum over `j` can be exchanged with a sum over the rows. Returns
`nothing` for other terms.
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
    return Sum(j, axis, element(j) * GetIndex(SymCall(matched, Any[v, axis]), Any[j]))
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

###############################################################################
# Separation of variables

"""
    Part(coef, data, atom, axis)

The product `coef * data(i) * atom(i)` in a sum over `i`: `coef` does not depend on `i`, `data`
depends only on `i` and data, and `atom` is anything else, or `nothing`. If `axis` is a pair
`j => J`, the part is the sum of this product over `j ∈ J`.
"""
struct Part
    coef::Any
    data::Any
    atom::Any
    axis::Union{Nothing,Pair{Variable,Any}}
end
Part(coef, data) = Part(coef, data, nothing, nothing)
_atom(t) = [Part(1, 1, t, nothing)]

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
    scope.i in ordered_freevars(t) || return [Part(t, 1)]
    is_known(t, scope) && return [Part(1, t)]
    return _separate(t, scope)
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
    for (branch, keep) in ((t.then_branch, d -> IfTerm(t.cond, d, 0)), (t.else_branch, d -> IfTerm(t.cond, 0, d)))
        for p in separate(branch, scope)
            is_separated(p) && p.axis === nothing || return _atom(t)
            _is(p.coef, 0) || _is(p.data, 0) || push!(parts, Part(p.coef, keep(p.data)))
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
    return Part(_call(checked_mul, SymCall(length, Any[J]), p.coef), p.data)
end

_separate_call(_, _, t, _) = _atom(t)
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
_times(::Nothing, _) = nothing
function _times(as, bs)
    length(as) == 1 || length(bs) == 1 || return nothing
    products = Any[_times(a, b) for a in as for b in bs]
    return nothing in products ? nothing : Part[products...]
end
function _times(a::Part, b::Part)
    a.axis === nothing || b.axis === nothing || return nothing
    atom = a.atom === nothing ? b.atom : b.atom === nothing ? a.atom : a.atom * b.atom
    axis = something(a.axis, b.axis, Some(nothing))
    return Part(_call(checked_mul, a.coef, b.coef), _call(checked_mul, a.data, b.data), atom, axis)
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
    products = _times(separate(a, scope), logs)
    products !== nothing && all(is_separated, products) || return _atom(t)
    return map(products) do p
        # In the data, `0 * log(0)` is 0. For parameters it is NaN, and so handled elsewhere.
        Part(p.coef, _data_xlog(p.data), nothing, p.axis)
    end
end
_data_xlog(d) = d
_data_xlog(d::SymCall) = d.op === checked_mul ? _data_xlog(d.args..., d) : d
_data_xlog(_, _, d) = d
_data_xlog(a, b::SymCall, d) = b.op === log ? xlogy(a, b.args[1]) : b.op === log1p ? xlog1py(a, b.args[1]) : d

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
    i in freevars(d) || return _call(checked_mul, SymCall(length, Any[domain]), d)
    return d isa SymCall && d.op === log ? SumLog(i, domain, d.args[1]) : Sum(i, domain, d)
end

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

###############################################################################
# Sums of squares

"A sum over `i` of `((response(i) + Σ_b θ_b * column_b(i)) / scale)²`"
struct LinearResidual
    response::Any
    scale::Any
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
    root = _call(sqrt, weight)
    scaled(p) = _call(checked_mul, root, p.data)
    response = foldl(+, Any[_call(checked_mul, p.coef, scaled(p)) for p in parts if known(p)]; init = 0)
    columns = [Part(p.coef, scaled(p), nothing, p.axis) for p in parts if !known(p)]
    return LinearResidual(fold_scalar_constants(response), scale, columns)
end

# `(w, u)` such that the term is `w * u²`
_as_square(_) = nothing
_as_square(t::SymCall) = _as_square(t.op, t.args...)
_as_square(_, _...) = nothing
_as_square(::typeof(^), u, k) = _is(k, 2) ? (1, u) : nothing
_as_square(::typeof(abs2), u) = (1, u)
_as_square(::typeof(checked_mul), a, b) = _as_square(*, a, b)
function _as_square(::typeof(*), a, b)
    a == b && return (1, a)
    left, right = _as_square(a), _as_square(b)
    right !== nothing && return (_call(checked_mul, a, right[1]), right[2])
    return left === nothing ? nothing : (_call(checked_mul, left[1], b), left[2])
end
function _as_square(::typeof(/), a, b)
    square = _as_square(a)
    return square === nothing ? nothing : (_call(checked_div, square[1], b), square[2])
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
    return _call(-, foldl(+, Any[p.coef for p in r.columns]; init = 0))
end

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
    return something(_location_sum(domain, i, r), _least_squares_sum(domain, i, r; store_factorization))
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
    total = 0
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
        counts = GetIndex(GetField(tbl, :counts), Any[k])
        known = is_known(p.data, LoopScope(i, isdata))
        known || return nothing
        return _call(checked_mul, p.coef, i in freevars(p.data) ? reduced(SumMonoid(), p.data) : _call(checked_mul, counts, p.data))
    end
    r = least_squares(domain, i, _call(checked_mul, p.data, p.atom), isdata)
    μ = r === nothing ? nothing : _location(r)
    μ === nothing && return nothing
    return _call(checked_mul, p.coef, SymCall(sumsq_about, Any[reduced(WelfordMonoid(), r.response), μ, r.scale]))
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
_separates(t::SymCall) = t.op in (+, -, *, /, inv, ^, abs2, log, xlogy, xlog1py, checked_mul, checked_div, checked_pow)

_replace(t, map::Dict) = get(() -> rebuild(a -> _replace(a, map), t), map, t)

###############################################################################
# Simplification of reductions without regard to stages

"""
    is_finite_domain(domain) -> Union{Bool,Nothing}

Whether a domain has finitely many elements, or `nothing` if that isn't known.
"""
is_finite_domain(_) = nothing
is_finite_domain(::Union{AbstractArray,Tuple}) = true
is_finite_domain(t::SymCall) = _is_finite_domain(t.op, t.args)
_is_finite_domain(_, _) = nothing
_is_finite_domain(::Colon, args) = !any(a -> a isa Real && isinf(a), args)
_is_finite_domain(::Union{typeof(eachindex),typeof(axes),typeof(groups)}, _) = true

"""
    domain_length_expr(domain)

The number of elements in a domain, as a term.
"""
domain_length_expr(D) = length(D)
domain_length_expr(D::SymCall) = _domain_length(D.op, D.args, D)
_domain_length(_, _, D) = length(D)
_domain_length(::Colon, args, D) = length(args) == 2 && _is(args[1], 1) ? args[2] : length(D)
_domain_length(::typeof(eachindex), args, _) = length(tosym(args[1]))

"""
    simplify_reductions(term)

Simplify the sums and other reductions in `term` by the rules of real arithmetic: sums over
no or one element, constant factors, products of independent sums, indicators, and telescoping
sums. This may change the result for infinite or NaN values. Plans don't use it.
"""
simplify_reductions(t) = _simplify_all(fold_scalar_constants(beta_reduce(tosym(t))))
_simplify_all(t) = _simplify(rebuild(_simplify_all, t))

_simplify(t) = t
_simplify(t::Reduction) = t.map isa Lambda ? _simplify(t.monoid, t.domain, only(t.map.vars), t.map.body, t) : t

function _simplify(m::AbstractMonoid, domain, i, body, t)
    domain isa Union{AbstractArray,Tuple} || return _simplify_loop(m, domain, i, body, t)
    isempty(domain) && return neutral(m)
    length(domain) == 1 && return _single(m, substitute(body, i => only(domain)))
    return _simplify_loop(m, domain, i, body, t)
end
_single(::AbstractMonoid, x) = x
_single(::SumLogMonoid, x) = log(x)

_simplify_loop(_, _, _, _, t) = t
function _simplify_loop(::SumMonoid, domain, i, body, t)
    special = something(_indicator_sum(domain, i, body), _telescoping_sum(domain, i, body), Some(nothing))
    special === nothing || return special
    terms = Any[]
    parts = separate(body, LoopScope(i, _ -> false))
    for (n, p) in enumerate(parts)
        f = _call(checked_mul, p.data, something(p.atom, 1))
        p.axis === nothing || return t
        push!(terms, _call(checked_mul, _sum_data(domain, i, f), p.coef))
    end
    return length(parts) == 1 && _is(parts[1].coef, 1) ? t : _unchecked(foldl(+, terms))
end

const _UNCHECKED = Dict{Any,Any}(checked_mul => *, checked_div => /, checked_pow => ^)
_unchecked(t) = rebuild(_unchecked, t)
_unchecked(t::SymCall) = SymCall(get(_UNCHECKED, t.op, t.op), Any[_unchecked(a) for a in t.args])

_is_range(d) = d isa AbstractRange || d isa SymCall && d.op isa Colon

# `Σ_i (i == k ? f(i) : 0)`, where each `i` occurs once
function _indicator_sum(domain, i, body)
    body isa IfTerm && _is(body.else_branch, 0) && _is_range(domain) || return nothing
    c = body.cond
    c isa SymCall && c.op === (==) && i in c.args || return nothing
    k = c.args[1] == i ? c.args[2] : c.args[1]
    i in freevars(k) && return nothing
    return IfTerm(symin(k, domain), substitute(body.then_branch, i => k), 0)
end

# `Σ_i (f(i + 1) - f(i))`
function _telescoping_sum(domain, i, body)
    domain isa SymCall && domain.op isa Colon && length(domain.args) == 2 || return nothing
    body isa SymCall && body.op === (-) && length(body.args) == 2 || return nothing
    next, current = body.args
    fold_scalar_constants(substitute(current, i => i + 1)) == next || return nothing
    lo, hi = domain.args
    return IfTerm(symge(hi, lo), substitute(next, i => hi) - substitute(current, i => lo), 0)
end

"""
    interchange_nested_sum(term)

`Σ_i Σ_j f` as `Σ_j Σ_i f`, if the domain of `j` does not depend on `i`. Otherwise `term`.
"""
interchange_nested_sum(t) = t
function interchange_nested_sum(t::Reduction)
    t.monoid isa SumMonoid && t.map isa Lambda || return t
    i, inner = only(t.map.vars), t.map.body
    inner isa Reduction && inner.monoid isa SumMonoid && inner.map isa Lambda || return t
    i in freevars(inner.domain) && return t
    return Sum(only(inner.map.vars), inner.domain, Sum(i, t.domain, inner.map.body))
end
