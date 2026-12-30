# Finite reduction algebra (`is_finite_domain`, `domain_length_expr`, guarded
# `Sum` identities: linearity, invariant factor hoisting, constant reduction,
# empty/singleton domains, nested interchange, independent factorization,
# indicator elimination, telescoping, grouping) and targeted separation of
# variables (`separate`, `SeparatedTerm`, matrix/QR regression separation).

const _DET_TAG = UInt64(1) << 61
const _DET_MASK = (UInt64(1) << 60) - UInt64(1)

function _collect_all_vars!(out::Set{Variable}, t)
    if t isa Variable
        push!(out, t)
    elseif t isa Lambda
        for v in t.vars
            push!(out, v)
        end
        _collect_all_vars!(out, t.body)
    elseif t isa LetTerm
        for v in t.vars
            push!(out, v)
        end
        for r in t.rhss
            _collect_all_vars!(out, r)
        end
        _collect_all_vars!(out, t.body)
    elseif t isa SymTerm && TI.isexpr(t)
        for a in TI.arguments(t)
            _collect_all_vars!(out, a)
        end
    elseif t isa Tuple || t isa NamedTuple || t isa AbstractArray
        for a in t
            _collect_all_vars!(out, a)
        end
    end
    return out
end

"""
    _det_binder(name::Symbol, key, avoid_terms...) -> Variable

Allocate a deterministic, collision-free mathematical [`Variable`](@ref) derived
from `hash(key)` that is guaranteed disjoint from every free or bound `Variable`
occurring in `avoid_terms...`. Ensures dynamic e-graph rules are 100% idempotent
across `Metatheory.saturate!` iterations (`g.memo` hashcons hit, zero variable churn).
"""
_canon_hash_item(x::SymTerm) = alphacanonicalize(x)
_canon_hash_item(x::Tuple) = map(_canon_hash_item, x)
_canon_hash_item(x::AbstractVector) = Any[_canon_hash_item(e) for e in x]
_canon_hash_item(x) = x

function _det_binder(name::Symbol, key, avoid_terms...)::Variable
    avoid = Set{Variable}()
    for t in avoid_terms
        if t isa Variable
            push!(avoid, t)
        else
            union!(avoid, freevars(t))
        end
    end
    ckey = _canon_hash_item(key)
    h = UInt64(hash(ckey)) & _DET_MASK
    h == 0 && (h = UInt64(1))
    while true
        cand = Variable(_DET_TAG | h, name)
        cand in avoid || return cand
        h = (h + UInt64(1)) & _DET_MASK
        h == 0 && (h = UInt64(1))
    end
end

"""
    is_finite_domain(domain) -> Union{Bool, Nothing}

Three-valued check (`true`, `false`, or `nothing` when unknown) of whether an
iteration `domain` is finite. Prevents finite sum linearity and constant-collapse
rules from firing blindly on infinite domains.
"""
function is_finite_domain(dom)::Union{Bool,Nothing}
    if dom isa AbstractRange || dom isa AbstractArray || dom isa Tuple
        return true
    elseif dom isa SymCall
        if dom.op === Colon() && (length(dom.args) == 2 || length(dom.args) == 3)
            # Finite unless concrete `Inf` endpoint
            any(a -> a isa Real && isinf(a), dom.args) && return false
            return true
        elseif dom.op in (Base.eachindex, Base.axes, Base.OneTo)
            return true
        end
    elseif dom isa Variable
        return true # program arrays / range variables in finite loops
    end
    return is_ext_finite_domain(dom)
end
is_ext_finite_domain(_) = nothing

function is_unit_range_domain(dom)::Bool
    dom isa AbstractUnitRange && return true
    if dom isa SymCall
        dom.op === Colon() && length(dom.args) == 2 && return true
        dom.op in (Base.eachindex, Base.OneTo, Base.axes) && return true
    end
    return false
end

"""
    domain_length_expr(domain)

Symbolic or concrete cardinality expression `|domain|` (handles empty ranges like
`1:0` or `Float64[]` accurately via `Base.length` so `length(1:0) == 0`).
"""
function domain_length_expr(dom)
    if dom isa AbstractRange || dom isa AbstractArray || dom isa Tuple
        return length(dom)
    elseif dom isa SymCall && dom.op === Base.eachindex && length(dom.args) == 1
        return SymCall(Base.length, Any[dom.args[1]])
    end
    return SymCall(Base.length, Any[dom])
end

###############################################################################
# Constant folding on core scalar / container / reduction expressions

function fold_scalar_constants(t)
    if t isa SymCall
        args = Any[fold_scalar_constants(a) for a in t.args]
        if all(a -> !(a isa SymTerm), args) &&
           t.op in ((+), (-), (*), (/), (^), exp, log, log1p, expm1, sqrt, inv, abs, abs2,
                    max, min, Base.length, (==), (>), (>=), (<), (<=), (&), (|), Base.in,
                    logistic, log1pexp, logaddexp, xlogy, xlog1py, loggamma, logbeta)
            # Guard partial ops at compile time (don't throw DomainError on dead branch)
            if (t.op === log && args[1] isa Real && args[1] <= 0) ||
               (t.op === sqrt && args[1] isa Real && args[1] < 0)
                return SymCall(t.op, args)
            end
            return t.op(args...)
        elseif t.op === (+) && length(args) == 2
            (args[1] isa Number && iszero(args[1])) && return args[2]
            (args[2] isa Number && iszero(args[2])) && return args[1]
            # Assoc constant fold `(x + c1) + c2`
            if args[1] isa SymCall && args[1].op === (+) && length(args[1].args) == 2 &&
               args[1].args[2] isa Number && args[2] isa Number
                c_sum = args[1].args[2] + args[2]
                return iszero(c_sum) ? args[1].args[1] : (args[1].args[1] + c_sum)
            end
        elseif t.op === (-) && length(args) == 2
            (args[2] isa Number && iszero(args[2])) && return args[1]
            (args[1] isa Number && iszero(args[1])) && return -args[2]
            args[1] == args[2] && return 0
        elseif t.op === (-) && length(args) == 1
            (args[1] isa Number) && return -args[1]
            (args[1] isa SymCall && args[1].op === (-) && length(args[1].args) == 1) && return args[1].args[1]
        elseif t.op === (*) && length(args) == 2
            (args[1] isa Number && args[1] == 1) && return args[2]
            (args[2] isa Number && args[2] == 1) && return args[1]
            (args[1] isa Number && args[1] == -1) && return -args[2]
            (args[2] isa Number && args[2] == -1) && return -args[1]
            if args[1] isa Number && iszero(args[1]) && !(args[2] isa Number && isinf(args[2]))
                return zero(args[1])
            elseif args[2] isa Number && iszero(args[2]) && !(args[1] isa Number && isinf(args[1]))
                return zero(args[2])
            end
            if args[1] isa Number && args[2] isa SymCall && args[2].op === (*) &&
               length(args[2].args) == 2 && args[2].args[1] isa Number
                return (args[1] * args[2].args[1]) * args[2].args[2]
            end
        elseif t.op === (/) && length(args) == 2
            (args[2] isa Number && args[2] == 1) && return args[1]
            (args[1] isa Number && iszero(args[1]) && !(args[2] isa Number && iszero(args[2]))) && return zero(args[1])
        elseif t.op === (^) && length(args) == 2
            (args[2] isa Integer && args[2] == 1) && return args[1]
            (args[2] isa Integer && args[2] == 0) && return 1
        elseif t.op === (&) && length(args) == 2
            args[1] === true && return args[2]
            args[2] === true && return args[1]
            (args[1] === false || args[2] === false) && return false
        end
        return SymCall(t.op, args)
    elseif t isa IfTerm
        c = fold_scalar_constants(t.cond)
        c === true && return fold_scalar_constants(t.then_branch)
        c === false && return fold_scalar_constants(t.else_branch)
        tb = fold_scalar_constants(t.then_branch)
        eb = fold_scalar_constants(t.else_branch)
        tb == eb && return tb
        return IfTerm(c, tb, eb)
    elseif t isa GetIndex
        arr = fold_scalar_constants(t.arr)
        idxs = Any[fold_scalar_constants(i) for i in t.indices]
        if arr isa TupleTerm && length(idxs) == 1 && idxs[1] isa Integer && 1 <= idxs[1] <= length(arr.elems)
            return arr.elems[idxs[1]]
        elseif arr isa Tuple && length(idxs) == 1 && idxs[1] isa Integer && 1 <= idxs[1] <= length(arr)
            return arr[idxs[1]]
        end
        return GetIndex(arr, idxs)
    elseif t isa GetField
        obj = fold_scalar_constants(t.obj)
        if obj isa NamedTupleTerm
            pos = findfirst(==(t.field), obj.names)
            pos !== nothing && return obj.vals[pos]
        elseif obj isa NamedTuple && haskey(obj, t.field)
            return getfield(obj, t.field)
        end
        return GetField(obj, t.field)
    elseif t isa Lambda
        return Lambda(t.vars, fold_scalar_constants(t.body))
    elseif t isa LetTerm
        return LetTerm(t.vars, Any[fold_scalar_constants(r) for r in t.rhss], fold_scalar_constants(t.body))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        return construct_term(op, Any[fold_scalar_constants(a) for a in TI.arguments(t)])
    end
    return t
end

###############################################################################
# Multiplicative & additive flattening helpers (binder-aware factor splitting)

function _flatten_add(ex)::Vector{Tuple{Int,Any}}
    # Returns `[(sign, term), ...]` where `sign ∈ (+1, -1)` (handles N-ary `+`)
    out = Tuple{Int,Any}[]
    function walk(e, sgn::Int)
        if e isa SymCall && e.op === (+) && !isempty(e.args)
            for a in e.args
                walk(a, sgn)
            end
        elseif e isa SymCall && e.op === (-) && length(e.args) == 2
            walk(e.args[1], sgn)
            walk(e.args[2], -sgn)
        elseif e isa SymCall && e.op === (-) && length(e.args) == 1
            walk(e.args[1], -sgn)
        else
            push!(out, (sgn, e))
        end
    end
    walk(ex, 1)
    return out
end

function _rebuild_add(terms::Vector{Tuple{Int,Any}})
    isempty(terms) && return 0.0
    s1, t1 = terms[1]
    acc = s1 == 1 ? t1 : -t1
    for k in 2:length(terms)
        sk, tk = terms[k]
        acc = sk == 1 ? (acc + tk) : (acc - tk)
    end
    return fold_scalar_constants(acc)
end

function _flatten_mul(ex)::Tuple{Int,Vector{Any}}
    # Returns `(overall_sign, factors)` treating N-ary `*`, `a / (b * c)`, `inv`, and `(a * b)^k` uniformly
    sgn = Ref(1)
    facs = Any[]
    function push_pow!(leaf, pow::Int)
        pow == 0 && return
        if pow == 1
            push!(facs, leaf)
        elseif pow > 1
            push!(facs, SymCall(^, Any[leaf, pow]))
        elseif pow == -1
            push!(facs, SymCall(inv, Any[leaf]))
        else
            push!(facs, SymCall(inv, Any[SymCall(^, Any[leaf, -pow])]))
        end
    end
    function walk(e, pow::Int)
        pow == 0 && return
        if e isa SymCall && e.op === (*) && !isempty(e.args)
            for a in e.args
                walk(a, pow)
            end
        elseif e isa SymCall && e.op === (-) && length(e.args) == 1
            isodd(pow) && (sgn[] = -sgn[])
            walk(e.args[1], pow)
        elseif e isa SymCall && e.op === (/) && length(e.args) == 2
            walk(e.args[1], pow)
            walk(e.args[2], -pow)
        elseif e isa SymCall && e.op === inv && length(e.args) == 1
            walk(e.args[1], -pow)
        elseif e isa SymCall && e.op === (^) && length(e.args) == 2 && e.args[2] isa Integer && e.args[2] != 0
            k = Int(e.args[2])
            if e.args[1] isa SymCall && (e.args[1].op in ((*), (/), inv) || (e.args[1].op === (-) && length(e.args[1].args) == 1))
                walk(e.args[1], pow * k)
            else
                push_pow!(e.args[1], pow * k)
            end
        elseif e isa SymCall && e.op === abs2 && length(e.args) == 1 &&
               e.args[1] isa SymCall && (e.args[1].op in ((*), (/), inv) || (e.args[1].op === (-) && length(e.args[1].args) == 1))
            walk(e.args[1], pow * 2)
        elseif e isa Real && e < 0
            isodd(pow) && (sgn[] = -sgn[])
            mag = -e
            mag != 1 && push_pow!(mag, pow)
        elseif pow < 0 && e isa Real && isone(e)
            return
        else
            push_pow!(e, pow)
        end
    end
    walk(ex, 1)
    return (sgn[], facs)
end

function _rebuild_mul(sgn::Int, facs::Vector{Any})
    if isempty(facs)
        return sgn == 1 ? 1 : -1
    end
    # Simplify `a * inv(b)` back to `a / b` for cleaner expressions
    nums = Any[]
    dens = Any[]
    for f in facs
        if f isa SymCall && f.op === inv && length(f.args) == 1
            push!(dens, f.args[1])
        else
            push!(nums, f)
        end
    end
    num_ex = isempty(nums) ? 1 : foldl(*, nums)
    res = isempty(dens) ? num_ex : (num_ex / foldl(*, dens))
    return fold_scalar_constants(sgn == 1 ? res : -res)
end

###############################################################################
# Exact Finite Reduction Simplifications (`simplify_reductions`)

@inline _not_isnan(x) = !isnan(x)

@inline function _eval_all_mul_nonneg(is_empty::Bool, no_nan::Bool, min_a, max_a, b)
    is_empty && return true
    (!no_nan || isnan(b)) && return false
    if iszero(b)
        return isfinite(min_a) && isfinite(max_a)
    elseif b > 0
        return isfinite(b) ? ((min_a * b) >= 0) : (min_a > 0)
    else
        return isfinite(b) ? ((max_a * b) >= 0) : (max_a < 0)
    end
end

@inline function _eval_all_mul_pos(is_empty::Bool, no_nan::Bool, min_a, max_a, b)
    is_empty && return true
    (!no_nan || isnan(b) || iszero(b)) && return false
    if b > 0
        return isfinite(b) ? ((min_a * b) > 0) : (min_a > 0)
    else
        return isfinite(b) ? ((max_a * b) > 0) : (max_a < 0)
    end
end

function _match_mul_zero_ineq(body, iv::Variable)
    body isa SymCall && length(body.args) == 2 || return nothing
    op = body.op
    lhs, rhs = body.args[1], body.args[2]
    prod_ex, is_strict, flip = if (op === (>=) || op === (>)) && (rhs isa Number && iszero(rhs))
        (lhs, op === (>), false)
    elseif (op === (<=) || op === (<)) && (lhs isa Number && iszero(lhs))
        (rhs, op === (<), false)
    elseif (op === (<=) || op === (<)) && (rhs isa Number && iszero(rhs))
        (lhs, op === (<), true)
    elseif (op === (>=) || op === (>)) && (lhs isa Number && iszero(lhs))
        (rhs, op === (>), true)
    else
        return nothing
    end
    prod_ex isa SymCall && prod_ex.op === (*) && length(prod_ex.args) == 2 || return nothing
    f1, f2 = prod_ex.args[1], prod_ex.args[2]
    d1, d2 = (iv in freevars(f1)), (iv in freevars(f2))
    if d1 && !d2
        return (f1, flip ? -f2 : f2, is_strict)
    elseif d2 && !d1
        return (f2, flip ? -f1 : f1, is_strict)
    end
    return nothing
end
function _match_indicator(body, iv::Variable)
    body isa IfTerm || return nothing
    (body.else_branch isa Number && iszero(body.else_branch)) || return nothing
    c = body.cond
    if c isa SymCall && c.op === (==) && length(c.args) == 2
        a, b = c.args[1], c.args[2]
        if a === iv && !(iv in freevars(b))
            return (b, body.then_branch)
        elseif b === iv && !(iv in freevars(a))
            return (a, body.then_branch)
        end
    end
    return nothing
end

# Check telescoping pattern `f(i) - f(i - 1)` on unit range `a:b`
function _match_telescoping(body, iv::Variable, dom)
    body isa SymCall && body.op === (-) && length(body.args) == 2 || return nothing
    lo_hi = if dom isa AbstractUnitRange
        (first(dom), last(dom))
    elseif dom isa SymCall && dom.op === Colon() && length(dom.args) == 2
        (dom.args[1], dom.args[2])
    elseif dom isa Base.OneTo
        (1, last(dom))
    else
        nothing
    end
    lo_hi === nothing && return nothing
    lo, hi = lo_hi
    fi, prev = body.args[1], body.args[2]
    iv in freevars(fi) || return nothing
    expected_prev = fold_scalar_constants(substitute(fi, iv => (iv - 1)))
    if alphaequiv(prev, expected_prev)
        f_hi = fold_scalar_constants(substitute(fi, iv => hi))
        f_lo_m1 = fold_scalar_constants(substitute(fi, iv => fold_scalar_constants(lo - 1)))
        if lo isa Integer && hi isa Integer
            return lo <= hi ? fold_scalar_constants(f_hi - f_lo_m1) : 0
        end
        return IfTerm(symle(lo, hi), fold_scalar_constants(f_hi - f_lo_m1), 0)
    end
    return nothing
end

# `simplify_reductions` is implemented via `Metatheory` v3 equality saturation in `theories.jl`.

"""
    interchange_nested_sum(term)

Interchange `Sum(I, @λ i -> Sum(J, @λ j -> body))` to `Sum(J, @λ j -> Sum(I, @λ i -> body))`
strictly when both `I` and `J` are finite and neither bound depends on the other's index
(`i ∉ freevars(J)` and `j ∉ freevars(I)`). Returns `term` unchanged when unsafe (e.g. triangular `1:i`).
"""
function interchange_nested_sum(t)
    if t isa Reduction && t.monoid isa SumMonoid && is_finite_domain(t.domain) === true &&
       t.map isa Lambda && length(t.map.vars) == 1
        iv = t.map.vars[1]
        inner = t.map.body
        if inner isa Reduction && inner.monoid isa SumMonoid && is_finite_domain(inner.domain) === true &&
           inner.map isa Lambda && length(inner.map.vars) == 1
            jv = inner.map.vars[1]
            if !(iv in freevars(inner.domain)) && !(jv in freevars(t.domain))
                new_i = variable(var_name(iv))
                new_j = variable(var_name(jv))
                swapped_body = substitute(inner.map.body, Dict{Variable,Any}(iv => new_i, jv => new_j))
                return Sum(inner.domain, Lambda(new_j, Sum(t.domain, Lambda(new_i, swapped_body))))
            end
        end
    end
    return t
end

###############################################################################
# Targeted Variable Separation (`separate`, `SeparatedTerm`, Matrix/QR Regression)
# (Fixes Pushback D: sparse coefficient map over dynamic variables rather than
# exponential e-graph distributivity blowup!)

struct SeparatedTerm
    terms::Vector{Tuple{Any,Any}} # `(data_coeff, param_basis)` pairs
    residual::Any                 # non-separable residual (`0.0` when fully separated)
end

function Base.show(io::IO, st::SeparatedTerm)
    print(io, "SeparatedTerm(rank = ", length(st.terms), ", residual = ", st.residual, ")")
end

function separated_to_expr(st::SeparatedTerm)
    parts = Tuple{Int,Any}[]
    for (a, b) in st.terms
        push!(parts, (1, fold_scalar_constants(a * b)))
    end
    if !(st.residual isa Number && iszero(st.residual))
        push!(parts, (1, st.residual))
    end
    return _rebuild_add(parts)
end

# Sparse bounded polynomial over dynamic scalar expressions (`max_degree <= 4`, `max_terms <= 32`)
# Monomial key: sorted `Vector{Pair{Any,Int}}` mapping `param_atom => power`
const _MonoKey = Vector{Pair{Any,Int}}

function _mono_mul(k1::_MonoKey, k2::_MonoKey, max_deg::Int)::Union{_MonoKey,Nothing}
    d = Dict{Any,Int}()
    tot = 0
    for (p, e) in k1
        d[p] = get(d, p, 0) + e
        tot += e
    end
    for (p, e) in k2
        d[p] = get(d, p, 0) + e
        tot += e
    end
    tot > max_deg && return nothing
    pairs_vec = Pair{Any,Int}[k => v for (k, v) in d if v != 0]
    sort!(pairs_vec; by = kv -> string(kv.first))
    return pairs_vec
end

function _mono_to_expr(k::_MonoKey)
    isempty(k) && return 1
    facs = Any[e == 1 ? p : (p^e) for (p, e) in k]
    return foldl(*, facs)
end

function _poly_expand_separable(
    ex,
    iv::Variable,
    senv::StageEnv,
    data_stage::Stage;
    max_degree::Int = 4,
    max_terms::Int = 32,
)::Union{Dict{_MonoKey,Any},Nothing}
    # 1. Pure data term (`freevars \ {iv}` all at `<= data_stage`): constant monomial `[] => ex`
    fvs = freevars(ex)
    is_pure_data = all(v -> v === iv || stageof(senv, v) <= data_stage, fvs)
    if is_pure_data
        return Dict{_MonoKey,Any}(_MonoKey() => ex)
    end

    # 2. Pure `i`-invariant parameter expression (`!(iv in fvs)`): degree-1 atom `[ex => 1] => 1`
    if !(iv in fvs)
        return Dict{_MonoKey,Any}(Pair{Any,Int}[ex => 1] => 1)
    end

    # 3. Mixed `(i, Θ)` expression: expand structurally through `+`, `-`, `*`, `/`, integer `^`
    if ex isa SymCall
        if ex.op === (+) && length(ex.args) == 2
            p1 = _poly_expand_separable(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            p1 === nothing && return nothing
            p2 = _poly_expand_separable(ex.args[2], iv, senv, data_stage; max_degree, max_terms)
            p2 === nothing && return nothing
            out = copy(p1)
            for (k, c2) in p2
                out[k] = haskey(out, k) ? fold_scalar_constants(out[k] + c2) : c2
            end
            length(out) <= max_terms || return nothing
            return out
        elseif ex.op === (-) && length(ex.args) == 2
            p1 = _poly_expand_separable(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            p1 === nothing && return nothing
            p2 = _poly_expand_separable(ex.args[2], iv, senv, data_stage; max_degree, max_terms)
            p2 === nothing && return nothing
            out = copy(p1)
            for (k, c2) in p2
                out[k] = haskey(out, k) ? fold_scalar_constants(out[k] - c2) : fold_scalar_constants(-c2)
            end
            length(out) <= max_terms || return nothing
            return out
        elseif ex.op === (-) && length(ex.args) == 1
            p1 = _poly_expand_separable(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            p1 === nothing && return nothing
            return Dict{_MonoKey,Any}(k => fold_scalar_constants(-c) for (k, c) in p1)
        elseif ex.op === (*) && length(ex.args) == 2
            p1 = _poly_expand_separable(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            p1 === nothing && return nothing
            p2 = _poly_expand_separable(ex.args[2], iv, senv, data_stage; max_degree, max_terms)
            p2 === nothing && return nothing
            out = Dict{_MonoKey,Any}()
            for (k1, c1) in p1, (k2, c2) in p2
                km = _mono_mul(k1, k2, max_degree)
                km === nothing && return nothing
                prod_c = fold_scalar_constants(c1 * c2)
                out[km] = haskey(out, km) ? fold_scalar_constants(out[km] + prod_c) : prod_c
                length(out) <= max_terms || return nothing
            end
            return out
        elseif ex.op === (/) && length(ex.args) == 2
            # Denominator must be pure data OR pure `i`-invariant parameter!
            den = ex.args[2]
            fvs_den = freevars(den)
            if all(v -> v === iv || stageof(senv, v) <= data_stage, fvs_den)
                p1 = _poly_expand_separable(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
                p1 === nothing && return nothing
                return Dict{_MonoKey,Any}(k => fold_scalar_constants(c / den) for (k, c) in p1)
            elseif !(iv in fvs_den)
                p1 = _poly_expand_separable(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
                p1 === nothing && return nothing
                inv_key = Pair{Any,Int}[inv(den) => 1]
                out = Dict{_MonoKey,Any}()
                for (k1, c1) in p1
                    km = _mono_mul(k1, inv_key, max_degree)
                    km === nothing && return nothing
                    out[km] = c1
                end
                return out
            end
        elseif (ex.op === (^) && length(ex.args) == 2 && ex.args[2] isa Integer && 0 <= ex.args[2] <= max_degree) ||
               (ex.op === abs2 && length(ex.args) == 1)
            base = ex.args[1]
            deg = ex.op === abs2 ? 2 : Int(ex.args[2])
            deg == 0 && return Dict{_MonoKey,Any}(_MonoKey() => 1)
            pb = _poly_expand_separable(base, iv, senv, data_stage; max_degree, max_terms)
            pb === nothing && return nothing
            acc = pb
            for _ in 2:deg
                nxt = Dict{_MonoKey,Any}()
                for (k1, c1) in acc, (k2, c2) in pb
                    km = _mono_mul(k1, k2, max_degree)
                    km === nothing && return nothing
                    pc = fold_scalar_constants(c1 * c2)
                    nxt[km] = haskey(nxt, km) ? fold_scalar_constants(nxt[km] + pc) : pc
                    length(nxt) <= max_terms || return nothing
                end
                acc = nxt
            end
            return acc
        elseif ex.op === log && length(ex.args) == 1
            # `log(t[i] * λ) -> log(t[i]) + log(λ)` ONLY when factors cleanly split into pure-data * pure-param!
            inner = ex.args[1]
            sgn, facs = _flatten_mul(inner)
            if sgn == 1 && length(facs) >= 2
                data_facs = Any[]
                param_facs = Any[]
                ok_split = true
                for f in facs
                    ffv = freevars(f)
                    if all(v -> v === iv || stageof(senv, v) <= data_stage, ffv)
                        push!(data_facs, f)
                    elseif !(iv in ffv)
                        push!(param_facs, f)
                    else
                        ok_split = false
                        break
                    end
                end
                if ok_split && !isempty(data_facs) && !isempty(param_facs)
                    d_ex = log(_rebuild_mul(1, data_facs))
                    p_ex = log(_rebuild_mul(1, param_facs))
                    return Dict{_MonoKey,Any}(
                        _MonoKey() => d_ex,
                        Pair{Any,Int}[p_ex => 1] => 1,
                    )
                end
            end
        elseif ex.op === xlogy && length(ex.args) == 2
            # `xlogy(y[i], t[i] * λ) -> xlogy(y[i], t[i]) + y[i] * log(λ)` when `y[i]` is pure data!
            y_arg, u_arg = ex.args[1], ex.args[2]
            if all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(y_arg))
                sgn, facs = _flatten_mul(u_arg)
                if sgn == 1 && length(facs) >= 2
                    data_facs = Any[]
                    param_facs = Any[]
                    ok_split = true
                    for f in facs
                        ffv = freevars(f)
                        if all(v -> v === iv || stageof(senv, v) <= data_stage, ffv)
                            push!(data_facs, f)
                        elseif !(iv in ffv)
                            push!(param_facs, f)
                        else
                            ok_split = false
                            break
                        end
                    end
                    if ok_split && !isempty(data_facs) && !isempty(param_facs)
                        d_part = xlogy(y_arg, _rebuild_mul(1, data_facs))
                        p_log = log(_rebuild_mul(1, param_facs))
                        return Dict{_MonoKey,Any}(
                            _MonoKey() => d_part,
                            Pair{Any,Int}[p_log => 1] => y_arg,
                        )
                    end
                end
            end
        end
    end
    return nothing
end

###############################################################################
# General Linear-Op Desugaring (`desugar_linear_ops`), Symbolic Cauchy `Sum`
# Product + Fubini + `Tabulate` Separation (`_indexed_poly_expand`), BLAS
# Contraction Realization (`realize_contractions`), and Universal L2 Centered
# Householder QR Stabilization (`l2_qr_design`, `l2_qr_project`, `l2_qr_eval_ssq`)

function _is_one_based_domain(dom)::Bool
    if dom isa AbstractUnitRange
        return first(dom) == 1
    elseif dom isa SymCall && dom.op === Colon() && length(dom.args) == 2
        return dom.args[1] == 1
    elseif dom isa SymCall && (dom.op === Base.OneTo || dom.op === Base.eachindex) && length(dom.args) == 1
        return true
    elseif dom isa SymCall && dom.op === Base.axes && length(dom.args) == 2
        return true
    end
    return false
end

function _is_2d_matrix_expr(ex, senv::StageEnv)::Bool
    ex isa AbstractMatrix && return true
    if ex isa Variable && haskey(senv.dims, ex)
        return senv.dims[ex] isa Tuple{Int,Int}
    elseif ex isa Tabulate
        return length(ex.domains) == 2
    end
    return false
end

function _is_1d_vector_expr(ex, senv::StageEnv)::Bool
    ex isa AbstractVector && return true
    if ex isa Variable && haskey(senv.dims, ex)
        return senv.dims[ex] isa Integer || senv.dims[ex] isa Tuple{Int}
    elseif ex isa Tabulate
        return length(ex.domains) == 1
    elseif _match_broadcast_call(ex) !== nothing
        return true
    elseif ex isa SymCall && ex.op === (*) && length(ex.args) == 2 && _is_2d_matrix_expr(ex.args[1], senv)
        return true
    end
    return false
end

function _axis_domain(arr, dim::Int, senv::StageEnv)
    if arr isa AbstractArray
        return 1:size(arr, dim)
    elseif arr isa Variable && haskey(senv.dims, arr)
        dm = senv.dims[arr]
        if dm isa Tuple && dim <= length(dm) && dm[dim] isa Integer
            return 1:Int(dm[dim])
        elseif dim == 1 && dm isa Integer
            return 1:Int(dm)
        end
    elseif arr isa Tabulate && dim <= length(arr.domains)
        return arr.domains[dim]
    end
    return 1:SymCall(Base.size, Any[arr, dim])
end

function _vec_domain(v, senv::StageEnv)
    if v isa AbstractVector
        return 1:length(v)
    elseif v isa Variable && haskey(senv.dims, v)
        dm = senv.dims[v]
        dm isa Integer && return 1:Int(dm)
        (dm isa Tuple{Int}) && return 1:Int(dm[1])
    elseif v isa Tabulate && length(v.domains) == 1
        return v.domains[1]
    end
    return 1:SymCall(Base.length, Any[v])
end

function _match_broadcast_call(ex)
    if ex isa SymCall && ex.op === Base.Broadcast.materialize && length(ex.args) == 1
        inner = ex.args[1]
        if inner isa SymCall && inner.op === Base.Broadcast.broadcasted && !isempty(inner.args)
            return (inner.args[1], inner.args[2:end])
        end
    elseif ex isa SymCall && ex.op === Base.Broadcast.broadcasted && !isempty(ex.args)
        return (ex.args[1], ex.args[2:end])
    elseif ex isa SymCall && ex.op === Base.broadcast && !isempty(ex.args)
        return (ex.args[1], ex.args[2:end])
    end
    return nothing
end

# `desugar_linear_ops` is implemented via `make_linear_op_theory` equality saturation in `theories.jl`.

# Unified scalar + multi-index basis element:
# Represents `∑_{(j_1 ∈ J_1, …, j_r ∈ J_r)} data_coeff(D, i, j_1..j_r) * param_expr(Θ, j_1..j_r)`
struct _IndexedBasisTerm
    binders::Vector{Tuple{Variable,Any}}
    param_expr::Any
    data_coeff::Any
end

function _merge_indexed_basis!(acc::Vector{_IndexedBasisTerm}, cand::_IndexedBasisTerm)
    (cand.data_coeff isa Number && iszero(cand.data_coeff)) && return acc
    (cand.param_expr isa Number && iszero(cand.param_expr)) && return acc
    r = length(cand.binders)
    if r == 0
        for idx in eachindex(acc)
            b = acc[idx]
            if isempty(b.binders) && b.param_expr == cand.param_expr
                nd = fold_scalar_constants(b.data_coeff + cand.data_coeff)
                if nd isa Number && iszero(nd)
                    deleteat!(acc, idx)
                else
                    acc[idx] = _IndexedBasisTerm(b.binders, b.param_expr, nd)
                end
                return acc
            end
        end
    else
        cand_doms = Any[bd[2] for bd in cand.binders]
        cand_vars = Tuple(bd[1] for bd in cand.binders)
        cand_lam = Lambda(cand_vars, cand.param_expr)
        for idx in eachindex(acc)
            b = acc[idx]
            if length(b.binders) == r && all(k -> b.binders[k][2] == cand_doms[k], 1:r)
                b_vars = Tuple(bd[1] for bd in b.binders)
                if alphaequiv(Lambda(b_vars, b.param_expr), cand_lam)
                    subs = Dict{Variable,Any}(cand.binders[k][1] => b.binders[k][1] for k in 1:r)
                    aligned_d = substitute(cand.data_coeff, subs)
                    nd = fold_scalar_constants(b.data_coeff + aligned_d)
                    if nd isa Number && iszero(nd)
                        deleteat!(acc, idx)
                    else
                        acc[idx] = _IndexedBasisTerm(b.binders, b.param_expr, nd)
                    end
                    return acc
                end
            end
        end
    end
    push!(acc, cand)
    return acc
end

function _mul_indexed_basis(
    a::_IndexedBasisTerm,
    b::_IndexedBasisTerm,
    max_degree::Int,
)::Union{_IndexedBasisTerm,Nothing}
    # Count parameter degree: each non-1 scalar param factor or binder contributes degree >= 1
    deg_a = isempty(a.binders) ? ((a.param_expr isa Number && isone(a.param_expr)) ? 0 : 1) : length(a.binders)
    deg_b = isempty(b.binders) ? ((b.param_expr isa Number && isone(b.param_expr)) ? 0 : 1) : length(b.binders)
    (length(a.binders) + length(b.binders) > max_degree || (deg_a + deg_b > max_degree + 1)) && return nothing

    # Freshly rename `b.binders` so Cauchy product `(∑_j u_j)(∑_k v_k) = ∑_j ∑_k u_j v_k` never captures!
    subs = Dict{Variable,Any}()
    fresh_b = Vector{Tuple{Variable,Any}}(undef, length(b.binders))
    for (m, (bv, bdom)) in enumerate(b.binders)
        fv = variable(var_name(bv))
        subs[bv] = fv
        fresh_b[m] = (fv, substitute(bdom, subs))
    end
    bp = isempty(subs) ? b.param_expr : substitute(b.param_expr, subs)
    bd = isempty(subs) ? b.data_coeff : substitute(b.data_coeff, subs)
    return _IndexedBasisTerm(
        vcat(a.binders, fresh_b),
        fold_scalar_constants(a.param_expr * bp),
        fold_scalar_constants(a.data_coeff * bd),
    )
end

function _indexed_poly_expand(
    ex,
    iv::Variable,
    senv::StageEnv,
    data_stage::Stage;
    max_degree::Int = 4,
    max_terms::Int = 32,
)::Union{Vector{_IndexedBasisTerm},Nothing}
    fvs = freevars(ex)
    # 1. Pure data term (`freevars \ {iv}` all at `<= data_stage`)
    if all(v -> v === iv || stageof(senv, v) <= data_stage, fvs)
        return _IndexedBasisTerm[_IndexedBasisTerm(Tuple{Variable,Any}[], 1, ex)]
    end

    # 2. Pure `iv`-invariant term (`!(iv in fvs)`): split multiplicative data vs param factors
    #    ONLY when `ex` is not an inner `Sum` (an inner `Sum` like `Sum(1:p, j -> c_j * β[j])` should still expose its binder!)
    if !(iv in fvs) && !(ex isa Reduction && ex.monoid isa SumMonoid)
        sgn, facs = _flatten_mul(ex)
        d_f = Any[]
        p_f = Any[]
        for f in facs
            if all(v -> stageof(senv, v) <= data_stage, freevars(f))
                push!(d_f, f)
            else
                push!(p_f, f)
            end
        end
        return _IndexedBasisTerm[_IndexedBasisTerm(
            Tuple{Variable,Any}[],
            _rebuild_mul(1, p_f),
            _rebuild_mul(sgn, d_f),
        )]
    end

    # 3. Inner finite `Sum(J, j -> body)` where `J` is `iv`-invariant and stage `<= data_stage`!
    if ex isa Reduction && ex.monoid isa SumMonoid && ex.map isa Lambda && length(ex.map.vars) == 1
        J_dom = ex.domain
        (is_finite_domain(J_dom) === true && !(iv in freevars(J_dom)) && expr_stage(J_dom, senv) <= data_stage) ||
            return nothing
        jv = variable(var_name(ex.map.vars[1]))
        body_j = substitute(ex.map.body, ex.map.vars[1] => jv)
        sub_senv = StageEnv(
            merge(senv.stages, Dict{Variable,Stage}(jv => data_stage)),
            senv.default_stage,
            senv.dims,
        )
        sub_terms = _indexed_poly_expand(body_j, iv, sub_senv, data_stage; max_degree, max_terms)
        sub_terms === nothing && return nothing
        out = _IndexedBasisTerm[]
        for bt in sub_terms
            if !(jv in freevars(bt.param_expr)) && !(jv in freevars(bt.data_coeff))
                scaled = _IndexedBasisTerm(
                    bt.binders,
                    bt.param_expr,
                    fold_scalar_constants(domain_length_expr(J_dom) * bt.data_coeff),
                )
                _merge_indexed_basis!(out, scaled)
            else
                length(bt.binders) + 1 <= max_degree || return nothing
                wrapped = _IndexedBasisTerm(
                    vcat(Tuple{Variable,Any}[(jv, J_dom)], bt.binders),
                    bt.param_expr,
                    bt.data_coeff,
                )
                _merge_indexed_basis!(out, wrapped)
            end
            length(out) <= max_terms || return nothing
        end
        return out
    end

    # 4. Structural algebraic operations (N-ary `+`, `-`, N-ary `*`, `/`, integer `^`, `abs2`, `log`, `xlogy`)
    if ex isa SymCall
        if ex.op === (+) && length(ex.args) >= 2
            out = _indexed_poly_expand(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            out === nothing && return nothing
            out = copy(out)
            for k in 2:length(ex.args)
                pk = _indexed_poly_expand(ex.args[k], iv, senv, data_stage; max_degree, max_terms)
                pk === nothing && return nothing
                for bt in pk
                    _merge_indexed_basis!(out, bt)
                    length(out) <= max_terms || return nothing
                end
            end
            return out
        elseif ex.op === (+) && length(ex.args) == 1
            return _indexed_poly_expand(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
        elseif ex.op === (-) && length(ex.args) == 2
            p1 = _indexed_poly_expand(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            p1 === nothing && return nothing
            p2 = _indexed_poly_expand(ex.args[2], iv, senv, data_stage; max_degree, max_terms)
            p2 === nothing && return nothing
            out = copy(p1)
            for bt in p2
                neg_bt = _IndexedBasisTerm(bt.binders, bt.param_expr, fold_scalar_constants(-bt.data_coeff))
                _merge_indexed_basis!(out, neg_bt)
                length(out) <= max_terms || return nothing
            end
            return out
        elseif ex.op === (-) && length(ex.args) == 1
            p1 = _indexed_poly_expand(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            p1 === nothing && return nothing
            return _IndexedBasisTerm[
                _IndexedBasisTerm(bt.binders, bt.param_expr, fold_scalar_constants(-bt.data_coeff))
                for bt in p1
            ]
        elseif ex.op === (*) && length(ex.args) >= 2
            cur = _indexed_poly_expand(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            cur === nothing && return nothing
            for k in 2:length(ex.args)
                pk = _indexed_poly_expand(ex.args[k], iv, senv, data_stage; max_degree, max_terms)
                pk === nothing && return nothing
                nxt = _IndexedBasisTerm[]
                for b1 in cur, b2 in pk
                    mb = _mul_indexed_basis(b1, b2, max_degree)
                    mb === nothing && return nothing
                    _merge_indexed_basis!(nxt, mb)
                    length(nxt) <= max_terms || return nothing
                end
                cur = nxt
            end
            return cur
        elseif ex.op === (/) && length(ex.args) == 2
            den = ex.args[2]
            fvs_den = freevars(den)
            if all(v -> v === iv || stageof(senv, v) <= data_stage, fvs_den)
                p1 = _indexed_poly_expand(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
                p1 === nothing && return nothing
                return _IndexedBasisTerm[
                    _IndexedBasisTerm(bt.binders, bt.param_expr, fold_scalar_constants(bt.data_coeff / den))
                    for bt in p1
                ]
            elseif !(iv in fvs_den)
                p1 = _indexed_poly_expand(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
                p1 === nothing && return nothing
                return _IndexedBasisTerm[
                    _IndexedBasisTerm(bt.binders, fold_scalar_constants(bt.param_expr / den), bt.data_coeff)
                    for bt in p1
                ]
            end
        elseif (ex.op === (^) && length(ex.args) == 2 && ex.args[2] isa Integer && 0 <= ex.args[2] <= max_degree) ||
               (ex.op === abs2 && length(ex.args) == 1)
            deg = ex.op === abs2 ? 2 : Int(ex.args[2])
            deg == 0 && return _IndexedBasisTerm[_IndexedBasisTerm(Tuple{Variable,Any}[], 1, 1)]
            pb = _indexed_poly_expand(ex.args[1], iv, senv, data_stage; max_degree, max_terms)
            pb === nothing && return nothing
            acc = pb
            for _ in 2:deg
                nxt = _IndexedBasisTerm[]
                for b1 in acc, b2 in pb
                    mb = _mul_indexed_basis(b1, b2, max_degree)
                    mb === nothing && return nothing
                    _merge_indexed_basis!(nxt, mb)
                    length(nxt) <= max_terms || return nothing
                end
                acc = nxt
            end
            return acc
        elseif ex.op === log && length(ex.args) == 1
            sgn, facs = _flatten_mul(ex.args[1])
            if sgn == 1 && length(facs) >= 2
                data_facs = Any[]
                param_facs = Any[]
                ok_split = true
                for f in facs
                    ffv = freevars(f)
                    if all(v -> v === iv || stageof(senv, v) <= data_stage, ffv)
                        push!(data_facs, f)
                    elseif !(iv in ffv)
                        push!(param_facs, f)
                    else
                        ok_split = false
                        break
                    end
                end
                if ok_split && !isempty(data_facs) && !isempty(param_facs)
                    return _IndexedBasisTerm[
                        _IndexedBasisTerm(Tuple{Variable,Any}[], 1, log(_rebuild_mul(1, data_facs))),
                        _IndexedBasisTerm(Tuple{Variable,Any}[], log(_rebuild_mul(1, param_facs)), 1),
                    ]
                end
            end
        elseif ex.op === xlogy && length(ex.args) == 2
            y_arg, u_arg = ex.args[1], ex.args[2]
            if all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(y_arg))
                sgn, facs = _flatten_mul(u_arg)
                if sgn == 1 && length(facs) >= 2
                    data_facs = Any[]
                    param_facs = Any[]
                    ok_split = true
                    for f in facs
                        ffv = freevars(f)
                        if all(v -> v === iv || stageof(senv, v) <= data_stage, ffv)
                            push!(data_facs, f)
                        elseif !(iv in ffv)
                            push!(param_facs, f)
                        else
                            ok_split = false
                            break
                        end
                    end
                    if ok_split && !isempty(data_facs) && !isempty(param_facs)
                        return _IndexedBasisTerm[
                            _IndexedBasisTerm(Tuple{Variable,Any}[], 1, xlogy(y_arg, _rebuild_mul(1, data_facs))),
                            _IndexedBasisTerm(Tuple{Variable,Any}[], log(_rebuild_mul(1, param_facs)), y_arg),
                        ]
                    end
                end
            end
        end
    end
    return nothing
end

function _estimate_dom_len(dom, senv::StageEnv, wl::Workload)::Int
    if dom isa AbstractRange || dom isa AbstractArray || dom isa Tuple
        return max(1, length(dom))
    elseif dom isa SymCall && dom.op === Colon() && length(dom.args) == 2 && dom.args[1] == 1
        hi = dom.args[2]
        hi isa Integer && return max(1, Int(hi))
        if hi isa Variable && haskey(senv.dims, hi) && senv.dims[hi] isa Integer
            return max(1, Int(senv.dims[hi]))
        elseif hi isa SymCall && hi.op === Base.size && length(hi.args) == 2 && hi.args[2] isa Integer
            arr, d = hi.args[1], Int(hi.args[2])
            if arr isa AbstractArray
                return max(1, size(arr, d))
            elseif arr isa Variable && haskey(senv.dims, arr) && senv.dims[arr] isa Tuple && d <= length(senv.dims[arr])
                return max(1, Int(senv.dims[arr][d]))
            end
        elseif hi isa SymCall && hi.op === Base.length && length(hi.args) == 1
            arr = hi.args[1]
            arr isa AbstractArray && return max(1, length(arr))
            if arr isa Variable && haskey(senv.dims, arr) && senv.dims[arr] isa Integer
                return max(1, Int(senv.dims[arr]))
            end
        end
    end
    return max(1, wl.default_loop_trip)
end

# Runtime BLAS & zero-allocation contraction kernels realized from `Tabulate` / `Sum`
gram_xtx(X::AbstractMatrix) = X' * X
gram_xtz(X::AbstractMatrix, Z::AbstractMatrix) = X' * Z
gram_xty(X::AbstractMatrix, y::AbstractVector) = X' * y
gram_yty(y::AbstractVector) = dot(y, y)
col_sums(X::AbstractMatrix) = vec(sum(X; dims = 1))

@inline function _bilinear_form(u::AbstractVector, M::AbstractMatrix, v::AbstractVector)
    n1, n2 = size(M)
    (length(u) == n1 && length(v) == n2) ||
        throw(DimensionMismatch("`_bilinear_form` dimension mismatch: $(length(u)) × $(size(M)) × $(length(v))"))
    T = promote_type(eltype(u), eltype(M), eltype(v))
    acc = zero(T)
    fu = firstindex(u)
    fv = firstindex(v)
    fm1 = firstindex(M, 1)
    fm2 = firstindex(M, 2)
    @inbounds for k in 1:n2
        vk = v[fv + k - 1]
        col = zero(T)
        for j in 1:n1
            col += u[fu + j - 1] * M[fm1 + j - 1, fm2 + k - 1]
        end
        acc += col * vk
    end
    return acc
end

function _matches_matrix_axis(dom, X_mat, dim::Int, senv::StageEnv)::Bool
    _is_one_based_domain(dom) || return false
    if X_mat isa Tabulate && length(X_mat.domains) == 2 && (dim == 1 || dim == 2)
        return dom == X_mat.domains[dim]
    elseif X_mat isa SymCall && X_mat.op === gram_xtx && length(X_mat.args) == 1
        return _matches_matrix_axis(dom, X_mat.args[1], 2, senv)
    elseif X_mat isa SymCall && X_mat.op === gram_xtz && length(X_mat.args) == 2 && (dim == 1 || dim == 2)
        return _matches_matrix_axis(dom, X_mat.args[dim], 2, senv)
    elseif dom isa AbstractUnitRange && X_mat isa AbstractMatrix
        return length(dom) == size(X_mat, dim)
    elseif dom isa AbstractUnitRange && X_mat isa Variable
        if haskey(senv.dims, X_mat) && senv.dims[X_mat] isa Tuple{Int,Int}
            return length(dom) == senv.dims[X_mat][dim]
        end
        return !haskey(senv.dims, X_mat)
    elseif dom isa SymCall && dom.op === Base.axes && length(dom.args) == 2
        return dom.args[1] == X_mat && dom.args[2] == dim
    elseif dom isa SymCall && dom.op === Colon() && length(dom.args) == 2 && dom.args[1] == 1
        hi = dom.args[2]
        (hi isa SymCall && hi.op === Base.size && length(hi.args) == 2 && hi.args[1] == X_mat && hi.args[2] == dim) && return true
        (dim == 1 && hi isa Variable) && return true
        (X_mat isa Variable && !haskey(senv.dims, X_mat)) && return true
    end
    return false
end

function _matches_vector_axis(dom, v_arr, senv::StageEnv)::Bool
    _is_one_based_domain(dom) || return false
    if v_arr isa Tabulate && length(v_arr.domains) == 1
        return dom == v_arr.domains[1]
    elseif v_arr isa GetField
        return true
    elseif v_arr isa SymCall && (v_arr.op === gram_xty || v_arr.op === col_sums) && !isempty(v_arr.args)
        return _matches_matrix_axis(dom, v_arr.args[1], 2, senv)
    elseif dom isa AbstractUnitRange && v_arr isa AbstractVector
        return length(dom) == length(v_arr)
    elseif dom isa AbstractUnitRange && v_arr isa Variable
        if haskey(senv.dims, v_arr) && senv.dims[v_arr] isa Integer
            return length(dom) == senv.dims[v_arr]
        end
        return !haskey(senv.dims, v_arr)
    elseif dom isa SymCall && dom.op === Base.eachindex && length(dom.args) == 1
        return dom.args[1] == v_arr
    elseif dom isa SymCall && dom.op === Base.axes && length(dom.args) == 2 && dom.args[2] isa Integer
        arr_s, d_s = dom.args[1], Int(dom.args[2])
        if v_arr isa Variable && haskey(senv.dims, v_arr) && senv.dims[v_arr] isa Integer
            if arr_s isa AbstractArray && d_s <= ndims(arr_s)
                return senv.dims[v_arr] == size(arr_s, d_s)
            elseif arr_s isa Variable && haskey(senv.dims, arr_s) && senv.dims[arr_s] isa Tuple &&
                   d_s <= length(senv.dims[arr_s])
                return senv.dims[v_arr] == senv.dims[arr_s][d_s]
            end
        end
        return v_arr isa Variable
    elseif dom isa SymCall && dom.op === Colon() && length(dom.args) == 2 && dom.args[1] == 1
        hi = dom.args[2]
        (hi isa SymCall && hi.op === Base.length && length(hi.args) == 1 && hi.args[1] == v_arr) && return true
        if hi isa SymCall && hi.op === Base.size && length(hi.args) == 2 && hi.args[2] isa Integer && v_arr isa Variable
            arr_s, d_s = hi.args[1], Int(hi.args[2])
            if haskey(senv.dims, v_arr) && senv.dims[v_arr] isa Integer &&
               arr_s isa Variable && haskey(senv.dims, arr_s) && senv.dims[arr_s] isa Tuple &&
               d_s <= length(senv.dims[arr_s])
                return senv.dims[v_arr] == senv.dims[arr_s][d_s]
            end
            return true
        end
        hi isa Variable && return true
        (v_arr isa Variable && !haskey(senv.dims, v_arr)) && return true
    end
    return false
end

# `realize_contractions` is implemented via `make_contraction_theory` equality saturation in `theories.jl`.

# Universal 3-stage weighted/unweighted L2 affine least-squares Householder QR runtime
_basis_col_count(B::AbstractVector) = 1
_basis_col_count(B::AbstractMatrix) = size(B, 2)

function l2_qr_design(
    n_rows::Integer,
    has_intercept::Bool,
    w_vec::Union{AbstractVector,Nothing},
    blocks...,
)
    n = Int(n_rows)
    P = sum(_basis_col_count, blocks; init = 0)
    if n == 0
        F_empty = qr(zeros(Float64, 0, P))
        return (F_empty, zeros(Float64, 0, P), zeros(Float64, P), w_vec, 0.0, has_intercept, n, P)
    end

    sqrt_w = w_vec === nothing ? nothing : sqrt.(Float64.(w_vec))
    W_sum = w_vec === nothing ? Float64(n) : Float64(sum(w_vec))

    # Fast single-matrix unweighted path (`blocks == (X,)`): avoids extra full-matrix copy when `!has_intercept`
    if length(blocks) == 1 && blocks[1] isa AbstractMatrix && w_vec === nothing && !has_intercept
        X_only = blocks[1]::AbstractMatrix
        size(X_only, 1) == n || throw(DimensionMismatch("`l2_qr_design` row mismatch: $(size(X_only, 1)) vs $n"))
        F = qr(X_only)
        R_thin = Matrix{Float64}(F.R)
        return (F, R_thin, Float64[], nothing, W_sum, false, n, P)
    end

    # Assemble `Ψ` (`n × P`), compute weighted column means `xbar` if `has_intercept`, center & weight by `sqrt(w)`
    Ψ = Matrix{Float64}(undef, n, P)
    col_off = 0
    for B in blocks
        if B isa AbstractVector
            length(B) == n || throw(DimensionMismatch("`l2_qr_design` vector length mismatch: $(length(B)) vs $n"))
            col_off += 1
            fb = firstindex(B)
            @inbounds for i in 1:n
                Ψ[i, col_off] = Float64(B[fb + i - 1])
            end
        else
            BM = B::AbstractMatrix
            size(BM, 1) == n || throw(DimensionMismatch("`l2_qr_design` matrix row mismatch: $(size(BM, 1)) vs $n"))
            kb = size(BM, 2)
            fr = firstindex(BM, 1)
            fc = firstindex(BM, 2)
            @inbounds for j in 1:kb
                col_off += 1
                for i in 1:n
                    Ψ[i, col_off] = Float64(BM[fr + i - 1, fc + j - 1])
                end
            end
        end
    end

    xbar = has_intercept ? Vector{Float64}(undef, P) : Float64[]
    if has_intercept
        if w_vec === nothing
            inv_n = 1.0 / n
            @inbounds for c in 1:P
                s = 0.0
                for i in 1:n
                    s += Ψ[i, c]
                end
                mc = s * inv_n
                xbar[c] = mc
                for i in 1:n
                    Ψ[i, c] -= mc
                end
            end
        else
            fw = firstindex(w_vec)
            inv_W = W_sum > 0 ? (1.0 / W_sum) : 0.0
            @inbounds for c in 1:P
                s = 0.0
                for i in 1:n
                    s += Float64(w_vec[fw + i - 1]) * Ψ[i, c]
                end
                mc = s * inv_W
                xbar[c] = mc
                for i in 1:n
                    Ψ[i, c] = (Ψ[i, c] - mc) * sqrt_w[i]
                end
            end
        end
    elseif sqrt_w !== nothing
        @inbounds for c in 1:P, i in 1:n
            Ψ[i, c] *= sqrt_w[i]
        end
    end

    F = qr(Ψ)
    R_thin = Matrix{Float64}(F.R)
    return (F, R_thin, xbar, sqrt_w, W_sum, has_intercept, n, P)
end

function l2_qr_project(design::Tuple, u::AbstractVector)
    F, R_thin, xbar, sqrt_w, W_sum, has_intercept, n, P = design
    length(u) == n || throw(DimensionMismatch("`l2_qr_project` response length mismatch: $(length(u)) vs $n"))
    if n == 0
        return has_intercept ? (Float64[], R_thin, 0.0, xbar, 0.0, 0.0) : (Float64[], R_thin, 0.0)
    end

    fu = firstindex(u)
    ubar = 0.0
    if has_intercept
        if sqrt_w === nothing
            s = 0.0
            @inbounds for i in 1:n
                s += Float64(u[fu + i - 1])
            end
            ubar = s / n
        else
            s = 0.0
            @inbounds for i in 1:n
                wi = sqrt_w[i] * sqrt_w[i]
                s += wi * Float64(u[fu + i - 1])
            end
            ubar = W_sum > 0 ? (s / W_sum) : 0.0
        end
    end

    u_tilde = Vector{Float64}(undef, n)
    if has_intercept && sqrt_w !== nothing
        @inbounds for i in 1:n
            u_tilde[i] = (Float64(u[fu + i - 1]) - ubar) * sqrt_w[i]
        end
    elseif has_intercept
        @inbounds for i in 1:n
            u_tilde[i] = Float64(u[fu + i - 1]) - ubar
        end
    elseif sqrt_w !== nothing
        @inbounds for i in 1:n
            u_tilde[i] = Float64(u[fu + i - 1]) * sqrt_w[i]
        end
    else
        @inbounds for i in 1:n
            u_tilde[i] = Float64(u[fu + i - 1])
        end
    end

    qty = F.Q' * u_tilde
    m = min(n, P)
    z = qty[1:m]
    r_perp2 = 0.0
    @inbounds for i in (m + 1):n
        v = qty[i]
        r_perp2 += v * v
    end
    return has_intercept ? (z, R_thin, r_perp2, xbar, ubar, W_sum) : (z, R_thin, r_perp2)
end

@inline _qr_block_eltype(::Type{T}) where {T<:Number} = T
@inline _qr_block_eltype(::Type{A}) where {A<:AbstractArray} = eltype(A)

@generated function l2_qr_eval_ssq(
    proj::PT,
    block_scales::NTuple{NB,Float64},
    θ_0::T0,
    θ_blocks::Vararg{Any,NB},
) where {PT<:Tuple,NB,T0}
    has_int = length(PT.parameters) == 6
    t_prom = :(promote_type(Float64, T0))
    for b in 1:NB
        t_prom = :(promote_type($t_prom, _qr_block_eltype($(θ_blocks[b]))))
    end

    len_exprs = Any[]
    for b in 1:NB
        if θ_blocks[b] <: Number
            push!(len_exprs, :(1))
        else
            push!(len_exprs, :(length(θ_blocks[$b])))
        end
    end
    p_tot_ex = isempty(len_exprs) ? :(0) : foldl((a, c) -> :($a + $c), len_exprs)

    row_accum_stmts = Any[]
    for b in 1:NB
        sb = Symbol(:sc_, b)
        if θ_blocks[b] <: Number
            push!(row_accum_stmts, quote
                c_idx += 1
                if c_idx >= row
                    ri += R_thin[row, c_idx] * ($sb * θ_blocks[$b])
                end
            end)
        else
            fb = Symbol(:fb_, b)
            nb = Symbol(:nb_, b)
            push!(row_accum_stmts, quote
                $fb = firstindex(θ_blocks[$b])
                $nb = length(θ_blocks[$b])
                for k in 1:$nb
                    c_idx += 1
                    if c_idx >= row
                        ri += R_thin[row, c_idx] * ($sb * θ_blocks[$b][$fb + k - 1])
                    end
                end
            end)
        end
    end

    xb_stmts = Any[]
    if has_int
        for b in 1:NB
            sb = Symbol(:sc_, b)
            if θ_blocks[b] <: Number
                push!(xb_stmts, quote
                    c_xb += 1
                    xb += xbar[c_xb] * ($sb * θ_blocks[$b])
                end)
            else
                fb = Symbol(:fb_x_, b)
                nb = Symbol(:nb_x_, b)
                push!(xb_stmts, quote
                    $fb = firstindex(θ_blocks[$b])
                    $nb = length(θ_blocks[$b])
                    for k in 1:$nb
                        c_xb += 1
                        xb += xbar[c_xb] * ($sb * θ_blocks[$b][$fb + k - 1])
                    end
                end)
            end
        end
    end

    scale_binds = Any[:($(Symbol(:sc_, b)) = @inbounds block_scales[$b]) for b in 1:NB]

    if has_int
        return quote
            $(Expr(:meta, :inline))
            z, R_thin, r_perp2, xbar, ubar, W_sum = proj
            P_tot = $p_tot_ex
            size(R_thin, 2) == P_tot || throw(DimensionMismatch("`l2_qr_eval_ssq` parameter dimension mismatch"))
            T = $t_prom
            $(scale_binds...)
            m = length(z)
            acc = T(r_perp2)
            @inbounds for row in 1:m
                ri = zero(T)
                c_idx = 0
                $(row_accum_stmts...)
                diff = z[row] - ri
                acc += diff * diff
            end
            xb = zero(T)
            c_xb = 0
            @inbounds begin
                $(xb_stmts...)
            end
            diff0 = θ_0 + xb - ubar
            acc += W_sum * diff0 * diff0
            return acc
        end
    else
        return quote
            $(Expr(:meta, :inline))
            z, R_thin, r_perp2 = proj
            P_tot = $p_tot_ex
            size(R_thin, 2) == P_tot || throw(DimensionMismatch("`l2_qr_eval_ssq` parameter dimension mismatch"))
            T = $t_prom
            $(scale_binds...)
            m = length(z)
            acc = T(r_perp2)
            @inbounds for row in 1:m
                ri = zero(T)
                c_idx = 0
                $(row_accum_stmts...)
                diff = z[row] - ri
                acc += diff * diff
            end
            return acc
        end
    end
end

# Backward-compatible thin wrappers for exported `qr_*` / `gram_eval_ssq`
qr_design_factors(X::AbstractMatrix) = l2_qr_design(size(X, 1), false, nothing, X)
qr_response_projection(qr_x::Tuple, y::AbstractVector) = l2_qr_project(qr_x, y)
@inline qr_eval_ssq(proj::Tuple, β::AbstractVector) = l2_qr_eval_ssq(proj, (1.0,), 0.0, β)
@inline gram_eval_ssq(xtx::AbstractMatrix, xty::AbstractVector, yty, β::AbstractVector) =
    yty - 2 * dot(xty, β) + _bilinear_form(β, xtx, β)

# Extract raw array argument if `expr(iv)` or `expr(iv, jv)` is a direct 1-based slice (`y[i]` or `X[i, j]`),
# else materialize cleanly via stage-1/stage-2 `Tabulate`!
function _as_1d_array_arg(expr_i, iv::Variable, dom_i, senv::StageEnv)
    if expr_i isa GetIndex && length(expr_i.indices) == 1 && expr_i.indices[1] === iv &&
       !(iv in freevars(expr_i.arr)) && _matches_vector_axis(dom_i, expr_i.arr, senv)
        return expr_i.arr
    end
    lam_i = Lambda(iv, expr_i)
    fv = _det_binder(var_name(iv), (:tab1d, dom_i, lam_i), dom_i, lam_i)
    return Tabulate(Any[dom_i], Lambda(fv, substitute(expr_i, iv => fv)))
end

function _as_2d_array_arg(expr_ij, iv::Variable, dom_i, jv::Variable, dom_j, senv::StageEnv)
    if expr_ij isa GetIndex && length(expr_ij.indices) == 2 &&
       expr_ij.indices[1] === iv && expr_ij.indices[2] === jv &&
       !(iv in freevars(expr_ij.arr)) && !(jv in freevars(expr_ij.arr)) &&
       _matches_matrix_axis(dom_i, expr_ij.arr, 1, senv) && _matches_matrix_axis(dom_j, expr_ij.arr, 2, senv)
        return expr_ij.arr
    end
    lam_ij = Lambda((iv, jv), expr_ij)
    f_i = _det_binder(var_name(iv), (:tab2d_i, dom_i, dom_j, lam_ij), dom_i, dom_j, lam_ij)
    f_j = _det_binder(var_name(jv), (:tab2d_j, dom_i, dom_j, lam_ij), dom_i, dom_j, lam_ij, f_i)
    body_sub = substitute(expr_ij, Dict{Variable,Any}(iv => f_i, jv => f_j))
    return Tabulate(Any[dom_i, dom_j], Lambda((f_i, f_j), body_sub))
end

# Universal L2 Affine Least-Squares QR Stabilizer:
# Consumes ANY `w_data(i) * (r(i))^2` whose degree-1 `_indexed_poly_expand(r(i))` succeeds
# with >= 1 indexed contraction block OR >= 2 scalar covariates!
function _try_stabilize_l2_least_squares(
    dom_i,
    iv::Variable,
    dep_core,
    c_outer,
    senv::StageEnv,
    data_stage::Stage,
    wl::Workload;
    enforce_budget::Bool = true,
)
    ((!enforce_budget || wl.prefer_qr) && _is_one_based_domain(dom_i)) || return nothing

    # Factor `dep_core` into `w_data(i) * (r(i))^2`
    ms, facs = _flatten_mul(dep_core)
    ms == 1 || return nothing
    sq_base = nothing
    w_facs = Any[]
    for f in facs
        if sq_base === nothing &&
           ((f isa SymCall && f.op === (^) && length(f.args) == 2 && f.args[2] == 2) ||
            (f isa SymCall && f.op === abs2 && length(f.args) == 1))
            sq_base = f.args[1]
        elseif all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(f))
            push!(w_facs, f)
        else
            return nothing
        end
    end
    sq_base === nothing && return nothing

    lin_terms = _indexed_poly_expand(sq_base, iv, senv, data_stage; max_degree = 1, max_terms = 32)
    lin_terms === nothing && return nothing

    # Partition degree-1 `_IndexedBasisTerm`s into:
    # - `u_parts`: pure stage-1 `iv`-dependent response (`binders == []`, `param_expr == 1`, `iv in freevars(data_coeff)`)
    # - `θ0_parts`: `iv`-invariant intercept shifts (`binders == []`, `!(iv in freevars(data_coeff))`)
    # - `scalar_cols`: `iv`-dependent scalar covariate columns (`binders == []`, `param_expr != 1`, `iv in freevars(data_coeff)`)
    # - `vec_blocks`: 1D indexed contraction blocks (`length(binders) == 1`)
    u_parts = Any[]
    θ0_parts = Any[]
    scalar_cols = Tuple{Any,Any,Float64}[]      # `(ψ_i_expr, θ_scalar_expr, scale)`
    vec_blocks = Tuple{Variable,Any,Any,Any,Float64}[] # `(jv, J_dom, Φ_ij_expr, ϑ_j_expr, scale)`

    for bt in lin_terms
        if isempty(bt.binders)
            is_one_p = (bt.param_expr isa Number && isone(bt.param_expr))
            if is_one_p && (iv in freevars(bt.data_coeff))
                push!(u_parts, bt.data_coeff)
            elseif !(iv in freevars(bt.data_coeff))
                push!(θ0_parts, fold_scalar_constants(bt.data_coeff * bt.param_expr))
            else
                # Extract numeric constant multiplier from `bt.data_coeff` so raw vectors pass untouched!
                ds, dfacs = _flatten_mul(bt.data_coeff)
                num_c = Float64(ds)
                rem_d = Any[]
                for df in dfacs
                    if df isa Real
                        num_c *= Float64(df)
                    else
                        push!(rem_d, df)
                    end
                end
                push!(scalar_cols, (_rebuild_mul(1, rem_d), bt.param_expr, num_c))
            end
        elseif length(bt.binders) == 1
            jv, J_dom = bt.binders[1]
            _is_one_based_domain(J_dom) || return nothing
            ds, dfacs = _flatten_mul(bt.data_coeff)
            ps, pfacs = _flatten_mul(bt.param_expr)
            num_c = Float64(ds * ps)
            rem_d = Any[]
            for df in dfacs
                if df isa Real
                    num_c *= Float64(df)
                else
                    push!(rem_d, df)
                end
            end
            rem_p = Any[]
            for pf in pfacs
                if pf isa Real
                    num_c *= Float64(pf)
                else
                    push!(rem_p, pf)
                end
            end
            push!(vec_blocks, (jv, J_dom, _rebuild_mul(1, rem_d), _rebuild_mul(1, rem_p), num_c))
        else
            return nothing
        end
    end

    # Need a response `u(i)` AND either >= 1 indexed block or >= 2 scalar covariates
    # (1 scalar covariate is already handled in O(1) memory by `WelfordSummary` / `WelfordCovSummary`!)
    isempty(u_parts) && return nothing
    (isempty(vec_blocks) && length(scalar_cols) < 2) && return nothing

    # Build `u(i)`; if `u(i)` has a leading `-1` sign (`-y[i]`), flip the whole residual sign (`(-R)^2 == R^2`)
    # so `u_arg` passes raw `y` without allocating `-y`!
    u_raw = foldl(+, u_parts)
    us, ufacs = _flatten_mul(u_raw)
    global_flip = (us == -1) ? -1.0 : 1.0
    u_clean = us == -1 ? _rebuild_mul(1, ufacs) : u_raw

    # Remember: `sq_base = global_flip * u_clean + ∑ term_k = global_flip * (u_clean - ∑ (-global_flip) * term_k)`
    # So each predictor term's coefficient in `u_clean - (θ_0 + Ψ Θ)` gets multiplied by `(-global_flip)`!
    pred_flip = -global_flip

    has_intercept = !isempty(θ0_parts)
    θ0_ex = if has_intercept
        raw_θ0 = foldl(+, θ0_parts)
        fold_scalar_constants(pred_flip == 1.0 ? raw_θ0 : (-raw_θ0))
    else
        0.0
    end

    if enforce_budget
        # Estimate dimensions `(n_est, P_est)` and check `Workload` flop & memory budget
        n_est = _estimate_dom_len(dom_i, senv, wl)
        P_est = length(scalar_cols) + sum(vb -> _estimate_dom_len(vb[2], senv, wl), vec_blocks; init = 0)
        N_ev = Float64(wl.expected_evaluations)
        c_direct = N_ev * 2.0 * n_est * max(1, P_est)
        c_precomp = 2.0 * n_est * (P_est^2) + N_ev * 2.0 * (P_est^2)
        mem_qr = 8 * (P_est^2 + n_est * min(n_est, P_est))
        (c_precomp < c_direct && mem_qr <= wl.memory_budget) || return nothing
    end

    w_arg = isempty(w_facs) ? nothing : _as_1d_array_arg(_rebuild_mul(1, w_facs), iv, dom_i, senv)
    u_arg = _as_1d_array_arg(u_clean, iv, dom_i, senv)

    basis_args = Any[]
    param_args = Any[]
    scales = Float64[]

    for (ψ_i, θ_s, sc) in scalar_cols
        push!(basis_args, _as_1d_array_arg(ψ_i, iv, dom_i, senv))
        push!(param_args, θ_s)
        push!(scales, pred_flip * sc)
    end
    for (jv, J_dom, Φ_ij, ϑ_j, sc) in vec_blocks
        push!(basis_args, _as_2d_array_arg(Φ_ij, iv, dom_i, jv, J_dom, senv))
        push!(param_args, _as_1d_array_arg(ϑ_j, jv, J_dom, senv))
        push!(scales, pred_flip * sc)
    end

    n_rows_ex = domain_length_expr(dom_i)
    qr_des = SymCall(l2_qr_design, Any[n_rows_ex, has_intercept, w_arg, basis_args...])
    qr_prj = SymCall(l2_qr_project, Any[qr_des, u_arg])
    ssq_ex = SymCall(l2_qr_eval_ssq, Any[qr_prj, Tuple(scales), θ0_ex, param_args...])
    return fold_scalar_constants(c_outer * ssq_ex)
end

"""
    separate(
        expr,
        senv::StageEnv;
        data_stage::Stage = STAGE_CONDITION,
        workload::Workload = Workload(),
        stabilize::Bool = true,
    ) -> SeparatedTerm

Discover a stage-separated representation `∑_k a_k(D) * b_k(Θ) + residual(D, Θ)` of `expr`
where each `a_k(D)` is computable at `<= data_stage` (`STAGE_MODEL_ARGS` or `STAGE_CONDITION`),
without knowing distribution names or exponential-family tables!
"""
function separate(
    raw_expr,
    senv::StageEnv;
    data_stage::Stage = STAGE_CONDITION,
    workload::Workload = Workload(),
    stabilize::Bool = true,
)::SeparatedTerm
    t = simplify_reductions(tosym(raw_expr); fission = false)
    terms = Tuple{Any,Any}[]
    res_parts = Tuple{Int,Any}[]

    for (sgn, part) in _flatten_add(t)
        _separate_summand!(terms, res_parts, sgn, part, senv, data_stage, workload, stabilize)
    end
    return SeparatedTerm(terms, _rebuild_add(res_parts))
end

# Detect 1D quadratic `(z(i) - μ)^2` for stable centered Welford lowering before polynomial raw-moment expansion!
function _match_1d_centered_quadratic(ex, iv::Variable, senv::StageEnv, data_stage::Stage)
    ((ex isa SymCall && ex.op === (^) && length(ex.args) == 2 && ex.args[2] == 2) ||
     (ex isa SymCall && ex.op === abs2 && length(ex.args) == 1)) || return nothing
    base = ex.args[1]
    base isa SymCall && base.op === (-) && length(base.args) == 2 || return nothing
    a, b = base.args[1], base.args[2]
    fa, fb = freevars(a), freevars(b)
    if (iv in fa) && all(v -> v === iv || stageof(senv, v) <= data_stage, fa) && !(iv in fb)
        return (a, b) # `(z_i, μ)`
    elseif (iv in fb) && all(v -> v === iv || stageof(senv, v) <= data_stage, fb) && !(iv in fa)
        return (b, a) # `(z_i, μ)`
    end
    return nothing
end

# Detect flat group-indexed quadratic `(z(i) - θ[group(i)])^2` where `z(i), group(i)` are `<= data_stage`
# and `θ` is a vector of length `G` at `> data_stage` (Acceptance Test #10: group-specific summaries!)
function _match_grouped_1d_quadratic(ex, iv::Variable, senv::StageEnv, data_stage::Stage)
    ((ex isa SymCall && ex.op === (^) && length(ex.args) == 2 && ex.args[2] == 2) ||
     (ex isa SymCall && ex.op === abs2 && length(ex.args) == 1)) || return nothing
    base = ex.args[1]
    base isa SymCall && base.op === (-) && length(base.args) == 2 || return nothing
    for (z_side, th_side) in ((base.args[1], base.args[2]), (base.args[2], base.args[1]))
        fz = freevars(z_side)
        (iv in fz) && all(v -> v === iv || stageof(senv, v) <= data_stage, fz) || continue
        if th_side isa GetIndex && length(th_side.indices) == 1
            θ_vec = th_side.arr
            g_idx = th_side.indices[1]
            fg = freevars(g_idx)
            if g_idx !== iv && !(iv in freevars(θ_vec)) && (iv in fg) &&
               any(v -> v !== iv && stageof(senv, v) <= data_stage, fg) &&
               all(v -> v === iv || stageof(senv, v) <= data_stage, fg)
                G_ex = SymCall(Base.length, Any[θ_vec])
                if θ_vec isa Variable && haskey(senv.dims, θ_vec) && senv.dims[θ_vec] isa Integer
                    G_ex = Int(senv.dims[θ_vec])
                end
                return (z_side, g_idx, θ_vec, G_ex)
            end
        end
    end
    return nothing
end

# Detect 1D affine regression `(y(i) - α - β*x(i))^2` or `(y(i) - (α + β*x(i)))^2` for `WelfordCovMonoid`!
function _match_1d_regression_quadratic(ex, iv::Variable, senv::StageEnv, data_stage::Stage)
    ((ex isa SymCall && ex.op === (^) && length(ex.args) == 2 && ex.args[2] == 2) ||
     (ex isa SymCall && ex.op === abs2 && length(ex.args) == 1)) || return nothing
    adds = _flatten_add(ex.args[1])
    length(adds) == 3 || return nothing
    y_term = nothing
    α_term = nothing
    β_x_term = nothing
    for (s, term) in adds
        fvs = freevars(term)
        if !(iv in fvs) && α_term === nothing
            α_term = s == 1 ? term : -term
        elseif (iv in fvs) && all(v -> v === iv || stageof(senv, v) <= data_stage, fvs) && y_term === nothing
            y_term = (s, term)
        else
            ms, mfacs = _flatten_mul(term)
            d_f = Any[]
            p_f = Any[]
            for f in mfacs
                ff = freevars(f)
                if all(v -> v === iv || stageof(senv, v) <= data_stage, ff)
                    push!(d_f, f)
                elseif !(iv in ff)
                    push!(p_f, f)
                else
                    return nothing
                end
            end
            if !isempty(d_f) && !isempty(p_f) && β_x_term === nothing
                β_x_term = (s * ms, _rebuild_mul(1, d_f), _rebuild_mul(1, p_f))
            else
                return nothing
            end
        end
    end
    (y_term !== nothing && α_term !== nothing && β_x_term !== nothing) || return nothing
    sy, y_ex = y_term
    # Normalize sign so `y_ex` has `+1`: `(y_ex - α_eff - β_eff * x_ex)^2`
    α_eff = fold_scalar_constants(sy == 1 ? -α_term : α_term)
    sbx, x_ex, β_raw = β_x_term
    β_eff = fold_scalar_constants((sy * sbx) == -1 ? β_raw : -β_raw)
    return (x_ex, y_ex, α_eff, β_eff)
end

function _separate_summand!(
    terms::Vector{Tuple{Any,Any}},
    res_parts::Vector{Tuple{Int,Any}},
    sgn::Int,
    part,
    senv::StageEnv,
    data_stage::Stage,
    wl::Workload,
    stabilize::Bool,
)
    # Recurse into nested `Sum` (e.g. `Sum(1:G, @λ g -> Sum(1:m, @λ j -> ...))`, Acceptance Test #10!)
    if part isa Reduction && part.monoid isa SumMonoid && is_finite_domain(part.domain) === true &&
       part.map isa Lambda && length(part.map.vars) == 1
        dom = part.domain
        iv = part.map.vars[1]
        # If the domain itself depends on an eval variable, cannot precompute stage-1 summaries over `dom`
        if expr_stage(dom, senv) > data_stage
            push!(res_parts, (sgn, sgn == 1 ? part : -part))
            return nothing
        end

        # Split additive body terms inside `Sum(dom, @λ iv -> body)` first
        for (bsgn, bterm) in _flatten_add(part.map.body)
            tot_s = sgn * bsgn
            _separate_single_sum_branch!(terms, res_parts, tot_s, dom, iv, bterm, senv, data_stage, wl, stabilize)
        end
        return nothing
    end

    # Non-reduction scalar summand: check if pure data, pure param, or factorable product
    fvs = freevars(part)
    if all(v -> stageof(senv, v) <= data_stage, fvs)
        push!(terms, (sgn == 1 ? part : fold_scalar_constants(-part), 1))
    elseif all(v -> stageof(senv, v) > data_stage, fvs)
        push!(terms, (1, sgn == 1 ? part : fold_scalar_constants(-part)))
    else
        ms, mfacs = _flatten_mul(part)
        d_f = Any[]
        p_f = Any[]
        mixed = Any[]
        for f in mfacs
            ff = freevars(f)
            if all(v -> stageof(senv, v) <= data_stage, ff)
                push!(d_f, f)
            elseif all(v -> stageof(senv, v) > data_stage, ff)
                push!(p_f, f)
            else
                push!(mixed, f)
            end
        end
        if isempty(mixed)
            push!(terms, (_rebuild_mul(sgn * ms, d_f), _rebuild_mul(1, p_f)))
        else
            push!(res_parts, (sgn, part))
        end
    end
    return nothing
end

function _separate_single_sum_branch!(
    terms::Vector{Tuple{Any,Any}},
    res_parts::Vector{Tuple{Int,Any}},
    sgn::Int,
    dom,
    iv::Variable,
    bterm,
    senv::StageEnv,
    data_stage::Stage,
    wl::Workload,
    stabilize::Bool,
)
    # Factor out `iv`-invariant multipliers on original compact `bterm` first (`c(Θ) * core(iv, D, Θ)`)
    ms, mfacs = _flatten_mul(bterm)
    tot_s = sgn * ms
    inv_facs = Any[]
    dep_facs = Any[]
    for f in mfacs
        if iv in freevars(f)
            push!(dep_facs, f)
        else
            push!(inv_facs, f)
        end
    end
    c_outer = _rebuild_mul(tot_s, inv_facs)

    if isempty(dep_facs)
        # Constant in `iv`: `length(dom) * c_outer`
        len_d = domain_length_expr(dom)
        push!(terms, (len_d, c_outer))
        return nothing
    end

    orig_dep_core = _rebuild_mul(1, dep_facs)
    # Desugar linear & broadcasted operations (`dot`, `X * β`, `(α .+ X * β)[i]`) into indexed `Sum` / `Tabulate`
    dep_core = fold_scalar_constants(desugar_linear_ops(orig_dep_core, senv))

    # 1. Pure data core (`freevars(dep_core) \ {iv}` all at `<= data_stage`)
    if all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(dep_core))
        fv_i = variable(var_name(iv))
        data_sum = if stabilize && orig_dep_core isa SymCall && orig_dep_core.op === log && length(orig_dep_core.args) == 1
            SumLog(dom, Lambda(fv_i, substitute(orig_dep_core.args[1], iv => fv_i)))
        else
            realize_contractions(Sum(dom, Lambda(fv_i, substitute(orig_dep_core, iv => fv_i))), senv)
        end
        cs, cfacs = _flatten_mul(c_outer)
        cd = Any[f for f in cfacs if all(v -> stageof(senv, v) <= data_stage, freevars(f))]
        cp = Any[f for f in cfacs if !all(v -> stageof(senv, v) <= data_stage, freevars(f))]
        push!(terms, (fold_scalar_constants(_rebuild_mul(cs, cd) * data_sum), _rebuild_mul(1, cp)))
        return nothing
    end

    # 2a. `xlogy(data(i), param)` / `xlog1py(data(i), param)` where `data(i)` is stage-known and `param` is `i`-invariant
    if (dep_core isa SymCall && (dep_core.op === xlogy || dep_core.op === xlog1py) && length(dep_core.args) == 2) &&
       all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(dep_core.args[1])) &&
       !(iv in freevars(dep_core.args[2]))
        fv_i = variable(var_name(iv))
        sum_a = !(iv in freevars(dep_core.args[1])) ?
                fold_scalar_constants(domain_length_expr(dom) * dep_core.args[1]) :
                Sum(dom, Lambda(fv_i, substitute(dep_core.args[1], iv => fv_i)))
        push!(terms, (1, fold_scalar_constants(c_outer * SymCall(dep_core.op, Any[sum_a, dep_core.args[2]]))))
        return nothing
    end

    # 2b. `xlogy(param, data(i))` / `xlog1py(param, data(i))` where `param` is `i`-invariant and `data(i)` is stage-known
    if (dep_core isa SymCall && dep_core.op === xlogy && length(dep_core.args) == 2) &&
       !(iv in freevars(dep_core.args[1])) &&
       all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(dep_core.args[2]))
        fv_i = variable(var_name(iv))
        slog = stabilize ? SumLog(dom, Lambda(fv_i, substitute(dep_core.args[2], iv => fv_i))) :
                           Sum(dom, Lambda(fv_i, log(substitute(dep_core.args[2], iv => fv_i))))
        push!(terms, (slog, fold_scalar_constants(c_outer * dep_core.args[1])))
        return nothing
    end

    if (dep_core isa SymCall && dep_core.op === xlog1py && length(dep_core.args) == 2) &&
       !(iv in freevars(dep_core.args[1])) &&
       all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(dep_core.args[2]))
        fv_i = variable(var_name(iv))
        slog1p = stabilize ? SumLog(dom, Lambda(fv_i, 1 + substitute(dep_core.args[2], iv => fv_i))) :
                             Sum(dom, Lambda(fv_i, log1p(substitute(dep_core.args[2], iv => fv_i))))
        push!(terms, (slog1p, fold_scalar_constants(c_outer * dep_core.args[1])))
        return nothing
    end

    # 3. Numerically stable centered quadratic & universal L2 Householder QR forms (`stabilize = true`, Pushback E!)
    if stabilize
        # 3a. 1D centered moments: `∑ (z(i) - μ)^2 = M2 + n * (μ - mean_z)^2` (O(1) memory)
        cq = _match_1d_centered_quadratic(dep_core, iv, senv, data_stage)
        if cq !== nothing
            z_ex, μ_ex = cq
            fv_i = variable(var_name(iv))
            w_sum = WelfordSummary(dom, Lambda(fv_i, substitute(z_ex, iv => fv_i)))
            n_w = GetIndex(w_sum, Any[1])
            mean_w = GetIndex(w_sum, Any[2])
            m2_w = GetIndex(w_sum, Any[3])
            stable_quad = m2_w + n_w * (μ_ex - mean_w)^2
            push!(terms, (1, fold_scalar_constants(c_outer * stable_quad)))
            return nothing
        end

        # 3b. Flat group-indexed 1D quadratic: `∑_{i=1}^n (z(i) - θ[group(i)])^2` -> `O(G)` scatter Welford!
        gq = _match_grouped_1d_quadratic(dep_core, iv, senv, data_stage)
        if gq !== nothing
            z_ex, g_ex, θ_vec, G_ex = gq
            fv_i1 = variable(var_name(iv))
            fv_i2 = variable(var_name(iv))
            sw = ScatterWelfordBuild(
                dom,
                G_ex,
                Lambda(fv_i1, substitute(g_ex, iv => fv_i1)),
                Lambda(fv_i2, substitute(z_ex, iv => fv_i2)),
            )
            ns_g = GetIndex(sw, Any[1])
            means_g = GetIndex(sw, Any[2])
            m2s_g = GetIndex(sw, Any[3])
            gv = variable(:g)
            group_loop = Sum(
                1:G_ex,
                Lambda(gv, GetIndex(m2s_g, Any[gv]) + GetIndex(ns_g, Any[gv]) * (GetIndex(θ_vec, Any[gv]) - GetIndex(means_g, Any[gv]))^2),
            )
            push!(res_parts, (1, fold_scalar_constants(c_outer * group_loop)))
            return nothing
        end

        # 3c. 1D centered affine regression: `∑ (y(i) - α - β*x(i))^2` via `WelfordCovMonoid` (O(1) memory)!
        rq = _match_1d_regression_quadratic(dep_core, iv, senv, data_stage)
        if rq !== nothing
            x_ex, y_ex, α_ex, β_ex = rq
            fv_i = variable(var_name(iv))
            wc = WelfordCovSummary(
                dom,
                Lambda(fv_i, TupleTerm(Any[substitute(x_ex, iv => fv_i), substitute(y_ex, iv => fv_i)])),
            )
            nw = GetIndex(wc, Any[1])
            mx = GetIndex(wc, Any[2])
            my = GetIndex(wc, Any[3])
            mxx = GetIndex(wc, Any[4])
            myy = GetIndex(wc, Any[5])
            cxy = GetIndex(wc, Any[6])
            r_perp_y = IfTerm(symgt(mxx, 0.0), myy - (cxy * cxy) / mxx, myy)
            beta_hat = IfTerm(symgt(mxx, 0.0), cxy / mxx, 0.0)
            slope_ssq = r_perp_y + mxx * (β_ex - beta_hat)^2
            mean_ssq = nw * (my - α_ex - β_ex * mx)^2
            push!(terms, (1, fold_scalar_constants(c_outer * (slope_ssq + mean_ssq))))
            return nothing
        end

        # 3d. Universal weighted/unweighted L2 affine least-squares centered Householder QR
        #     (handles intercept + 1 or many matrices + scalar predictors + weights + nonlinear data bases!)
        qr_ls = _try_stabilize_l2_least_squares(dom, iv, dep_core, c_outer, senv, data_stage, wl)
        if qr_ls !== nothing
            push!(res_parts, (1, qr_ls))
            return nothing
        end
    end

    # 4. General unified scalar + multi-index Cauchy `Sum` + Fubini + `Tabulate` separation!
    ibasis = _indexed_poly_expand(dep_core, iv, senv, data_stage)
    if ibasis !== nothing
        has_indexed = any(bt -> !isempty(bt.binders), ibasis)
        n_est = _estimate_dom_len(dom, senv, wl)
        tot_elems = sum(bt -> prod(bd -> _estimate_dom_len(bd[2], senv, wl), bt.binders; init = 1), ibasis; init = 0)
        mem_est = 8 * tot_elems
        worth_it = if has_indexed
            p_lin = maximum(bt -> isempty(bt.binders) ? 1 : _estimate_dom_len(bt.binders[1][2], senv, wl), ibasis; init = 1)
            setup_flops = Float64(n_est) * tot_elems
            eval_flops = Float64(wl.expected_evaluations) * tot_elems
            direct_flops = Float64(wl.expected_evaluations) * 2.0 * n_est * p_lin
            mem_est <= wl.memory_budget && (setup_flops + eval_flops) < direct_flops
        else
            mem_est <= wl.memory_budget && wl.expected_evaluations >= length(ibasis)
        end

        if worth_it
            for bt in ibasis
                if isempty(bt.binders)
                    fv_i = variable(var_name(iv))
                    data_red = if !(iv in freevars(bt.data_coeff))
                        fold_scalar_constants(domain_length_expr(dom) * bt.data_coeff)
                    elseif stabilize && bt.data_coeff isa SymCall && bt.data_coeff.op === log && length(bt.data_coeff.args) == 1
                        SumLog(dom, Lambda(fv_i, substitute(bt.data_coeff.args[1], iv => fv_i)))
                    else
                        realize_contractions(Sum(dom, Lambda(fv_i, substitute(bt.data_coeff, iv => fv_i))), senv)
                    end
                    push!(terms, (data_red, fold_scalar_constants(c_outer * bt.param_expr)))
                else
                    r = length(bt.binders)
                    fv_i = variable(var_name(iv))
                    t_vars = Variable[variable(var_name(bd[1])) for bd in bt.binders]
                    e_vars = Variable[variable(var_name(bd[1])) for bd in bt.binders]
                    doms_r = Any[bd[2] for bd in bt.binders]

                    d_subs = Dict{Variable,Any}(iv => fv_i)
                    p_subs = Dict{Variable,Any}()
                    for k in 1:r
                        d_subs[bt.binders[k][1]] = t_vars[k]
                        p_subs[bt.binders[k][1]] = e_vars[k]
                    end
                    d_body = substitute(bt.data_coeff, d_subs)
                    inner_sum = !(fv_i in freevars(d_body)) ?
                                fold_scalar_constants(domain_length_expr(dom) * d_body) :
                                Sum(dom, Lambda(fv_i, d_body))
                    tab_real = realize_contractions(Tabulate(doms_r, Lambda(Tuple(t_vars), inner_sum)), senv)

                    p_body = substitute(bt.param_expr, p_subs)
                    contract_ex = fold_scalar_constants(GetIndex(tab_real, Any[e_vars...]) * p_body)
                    for k in r:-1:1
                        contract_ex = Sum(doms_r[k], Lambda(e_vars[k], contract_ex))
                    end
                    contract_real = realize_contractions(contract_ex, senv)
                    push!(res_parts, (1, fold_scalar_constants(c_outer * contract_real)))
                end
            end
            return nothing
        end
    end

    # 5. Group-outer nested `Sum(G, @λ g -> Sum(1:m, @λ j -> ...))` where parameter depends on `g` (`iv`),
    #    so outer `g`-separation returned `nothing`, while inner `j`-loop CAN separate with `g` fixed at `data_stage`!
    if orig_dep_core isa Reduction && orig_dep_core.monoid isa SumMonoid &&
       orig_dep_core.map isa Lambda && length(orig_dep_core.map.vars) == 1
        sub_senv = StageEnv(
            merge(senv.stages, Dict{Variable,Stage}(iv => data_stage)),
            senv.default_stage,
            senv.dims,
        )
        inner_sep = separate(orig_dep_core, sub_senv; data_stage, workload = wl, stabilize)
        rebuilt_inner = separated_to_expr(inner_sep)
        fv_i = variable(var_name(iv))
        outer_rebuilt = Sum(dom, Lambda(fv_i, substitute(rebuilt_inner, iv => fv_i)))
        push!(res_parts, (1, fold_scalar_constants(c_outer * outer_rebuilt)))
        return nothing
    end

    # 6. Non-separable residual loop: preserve compact `orig_dep_core` (e.g. `-log1pexp(dot(view(X, i, :), β))`)
    fv_i = variable(var_name(iv))
    res_core = stabilize ? _stabilize_pointwise(orig_dep_core) : orig_dep_core
    rem_sum = Sum(dom, Lambda(fv_i, substitute(res_core, iv => fv_i)))
    push!(res_parts, (1, fold_scalar_constants(c_outer * rem_sum)))
    return nothing
end

function _stabilize_pointwise(t)
    if t isa SymCall
        args = Any[_stabilize_pointwise(a) for a in t.args]
        # `log(1 + exp(u))` or `log(exp(u) + 1)` -> `log1pexp(u)`
        if t.op === log && length(args) == 1 && args[1] isa SymCall && args[1].op === (+) && length(args[1].args) == 2
            a1, a2 = args[1].args[1], args[1].args[2]
            if (a1 == 1 || a1 == 1.0) && a2 isa SymCall && a2.op === exp && length(a2.args) == 1
                return SymCall(log1pexp, Any[a2.args[1]])
            elseif (a2 == 1 || a2 == 1.0) && a1 isa SymCall && a1.op === exp && length(a1.args) == 1
                return SymCall(log1pexp, Any[a1.args[1]])
            elseif (a1 == 1 || a1 == 1.0)
                return SymCall(log1p, Any[a2])
            elseif (a2 == 1 || a2 == 1.0)
                return SymCall(log1p, Any[a1])
            end
        end
        return SymCall(t.op, args)
    elseif t isa Lambda
        return Lambda(t.vars, _stabilize_pointwise(t.body))
    elseif t isa SymTerm && TI.isexpr(t)
        return construct_term(TI.operation(t), Any[_stabilize_pointwise(a) for a in TI.arguments(t)])
    end
    return t
end

###############################################################################
# Repeated-covariate grouping candidate (`group_residual_sums`, Acceptance Test #8!)

@inline function _flexible_dot(a::Tuple, b::AbstractVector)
    length(a) == length(b) || throw(DimensionMismatch("`_flexible_dot` length mismatch: $(length(a)) vs $(length(b))"))
    acc = zero(promote_type(eltype(a), eltype(b)))
    fb = firstindex(b)
    @inbounds for k in 1:length(a)
        acc = acc + a[k] * b[fb + k - 1]
    end
    return acc
end
@inline _flexible_dot(a::AbstractVector, b::Tuple) = _flexible_dot(b, a)
@inline _flexible_dot(a, b) = dot(a, b)

function _replace_dot_with_flexible(t)
    if t isa SymCall
        op = t.op === dot ? _flexible_dot : t.op
        return SymCall(op, Any[_replace_dot_with_flexible(a) for a in t.args])
    elseif t isa Lambda
        return Lambda(t.vars, _replace_dot_with_flexible(t.body))
    elseif t isa SymTerm && TI.isexpr(t)
        return construct_term(TI.operation(t), Any[_replace_dot_with_flexible(a) for a in TI.arguments(t)])
    end
    return t
end

function _extract_stage_data_leaves(t, iv::Variable, senv::StageEnv, data_stage::Stage, acc::Vector{Any})
    fvs = freevars(t)
    !(iv in fvs) && return nothing
    # Must reference at least one actual data variable besides `iv` itself (don't group bare `1:P` index `iv`!)
    has_data_var = any(v -> v !== iv && stageof(senv, v) <= data_stage, fvs)
    if has_data_var && all(v -> v === iv || stageof(senv, v) <= data_stage, fvs)
        any(e -> e == t, acc) || push!(acc, t)
        return nothing
    end
    if t isa Lambda
        iv in t.vars && return nothing
        _extract_stage_data_leaves(t.body, iv, senv, data_stage, acc)
    elseif t isa SymTerm && TI.isexpr(t)
        for a in TI.arguments(t)
            _extract_stage_data_leaves(a, iv, senv, data_stage, acc)
        end
    end
    return nothing
end

function _replace_exact_subterms(t, mapping::Vector{Pair{Any,Any}})
    for (pat, rep) in mapping
        t == pat && return rep
    end
    if t isa Lambda
        return Lambda(t.vars, _replace_exact_subterms(t.body, mapping))
    elseif t isa SymTerm && TI.isexpr(t)
        return construct_term(TI.operation(t), Any[_replace_exact_subterms(a, mapping) for a in TI.arguments(t)])
    end
    return t
end

# Canonicalize matrix row slices `X[i, :]` / `view(X, i, :)` into hashable `Tuple(X[i, :]))` keys
function _hashable_group_key(leaf)
    if (leaf isa GetIndex && length(leaf.indices) == 2 && leaf.indices[2] === Colon()) ||
       (leaf isa SymCall && leaf.op === Base.view && length(leaf.args) == 3 && leaf.args[3] === Colon())
        return SymCall(Tuple, Any[leaf])
    end
    return leaf
end

"""
    group_by_known_covariates(expr, senv::StageEnv; data_stage::Stage = STAGE_CONDITION)

Transform residual `Sum(I, @λ i -> F(k_1(i), …, k_r(i), Θ))` expressions where `i` enters
only through stage-known covariate expressions `k(i)` into a `GroupedSum` over unique
covariate patterns `u_j` with counts `c_j` (`O(m)` unique patterns instead of `O(n)` rows!).
"""
function group_by_known_covariates(raw_expr, senv::StageEnv; data_stage::Stage = STAGE_CONDITION)
    t = tosym(raw_expr)
    if t isa Reduction && t.monoid isa SumMonoid && is_finite_domain(t.domain) === true &&
       expr_stage(t.domain, senv) <= data_stage && t.map isa Lambda && length(t.map.vars) == 1
        iv = t.map.vars[1]
        body = t.map.body
        # Only group sums that actually still depend on dynamic parameters (`> data_stage`)
        if any(v -> v !== iv && stageof(senv, v) > data_stage, freevars(body))
            leaves = Any[]
            _extract_stage_data_leaves(body, iv, senv, data_stage, leaves)
            if !isempty(leaves)
                lam_b = Lambda(iv, body)
                u_var = _det_binder(:u_key, (:group_u, t.domain, lam_b), t.domain, lam_b)
                if length(leaves) == 1
                    key_i = _hashable_group_key(leaves[1])
                    new_body = _replace_dot_with_flexible(_replace_exact_subterms(body, Pair{Any,Any}[leaves[1] => u_var]))
                    if !(iv in freevars(new_body))
                        lam_k = Lambda(iv, key_i)
                        fv_i = _det_binder(var_name(iv), (:group_i, t.domain, lam_k), t.domain, lam_k, u_var)
                        gb = GroupBuild(t.domain, Lambda(fv_i, substitute(key_i, iv => fv_i)))
                        return GroupedSum(gb, Lambda(u_var, new_body))
                    end
                else
                    key_elems = Any[_hashable_group_key(lf) for lf in leaves]
                    mapping = Pair{Any,Any}[leaves[k] => GetIndex(u_var, Any[k]) for k in eachindex(leaves)]
                    new_body = _replace_dot_with_flexible(_replace_exact_subterms(body, mapping))
                    if !(iv in freevars(new_body))
                        lam_k = Lambda(iv, TupleTerm(key_elems))
                        fv_i = _det_binder(var_name(iv), (:group_i, t.domain, lam_k), t.domain, lam_k, u_var)
                        key_tup = TupleTerm(Any[substitute(ke, iv => fv_i) for ke in key_elems])
                        gb = GroupBuild(t.domain, Lambda(fv_i, key_tup))
                        return GroupedSum(gb, Lambda(u_var, new_body))
                    end
                end
            end
        end
    end
    if t isa Lambda
        return Lambda(t.vars, group_by_known_covariates(t.body, senv; data_stage))
    elseif t isa SymTerm && TI.isexpr(t)
        return construct_term(TI.operation(t), Any[group_by_known_covariates(a, senv; data_stage) for a in TI.arguments(t)])
    end
    return t
end
