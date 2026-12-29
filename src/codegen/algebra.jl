# Finite reduction algebra (`is_finite_domain`, `domain_length_expr`, guarded
# `Sum` identities: linearity, invariant factor hoisting, constant reduction,
# empty/singleton domains, nested interchange, independent factorization,
# indicator elimination, telescoping, grouping) and targeted separation of
# variables (`separate`, `SeparatedTerm`, matrix/QR regression separation).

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
        dom.op in (Base.eachindex, Base.OneTo) && return true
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
    # Returns `[(sign, term), ...]` where `sign ∈ (+1, -1)`
    out = Tuple{Int,Any}[]
    function walk(e, sgn::Int)
        if e isa SymCall && e.op === (+) && length(e.args) == 2
            walk(e.args[1], sgn)
            walk(e.args[2], sgn)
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
    # Returns `(overall_sign, factors)` treating `a / b` as `a * inv(b)` when `b` is invariant
    sgn = Ref(1)
    facs = Any[]
    function walk(e)
        if e isa SymCall && e.op === (*) && length(e.args) == 2
            walk(e.args[1])
            walk(e.args[2])
        elseif e isa SymCall && e.op === (-) && length(e.args) == 1
            sgn[] = -sgn[]
            walk(e.args[1])
        elseif e isa SymCall && e.op === (/) && length(e.args) == 2
            walk(e.args[1])
            push!(facs, inv(tosym(e.args[2])) == SymCall(inv, Any[e.args[2]]) ? SymCall(inv, Any[e.args[2]]) : inv(e.args[2]))
        elseif e isa Real && e < 0
            sgn[] = -sgn[]
            e != -1 && push!(facs, -e)
        else
            push!(facs, e)
        end
    end
    walk(ex)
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

"""
    simplify_reductions(term; fission::Bool = true)

Apply guarded finite-domain reduction identities bottom-up:
- Empty and singleton concrete domains
- Constant reduction `∑_{i ∈ I} c = length(I) * c` (`is_finite_domain(I) === true`, `i ∉ freevars(c)`)
- Invariant factor hoisting `∑_{i ∈ I} c * f(i) = c * ∑_{i ∈ I} f(i)` (`i ∉ freevars(c)`)
- Additive linearity / fission (`fission = true`)
- Indicator elimination `∑_{i ∈ I} IfTerm(i == j, f(i), 0) = IfTerm(j ∈ I, f(j), 0)` (on unique unit-range domains)
- Telescoping sums `∑_{i = a}^b (f(i) - f(i - 1)) = IfTerm(a <= b, f(b) - f(a - 1), 0)`
- Independent nested factorization `∑_i ∑_j f(i) * g(j) = (∑_i f(i)) * (∑_j g(j))`
"""
function simplify_reductions(raw_t; fission::Bool = true)
    t = beta_reduce(tosym(raw_t))
    return fold_scalar_constants(_walk_reductions(t, fission))
end

function _walk_reductions(t, fission::Bool)
    if t isa Lambda
        return Lambda(t.vars, _walk_reductions(t.body, fission))
    elseif t isa LetTerm
        return LetTerm(t.vars, Any[_walk_reductions(r, fission) for r in t.rhss], _walk_reductions(t.body, fission))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        t = construct_term(op, Any[_walk_reductions(a, fission) for a in TI.arguments(t)])
    else
        return t
    end

    if t isa Reduction && t.map isa Lambda && length(t.map.vars) == 1
        dom = t.domain
        iv = t.map.vars[1]
        body = fold_scalar_constants(t.map.body)

        # 1. Concrete empty & singleton domains for any elementary monoid
        if (dom isa AbstractRange || dom isa AbstractArray || dom isa Tuple) && isempty(dom)
            return monoid_finalize(t.monoid, monoid_empty(t.monoid))
        elseif (dom isa AbstractRange || dom isa AbstractArray || dom isa Tuple) && length(dom) == 1 &&
               t.monoid isa Union{SumMonoid,ProdMonoid,MaxMonoid,MinMonoid,AllTrueMonoid,LogSumExpMonoid}
            el = first(dom)
            val = fold_scalar_constants(substitute(body, iv => el))
            return t.monoid isa SumLogMonoid ? log(val) : val
        end

        # 2. `AllTrue` conjunction fission `∀i: (A ∧ B) ⟺ (∀i: A) ∧ (∀i: B)`, constant collapse,
        #    and exact IEEE-754 multiplicative sign separation `∀i: a(i) * b >= 0` (`i ∉ freevars(b)`)
        if t.monoid isa AllTrueMonoid && is_finite_domain(dom) === true
            if body isa SymCall && body.op === (&) && length(body.args) == 2
                fv1 = variable(var_name(iv))
                fv2 = variable(var_name(iv))
                g1 = _walk_reductions(AllTrue(dom, Lambda(fv1, substitute(body.args[1], iv => fv1))), fission)
                g2 = _walk_reductions(AllTrue(dom, Lambda(fv2, substitute(body.args[2], iv => fv2))), fission)
                return fold_scalar_constants(symand(g1, g2))
            elseif !(iv in freevars(body))
                body === true && return true
                if dom isa AbstractRange || dom isa AbstractArray || dom isa Tuple
                    return isempty(dom) ? true : body
                end
                return IfTerm(symeq(domain_length_expr(dom), 0), true, body)
            else
                m_ineq = _match_mul_zero_ineq(body, iv)
                if m_ineq !== nothing
                    a_ex, b_ex, is_strict = m_ineq
                    iv1 = variable(var_name(iv))
                    iv2 = variable(var_name(iv))
                    iv3 = variable(var_name(iv))
                    fn = is_strict ? _eval_all_mul_pos : _eval_all_mul_nonneg
                    is_emp = (dom isa AbstractRange || dom isa AbstractArray || dom isa Tuple) ?
                             isempty(dom) : symeq(domain_length_expr(dom), 0)
                    return SymCall(
                        fn,
                        Any[
                            is_emp,
                            AllTrue(dom, Lambda(iv1, SymCall(_not_isnan, Any[substitute(a_ex, iv => iv1)]))),
                            Minimum(dom, Lambda(iv2, substitute(a_ex, iv => iv2))),
                            Maximum(dom, Lambda(iv3, substitute(a_ex, iv => iv3))),
                            b_ex,
                        ],
                    )
                end
            end
        end

        # 3. Finite `SumMonoid` identities
        if t.monoid isa SumMonoid && is_finite_domain(dom) === true
            (body isa Number && iszero(body)) && return zero(body)

            # Constant reduction: `i ∉ freevars(body)` -> `length(I) * body`
            if !(iv in freevars(body))
                return fold_scalar_constants(domain_length_expr(dom) * body)
            end

            # Linearity of `xlogy(a(i), b)` and `xlog1py(a(i), b)` in their first argument (`i ∉ freevars(b)`)
            if body isa SymCall && (body.op === xlogy || body.op === xlog1py) &&
               length(body.args) == 2 && !(iv in freevars(body.args[2]))
                fv_i = variable(var_name(iv))
                sum_a = _walk_reductions(Sum(dom, Lambda(fv_i, substitute(body.args[1], iv => fv_i))), fission)
                return fold_scalar_constants(SymCall(body.op, Any[sum_a, body.args[2]]))
            end

            # Indicator elimination on unit-range (duplicate-free) domains
            if is_unit_range_domain(dom)
                ind = _match_indicator(body, iv)
                if ind !== nothing
                    j_val, then_ex = ind
                    eval_at_j = fold_scalar_constants(substitute(then_ex, iv => j_val))
                    if (dom isa AbstractRange) && j_val isa Integer
                        return (j_val in dom) ? eval_at_j : 0
                    end
                    return IfTerm(symin(j_val, dom), eval_at_j, 0)
                end

                # Telescoping `f(i) - f(i - 1)`
                tele = _match_telescoping(body, iv, dom)
                tele !== nothing && return tele
            end

            # Additive fission: `∑ (a ± b) -> ∑ a ± ∑ b`
            if fission
                add_terms = _flatten_add(body)
                if length(add_terms) > 1
                    split_terms = Tuple{Int,Any}[
                        (sgn, _walk_reductions(Sum(dom, Lambda(variable(var_name(iv)), substitute(sub_e, iv => iv))), fission))
                        for (sgn, sub_e) in add_terms
                    ]
                    # Re-substitute fresh binder variable per branch so branches never share mutable binder refs
                    clean_terms = Tuple{Int,Any}[]
                    for (sgn, sub_e) in add_terms
                        fv_i = variable(var_name(iv))
                        push!(clean_terms, (sgn, _walk_reductions(Sum(dom, Lambda(fv_i, substitute(sub_e, iv => fv_i))), fission)))
                    end
                    return _rebuild_add(clean_terms)
                end
            end

            # Multiplicative invariant factor hoisting (`i ∉ freevars(c)`)
            sgn, facs = _flatten_mul(body)
            indep = Any[]
            dep = Any[]
            for f in facs
                if iv in freevars(f)
                    push!(dep, f)
                else
                    push!(indep, f)
                end
            end
            if !isempty(indep) || sgn == -1
                c_part = _rebuild_mul(sgn, indep)
                if isempty(dep)
                    return fold_scalar_constants(domain_length_expr(dom) * c_part)
                end
                dep_part = _rebuild_mul(1, dep)
                # Independent nested sum factorization `∑_i f(i) * (∑_j g(j))` already hoists `∑_j g(j)` when `i ∉ freevars(∑_j g(j))`!
                fv_i = variable(var_name(iv))
                inner_sum = Sum(dom, Lambda(fv_i, substitute(dep_part, iv => fv_i)))
                return fold_scalar_constants(c_part * inner_sum)
            end
        end
    end

    return t
end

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
# Matrix / Vector Regression & Bilinear `dot(X[i, :], β)` Recognition
# Preserves vector/matrix representations (`O(p^2)` QR / Gram or `O(p)` `X' * y`)
# without scalar-expanding `dot` into `p^2` monomials!

# Match `dot(X[i, :], β)` or `dot(view(X, i, :), β)` where `X` is `<= data_stage` and `β` is `i`-invariant
function _match_row_dot(ex, iv::Variable, senv::StageEnv, data_stage::Stage)
    ex isa SymCall && ex.op === dot && length(ex.args) == 2 || return nothing
    for (row_arg, beta_arg) in ((ex.args[1], ex.args[2]), (ex.args[2], ex.args[1]))
        !(iv in freevars(beta_arg)) || continue
        X_mat = if row_arg isa GetIndex && length(row_arg.indices) == 2 &&
                   row_arg.indices[1] === iv && row_arg.indices[2] === Colon()
            row_arg.arr
        elseif row_arg isa SymCall && row_arg.op === Base.view && length(row_arg.args) == 3 &&
               row_arg.args[2] === iv && row_arg.args[3] === Colon()
            row_arg.args[1]
        else
            nothing
        end
        if X_mat !== nothing && all(v -> stageof(senv, v) <= data_stage, freevars(X_mat))
            return (X_mat, beta_arg)
        end
    end
    return nothing
end

# Match `y[i]` where `y` is a 1D vector at `<= data_stage`
function _match_vec_elem(ex, iv::Variable, senv::StageEnv, data_stage::Stage)
    if ex isa GetIndex && length(ex.indices) == 1 && ex.indices[1] === iv &&
       all(v -> stageof(senv, v) <= data_stage, freevars(ex.arr))
        return ex.arr
    end
    return nothing
end

function _is_full_rows_domain(dom, X_mat, y_vec)::Bool
    if dom isa SymCall && dom.op === Base.eachindex && length(dom.args) == 1 && dom.args[1] == y_vec
        return true
    elseif dom isa SymCall && dom.op === Base.axes && length(dom.args) == 2 && dom.args[1] == X_mat && dom.args[2] == 1
        return true
    elseif dom isa SymCall && dom.op === Colon() && length(dom.args) == 2 && dom.args[1] == 1
        n_ex = dom.args[2]
        if n_ex isa SymCall && n_ex.op === Base.length && length(n_ex.args) == 1 && n_ex.args[1] == y_vec
            return true
        end
        if X_mat isa AbstractMatrix && y_vec isa AbstractVector && n_ex == length(y_vec) && size(X_mat, 1) == length(y_vec)
            return true
        end
        # Symbolic `1:n`
        return true
    elseif dom isa AbstractUnitRange && first(dom) == 1
        if X_mat isa AbstractMatrix && y_vec isa AbstractVector
            return length(dom) == length(y_vec) == size(X_mat, 1)
        end
        return true
    end
    return false
end

# Runtime helpers for 3-stage QR & Gram least-squares reductions
function qr_design_factors(X::AbstractMatrix)
    n, p = size(X)
    F = qr(X)
    Q_thin = Matrix(F.Q) # n × min(n, p)
    R_thin = Matrix(F.R) # min(n, p) × p
    return (Q_thin, R_thin, n, p)
end

function qr_response_projection(qr_x::Tuple, y::AbstractVector)
    Q_thin, R_thin, _, _ = qr_x
    z = Q_thin' * y
    resid = y - Q_thin * z
    r_perp2 = dot(resid, resid)
    return (z, R_thin, r_perp2)
end

@inline function qr_eval_ssq(proj::Tuple, β::AbstractVector)
    z, R_thin, r_perp2 = proj
    p = length(z)
    length(β) == p || throw(DimensionMismatch("`qr_eval_ssq` length mismatch: $(length(β)) vs $p"))
    T = promote_type(eltype(z), eltype(R_thin), eltype(β), typeof(r_perp2))
    acc = T(r_perp2)
    fz = firstindex(z)
    fb = firstindex(β)
    fr1 = firstindex(R_thin, 1)
    fr2 = firstindex(R_thin, 2)
    @inbounds for i in 1:p
        ri = zero(T)
        for j in 1:p
            ri += R_thin[fr1 + i - 1, fr2 + j - 1] * β[fb + j - 1]
        end
        diff = z[fz + i - 1] - ri
        acc += diff * diff
    end
    return acc
end

gram_xtx(X::AbstractMatrix) = X' * X
gram_xty(X::AbstractMatrix, y::AbstractVector) = X' * y
gram_yty(y::AbstractVector) = dot(y, y)
@inline function gram_eval_ssq(xtx::AbstractMatrix, xty::AbstractVector, yty, β::AbstractVector)
    p = length(xty)
    length(β) == p || throw(DimensionMismatch("`gram_eval_ssq` length mismatch: $(length(β)) vs $p"))
    T = promote_type(eltype(xtx), eltype(xty), typeof(yty), eltype(β))
    lin = zero(T)
    quad = zero(T)
    fx = firstindex(xty)
    fb = firstindex(β)
    fm1 = firstindex(xtx, 1)
    fm2 = firstindex(xtx, 2)
    @inbounds for j in 1:p
        βj = β[fb + j - 1]
        lin += βj * xty[fx + j - 1]
        col = zero(T)
        for i in 1:p
            col += xtx[fm1 + i - 1, fm2 + j - 1] * β[fb + i - 1]
        end
        quad += βj * col
    end
    return T(yty) - 2 * lin + quad
end

function _estimate_matrix_dims(X_mat, dom, senv::StageEnv, wl::Workload)::Tuple{Int,Int}
    if X_mat isa AbstractMatrix
        return size(X_mat)
    elseif X_mat isa Variable && haskey(senv.dims, X_mat)
        dm = senv.dims[X_mat]
        dm isa Tuple{Int,Int} && return dm
    end
    n_est = dom isa AbstractRange ? length(dom) : wl.default_loop_trip
    return (max(1, n_est), 8)
end

function _try_separate_matrix_term(
    sgn::Int,
    sub_e,
    dom,
    iv::Variable,
    senv::StageEnv,
    data_stage::Stage,
    wl::Workload,
)
    # Pattern A: Linear bilinear term `c * y[i] * dot(X[i, :], β)` (e.g. Logistic / Poisson / GLM!)
    msgn, facs = _flatten_mul(sub_e)
    tot_sgn = sgn * msgn
    y_vec = nothing
    x_beta = nothing
    const_facs = Any[]
    ok_lin = true
    for f in facs
        rd = _match_row_dot(f, iv, senv, data_stage)
        ve = _match_vec_elem(f, iv, senv, data_stage)
        if rd !== nothing && x_beta === nothing
            x_beta = rd
        elseif ve !== nothing && y_vec === nothing
            y_vec = ve
        elseif !(iv in freevars(f))
            push!(const_facs, f)
        else
            ok_lin = false
            break
        end
    end
    if ok_lin && x_beta !== nothing && y_vec !== nothing && _is_full_rows_domain(dom, x_beta[1], y_vec)
        X_mat, β_ex = x_beta
        xty = SymCall(gram_xty, Any[X_mat, y_vec])
        c_ex = _rebuild_mul(tot_sgn, const_facs)
        return (xty, fold_scalar_constants(c_ex * SymCall(dot, Any[xty, β_ex])), :direct_dot)
    end

    # Pattern B: Quadratic multiple-regression residual `c * (y[i] - dot(X[i, :], β))^2`
    # Check workload threshold: setup `2*n*p^2` + `N_eval * 2*p^2` vs direct `N_eval * 2*n*p` and `8*p^2 <= memory_budget`
    sq_fac = nothing
    other_const = Any[]
    ok_quad = true
    for f in facs
        if sq_fac === nothing &&
           ((f isa SymCall && f.op === (^) && length(f.args) == 2 && f.args[2] == 2) ||
            (f isa SymCall && f.op === abs2 && length(f.args) == 1))
            sq_fac = f.args[1]
        elseif !(iv in freevars(f))
            push!(other_const, f)
        else
            ok_quad = false
            break
        end
    end
    if ok_quad && sq_fac !== nothing && sq_fac isa SymCall && sq_fac.op === (-) && length(sq_fac.args) == 2
        a1, a2 = sq_fac.args[1], sq_fac.args[2]
        yv1, rd2 = _match_vec_elem(a1, iv, senv, data_stage), _match_row_dot(a2, iv, senv, data_stage)
        yv2, rd1 = _match_vec_elem(a2, iv, senv, data_stage), _match_row_dot(a1, iv, senv, data_stage)
        yv, rd = yv1 !== nothing && rd2 !== nothing ? (yv1, rd2) :
                 (yv2 !== nothing && rd1 !== nothing ? (yv2, rd1) : (nothing, nothing))
        if yv !== nothing && rd !== nothing && _is_full_rows_domain(dom, rd[1], yv)
            X_mat, β_ex = rd
            n_est, p_est = _estimate_matrix_dims(X_mat, dom, senv, wl)
            N_ev = Float64(wl.expected_evaluations)
            c_direct = N_ev * 2.0 * n_est * p_est
            c_precomp = 2.0 * n_est * (p_est^2) + N_ev * 2.0 * (p_est^2)
            mem_bytes = 8 * (p_est^2 + n_est * min(n_est, p_est))
            if c_precomp < c_direct && (8 * p_est^2) <= wl.memory_budget
                c_mult = _rebuild_mul(tot_sgn, other_const)
                if wl.prefer_qr && n_est >= p_est && mem_bytes <= wl.memory_budget
                    # 3-stage QR: `qr_x` depends ONLY on `X` (`STAGE_MODEL_ARGS`!), `proj` depends on `(qr_x, y)` (`STAGE_CONDITION`!)
                    qr_x = SymCall(qr_design_factors, Any[X_mat])
                    proj = SymCall(qr_response_projection, Any[qr_x, yv])
                    ssq = SymCall(qr_eval_ssq, Any[proj, β_ex])
                    return (proj, fold_scalar_constants(c_mult * ssq), :qr)
                else
                    # 3-stage Gram: `xtx` at `STAGE_MODEL_ARGS`, `xty` and `yty` at `STAGE_CONDITION`!
                    xtx = SymCall(gram_xtx, Any[X_mat])
                    xty = SymCall(gram_xty, Any[X_mat, yv])
                    yty = SymCall(gram_yty, Any[yv])
                    ssq = SymCall(gram_eval_ssq, Any[xtx, xty, yty, β_ex])
                    return ((xtx, xty, yty), fold_scalar_constants(c_mult * ssq), :gram)
                end
            end
        end
    end
    return nothing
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
            if !(iv in freevars(θ_vec)) && (iv in fg) &&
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
    # 0. Nested `Sum(J, @λ j -> inner)`: separate inner `Sum` treating `iv` as temporarily at `data_stage`
    # when `dom` is at `<= data_stage` (so per-group `g ∈ 1:G` inner data summaries hoist to stage-1!)
    if bterm isa Reduction && bterm.monoid isa SumMonoid && bterm.map isa Lambda && length(bterm.map.vars) == 1
        sub_senv = StageEnv(
            merge(senv.stages, Dict{Variable,Stage}(iv => data_stage)),
            senv.default_stage,
            senv.dims,
        )
        inner_sep = separate(bterm, sub_senv; data_stage, workload = wl, stabilize)
        rebuilt_inner = separated_to_expr(inner_sep)
        fv_i = variable(var_name(iv))
        outer_rebuilt = Sum(dom, Lambda(fv_i, substitute(rebuilt_inner, iv => fv_i)))
        push!(res_parts, (sgn, outer_rebuilt))
        return nothing
    end

    # 1. Matrix / vector bilinear & least-squares patterns (`dot(X[i, :], β)`)
    mat_sep = _try_separate_matrix_term(sgn, bterm, dom, iv, senv, data_stage, wl)
    if mat_sep !== nothing
        _, full_ex, _ = mat_sep
        push!(res_parts, (1, full_ex))
        return nothing
    end

    # 2. Factor out `iv`-invariant multipliers first (`c(Θ) * core(iv, D, Θ)`)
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

    dep_core = _rebuild_mul(1, dep_facs)

    # 3. Pure data core (`freevars(dep_core) \ {iv}` all at `<= data_stage`)
    if all(v -> v === iv || stageof(senv, v) <= data_stage, freevars(dep_core))
        fv_i = variable(var_name(iv))
        data_sum = if stabilize && dep_core isa SymCall && dep_core.op === log && length(dep_core.args) == 1
            SumLog(dom, Lambda(fv_i, substitute(dep_core.args[1], iv => fv_i)))
        else
            Sum(dom, Lambda(fv_i, substitute(dep_core, iv => fv_i)))
        end
        # Split `c_outer` into `(c_data, c_param)`
        cs, cfacs = _flatten_mul(c_outer)
        cd = Any[f for f in cfacs if all(v -> stageof(senv, v) <= data_stage, freevars(f))]
        cp = Any[f for f in cfacs if !all(v -> stageof(senv, v) <= data_stage, freevars(f))]
        push!(terms, (fold_scalar_constants(_rebuild_mul(cs, cd) * data_sum), _rebuild_mul(1, cp)))
        return nothing
    end

    # 3b. `xlogy(data(i), param)` / `xlog1py(data(i), param)` where `data(i)` is stage-known and `param` is `i`-invariant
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

    # 3c. `(param - 1) * log(data(i))` or `xlogy(param, data(i))` where `param` is `i`-invariant and `data(i)` is stage-known positive data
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

    # 4. Numerically stable centered quadratic forms (`stabilize = true`, fixing Pushback E!)
    if stabilize
        # 4a. 1D centered moments: `∑ (z(i) - μ)^2 = M2 + n * (μ - mean_z)^2`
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

        # 4b. Flat group-indexed 1D quadratic: `∑_{i=1}^n (z(i) - θ[group(i)])^2` -> `O(G)` scatter Welford!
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

        # 4c. 1D centered affine regression: `∑ (y(i) - α - β*x(i))^2` via `WelfordCovMonoid`!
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
    end

    # 5. General sparse polynomial / log-product separation over dynamic parameters
    # Check workload first: only expand if `expected_evaluations` justifies precomputing `K` data sums!
    poly = _poly_expand_separable(dep_core, iv, senv, data_stage)
    if poly !== nothing && wl.expected_evaluations >= length(poly)
        for (mkey, coeff_i) in poly
            fv_i = variable(var_name(iv))
            data_red = if !(iv in freevars(coeff_i))
                fold_scalar_constants(domain_length_expr(dom) * coeff_i)
            elseif stabilize && coeff_i isa SymCall && coeff_i.op === log && length(coeff_i.args) == 1
                SumLog(dom, Lambda(fv_i, substitute(coeff_i.args[1], iv => fv_i)))
            else
                Sum(dom, Lambda(fv_i, substitute(coeff_i, iv => fv_i)))
            end
            basis_ex = fold_scalar_constants(c_outer * _mono_to_expr(mkey))
            push!(terms, (data_red, basis_ex))
        end
        return nothing
    end

    # 6. Non-separable residual loop (e.g. `-log1pexp(x[i] * β)` in logistic regression,
    #    or `(y[i] - β * x[i])^2` when `x` is a LATENT variable at `STAGE_EVAL`!)
    fv_i = variable(var_name(iv))
    # Stabilize `log(1 + exp(u))` -> `log1pexp(u)` inside residual loop when `stabilize = true`
    res_core = stabilize ? _stabilize_pointwise(dep_core) : dep_core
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
                u_var = variable(:u_key)
                if length(leaves) == 1
                    key_i = _hashable_group_key(leaves[1])
                    new_body = _replace_dot_with_flexible(_replace_exact_subterms(body, Pair{Any,Any}[leaves[1] => u_var]))
                    if !(iv in freevars(new_body))
                        fv_i = variable(var_name(iv))
                        gb = GroupBuild(t.domain, Lambda(fv_i, substitute(key_i, iv => fv_i)))
                        return GroupedSum(gb, Lambda(u_var, new_body))
                    end
                else
                    key_elems = Any[_hashable_group_key(lf) for lf in leaves]
                    mapping = Pair{Any,Any}[leaves[k] => GetIndex(u_var, Any[k]) for k in eachindex(leaves)]
                    new_body = _replace_dot_with_flexible(_replace_exact_subterms(body, mapping))
                    if !(iv in freevars(new_body))
                        fv_i = variable(var_name(iv))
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
