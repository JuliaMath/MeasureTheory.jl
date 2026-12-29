# Structural equality, hashing, TermInterface v2 protocol, free-variable analysis,
# capture-avoiding substitution, beta reduction, and alpha canonicalization.

import TermInterface as TI

kw(k::Symbol, v) = KwArg(k, v)

###############################################################################
# Structural `==`, `isequal`, and `hash` on all `SymTerm` nodes

_eq(a, b) = typeof(a) === typeof(b) && isequal(a, b)
_eq(a::SymTerm, b::SymTerm) = a == b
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

Base.:(==)(::ZeroMeasure, ::ZeroMeasure) = true
Base.isequal(::ZeroMeasure, ::ZeroMeasure) = true
Base.hash(::ZeroMeasure, h::UInt) = xor(h, 0x5a65726f4d % UInt)

for T in (
    Lambda, Apply, SymCall, GetIndex, GetField, TupleTerm, NamedTupleTerm, IfTerm,
    LogMonomialPotential, QuadraticPotential1D, KwArg, LebesgueTerm, CountingTerm,
    DiracTerm, Dist, HalfTerm, Scale, Weight, LogWeight, RestrictTerm, Superpose,
    Product, NamedProduct, Power, IndexedProduct, SymPushforward, SymBind, Joint, Scan,
    Mass, LogMass, Integral, Marginal, Disintegrate, Conditioned, Normalize,
    NormalizeAndMass, LogDensity, LogDensityRel,
)
    fnames = fieldnames(T)
    tag = hash(nameof(T), 0x53796d5465726d % UInt)
    eq_exprs = [:(_eq(getfield(a, $(QuoteNode(f))), getfield(b, $(QuoteNode(f))))) for f in fnames]
    eq_body = isempty(eq_exprs) ? :(true) : foldr((x, y) -> :($x && $y), eq_exprs)
    hash_body = foldl((acc, f) -> :(_h(getfield(x, $(QuoteNode(f))), $acc)), fnames; init = :(xor(h, $tag)))
    @eval begin
        Base.:(==)(a::$T, b::$T) = $eq_body
        Base.isequal(a::$T, b::$T) = a == b
        Base.hash(x::$T, h::UInt) = $hash_body
    end
end

###############################################################################
# `TermInterface.jl` v2 implementation

TI.isexpr(::Variable) = false
TI.isexpr(::OpaqueMap) = false
TI.isexpr(::ZeroMeasure) = false
TI.isexpr(::SymTerm) = true

TI.iscall(::Variable) = false
TI.iscall(::OpaqueMap) = false
TI.iscall(::ZeroMeasure) = false
TI.iscall(::SymTerm) = true

TI.operation(::KwArg) = kw
TI.arguments(e::KwArg) = Any[e.key, e.val]

TI.operation(c::SymCall) = c.op
TI.arguments(c::SymCall) = c.args

TI.operation(d::Dist) = d.ctor
TI.arguments(d::Dist) = Any[d.args..., d.kwargs...]

TI.operation(::Lambda) = Lambda
TI.arguments(l::Lambda) = Any[Tuple(l.vars), l.body]

TI.operation(::Apply) = Apply
TI.arguments(a::Apply) = Any[a.fn, a.args...]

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

TI.operation(::LogMonomialPotential) = LogMonomialPotential
TI.arguments(p::LogMonomialPotential) = Any[p.var, p.a, p.b, p.c]

TI.operation(::QuadraticPotential1D) = QuadraticPotential1D
TI.arguments(p::QuadraticPotential1D) = Any[p.var, p.J, p.h, p.c]

TI.operation(::LebesgueTerm) = LebesgueTerm
TI.arguments(l::LebesgueTerm) = Any[l.domain]

TI.operation(::CountingTerm) = CountingTerm
TI.arguments(c::CountingTerm) = Any[c.domain]

TI.operation(::DiracTerm) = DiracTerm
TI.arguments(d::DiracTerm) = Any[d.atom]

TI.operation(::HalfTerm) = HalfTerm
TI.arguments(h::HalfTerm) = Any[h.base]

TI.operation(::Scale) = Scale
TI.arguments(s::Scale) = Any[s.factor, s.base]

TI.operation(::Weight) = Weight
TI.arguments(w::Weight) = Any[w.potential, w.base]

TI.operation(::LogWeight) = LogWeight
TI.arguments(w::LogWeight) = Any[w.logpotential, w.base]

TI.operation(::RestrictTerm) = RestrictTerm
TI.arguments(r::RestrictTerm) = Any[r.predicate, r.base]

TI.operation(::Superpose) = Superpose
TI.arguments(s::Superpose) = s.components

TI.operation(::Product) = Product
TI.arguments(p::Product) = p.factors

TI.operation(::NamedProduct) = NamedProduct
TI.arguments(np::NamedProduct) = Any[np.names, np.factors...]

TI.operation(::Power) = Power
TI.arguments(p::Power) = Any[p.base, p.dims]

TI.operation(::IndexedProduct) = IndexedProduct
TI.arguments(ip::IndexedProduct) = Any[ip.index_set, ip.kernel]

TI.operation(::SymPushforward) = SymPushforward
TI.arguments(pf::SymPushforward) = Any[pf.map, pf.base]

TI.operation(::SymBind) = SymBind
TI.arguments(b::SymBind) = Any[b.base, b.kernel]

TI.operation(::Joint) = Joint
TI.arguments(j::Joint) = Any[j.base, j.kernel, j.combinator]

TI.operation(::Scan) = Scan
TI.arguments(s::Scan) = Any[s.init, s.kernel, s.index_set]

TI.operation(::Mass) = Mass
TI.arguments(q::Mass) = Any[q.measure]

TI.operation(::LogMass) = LogMass
TI.arguments(q::LogMass) = Any[q.measure]

TI.operation(::Integral) = Integral
TI.arguments(q::Integral) = Any[q.integrand, q.measure]

TI.operation(::Marginal) = Marginal
TI.arguments(q::Marginal) = Any[q.measure, q.coords]

TI.operation(::Disintegrate) = Disintegrate
TI.arguments(q::Disintegrate) = Any[q.measure, q.target, q.reference]

TI.operation(::Conditioned) = Conditioned
TI.arguments(q::Conditioned) = Any[q.measure, q.target, q.obs, q.reference]

TI.operation(::Normalize) = Normalize
TI.arguments(q::Normalize) = Any[q.measure]

TI.operation(::NormalizeAndMass) = NormalizeAndMass
TI.arguments(q::NormalizeAndMass) = Any[q.measure]

TI.operation(::LogDensity) = LogDensity
TI.arguments(q::LogDensity) = Any[q.measure, q.point]

TI.operation(::LogDensityRel) = LogDensityRel
TI.arguments(q::LogDensityRel) = Any[q.target, q.base, q.point]

TI.head(t::SymTerm) = TI.operation(t)
TI.children(t::SymTerm) = Any[TI.operation(t), TI.arguments(t)...]
TI.metadata(::SymTerm) = nothing

function _build_symterm(op, args)::SymTerm
    op === kw && return KwArg(args[1]::Symbol, args[2])
    if op isa Type && op <: MeasureBase.AbstractMeasure
        kws = KwArg[]
        pos = Any[]
        for a in args
            if a isa KwArg
                push!(kws, a)
            else
                push!(pos, a)
            end
        end
        # Convert concrete positional calls like `Normal(μ, σ)` if no kwargs given
        if isempty(kws) && !isempty(pos) && op <: MeasureBase.ParameterizedMeasure
            inst = op(pos...)
            return tosym(inst)::Dist
        end
        return Dist(op, kws, pos)
    end
    op === Lambda && return Lambda(Variable[v for v in args[1]], args[2])
    op === Apply && return Apply(args[1], collect(Any, @view args[2:end]))
    op === GetIndex && return GetIndex(args[1], collect(Any, @view args[2:end]))
    op === GetField && return GetField(args[1], args[2]::Symbol)
    op === TupleTerm && return TupleTerm(collect(Any, args))
    op === NamedTupleTerm && return NamedTupleTerm(args[1]::Tuple{Vararg{Symbol}}, collect(Any, @view args[2:end]))
    op === IfTerm && return IfTerm(args[1], args[2], args[3])
    op === LogMonomialPotential && return LogMonomialPotential(args[1], args[2], args[3], args[4])
    op === QuadraticPotential1D && return QuadraticPotential1D(args[1], args[2], args[3], args[4])
    op === LebesgueTerm && return (isempty(args) ? LebesgueTerm() : LebesgueTerm(args[1]))
    op === CountingTerm && return (isempty(args) ? CountingTerm() : CountingTerm(args[1]))
    op === DiracTerm && return DiracTerm(args[1])
    op === HalfTerm && return HalfTerm(args[1])
    op === Scale && return Scale(args[1], args[2])
    op === Weight && return Weight(args[1], args[2])
    op === LogWeight && return LogWeight(args[1], args[2])
    op === RestrictTerm && return RestrictTerm(args[1], args[2])
    op === Superpose && return Superpose(collect(Any, args))
    op === Product && return Product(collect(Any, args))
    op === NamedProduct && return NamedProduct(args[1]::Tuple{Vararg{Symbol}}, collect(Any, @view args[2:end]))
    op === Power && return Power(args[1], args[2])
    op === IndexedProduct && return IndexedProduct(args[1], args[2])
    op === SymPushforward && return SymPushforward(args[1], args[2])
    op === SymBind && return SymBind(args[1], args[2])
    op === Joint && return (length(args) == 2 ? Joint(args[1], args[2]) : Joint(args[1], args[2], args[3]::Symbol))
    op === Scan && return Scan(args[1], args[2], args[3])
    op === Mass && return Mass(args[1])
    op === LogMass && return LogMass(args[1])
    op === Integral && return Integral(args[1], args[2])
    op === Marginal && return Marginal(args[1], args[2])
    op === Disintegrate && return (length(args) == 2 ? Disintegrate(args[1], args[2]) : Disintegrate(args[1], args[2], args[3]))
    op === Conditioned && return (length(args) == 3 ? Conditioned(args[1], args[2], args[3]) : Conditioned(args[1], args[2], args[3], args[4]))
    op === Normalize && return Normalize(args[1])
    op === NormalizeAndMass && return NormalizeAndMass(args[1])
    op === LogDensity && return LogDensity(args[1], args[2])
    op === LogDensityRel && return LogDensityRel(args[1], args[2], args[3])
    return SymCall(op, collect(Any, args))
end

TI.maketerm(::Type{<:SymTerm}, op, args, _) = _build_symterm(op, args)

###############################################################################
# Free variables, capture-avoiding substitution, beta reduction, alpha equivalence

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
        # Drop bindings shadowed by `t.vars`
        active = Dict{Variable,Any}()
        for (k, v) in subs
            k in t.vars || (active[k] = v)
        end
        isempty(active) && return t
        # Check for variable capture against free vars of active replacements
        fv_body = freevars(t.body)
        has_active_in_body = any(k -> k in fv_body, keys(active))
        has_active_in_body || return t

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
        return changed ? _build_symterm(op, new_args) : t
    end
    return t
end

"""
    rename(term, old::Variable => new::Variable)

Rename occurrences of free variable `old` to `new` (capture-avoiding).
"""
rename(term, p::Pair{Variable,Variable}) = substitute(term, p)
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
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        new_args = Any[beta_reduce(a) for a in TI.arguments(t)]
        return _build_symterm(op, new_args)
    end
    return t
end

"""
    alphacanonicalize(term)

Renumber all bound `Variable`s deterministically (`Variable(1, :_b1)`, `Variable(2, :_b2)`, …)
in pre-order binder encounter order while leaving free variables unchanged.
Two terms are alpha-equivalent iff `alphacanonicalize(t1) == alphacanonicalize(t2)`.
"""
function alphacanonicalize(term)
    counter = Ref{UInt64}(0)
    return _alpha_walk(term, Dict{Variable,Variable}(), counter)
end

function _alpha_walk(t, env::Dict{Variable,Variable}, counter::Base.RefValue{UInt64})
    if t isa Variable
        return get(env, t, t)
    elseif t isa Lambda
        inner_env = copy(env)
        canon_vars = Vector{Variable}(undef, length(t.vars))
        for (i, bv) in enumerate(t.vars)
            counter[] += UInt64(1)
            cid = counter[]
            cv = Variable(cid, Symbol(:_b, cid))
            canon_vars[i] = cv
            inner_env[bv] = cv
        end
        return Lambda(canon_vars, _alpha_walk(t.body, inner_env, counter))
    elseif t isa SymTerm && TI.isexpr(t)
        op = TI.operation(t)
        new_args = Any[_alpha_walk(a, env, counter) for a in TI.arguments(t)]
        return _build_symterm(op, new_args)
    end
    return t
end

"""
    alphaequiv(a, b) -> Bool

Return `true` iff `a` and `b` are equal up to alpha-renaming of bound variables.
"""
alphaequiv(a, b)::Bool = alphacanonicalize(tosym(a)) == alphacanonicalize(tosym(b))
