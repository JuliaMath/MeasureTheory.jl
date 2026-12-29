# Standalone interpreter / materializer for `MeasureTheory.Symbolic` expressions.
# Converts closed symbolic terms into concrete Julia values and concrete
# `MeasureBase` / `MeasureTheory` measures without touching `Metatheory` or `EGraph`.

struct _SymbolicCallable
    lambda::Lambda
    env::Dict{Variable,Any}
end

function (sc::_SymbolicCallable)(args...)
    length(args) == length(sc.lambda.vars) ||
        throw(ArgumentError("Symbolic Lambda expected $(length(sc.lambda.vars)) arguments, got $(length(args))"))
    sub_env = copy(sc.env)
    for (v, a) in zip(sc.lambda.vars, args)
        sub_env[v] = a
    end
    return materialize(sc.lambda.body, sub_env)
end

"""
    materialize(term, env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)

Evaluate a symbolic expression, map, measure, kernel, or basic query into a
concrete Julia object or `MeasureBase.AbstractMeasure` under variable assignment `env`.
Keyword arguments bind free variables matching `var_name(v)` when unambiguous.
"""
function materialize(
    raw_term,
    env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}();
    kwargs...,
)
    t = tosym(raw_term)
    full_env = Dict{Variable,Any}(k => v for (k, v) in env)
    if !isempty(kwargs)
        fvs = freevars(t)
        by_name = Dict{Symbol,Vector{Variable}}()
        for fv in fvs
            push!(get!(Vector{Variable}, by_name, var_name(fv)), fv)
        end
        for (k, v) in kwargs
            matches = get(by_name, k, Variable[])
            length(matches) > 1 &&
                throw(ArgumentError("Ambiguous free variable name `:$k` in materialize; pass `Variable => val` in `env`"))
            length(matches) == 1 && (full_env[matches[1]] = v)
        end
    end
    return _eval_sym(t, full_env)
end

function _eval_sym(t, env::Dict{Variable,Any})
    if t isa Variable
        haskey(env, t) || throw(ArgumentError("Unbound symbolic variable `$t` during materialize"))
        return env[t]
    elseif t isa Lambda
        return _SymbolicCallable(t, copy(env))
    elseif t isa OpaqueMap
        return t.f
    elseif t isa Apply
        fn = _eval_sym(t.fn, env)
        args = Any[_eval_sym(a, env) for a in t.args]
        return fn(args...)
    elseif t isa SymCall
        args = Any[_eval_sym(a, env) for a in t.args]
        return t.op(args...)
    elseif t isa GetIndex
        arr = _eval_sym(t.arr, env)
        idxs = Any[_eval_sym(i, env) for i in t.indices]
        return getindex(arr, idxs...)
    elseif t isa GetField
        obj = _eval_sym(t.obj, env)
        return getproperty(obj, t.field)
    elseif t isa TupleTerm
        return Tuple(Any[_eval_sym(e, env) for e in t.elems])
    elseif t isa NamedTupleTerm
        vals = Tuple(Any[_eval_sym(v, env) for v in t.vals])
        return NamedTuple{t.names}(vals)
    elseif t isa IfTerm
        c = _eval_sym(t.cond, env)
        return Bool(c) ? _eval_sym(t.then_branch, env) : _eval_sym(t.else_branch, env)
    elseif t isa LogMonomialPotential
        x = _eval_sym(t.var, env)
        a = _eval_sym(t.a, env)
        b = _eval_sym(t.b, env)
        c = _eval_sym(t.c, env)
        return MeasureTheory._xlogy(a, x) + MeasureTheory._xlog1py(b, -x) + c
    elseif t isa QuadraticPotential1D
        x = _eval_sym(t.var, env)
        J = _eval_sym(t.J, env)
        h = _eval_sym(t.h, env)
        c = _eval_sym(t.c, env)
        return -0.5 * J * x^2 + h * x + c
    elseif t isa LebesgueTerm
        return MeasureBase.Lebesgue(_eval_sym(t.domain, env))
    elseif t isa CountingTerm
        dom = _eval_sym(t.domain, env)
        return dom === MeasureBase.ℤ ? MeasureBase.CountingBase() : MeasureBase.Counting(dom)
    elseif t isa DiracTerm
        return MeasureBase.Dirac(_eval_sym(t.atom, env))
    elseif t isa HalfTerm
        return MeasureBase.half(_eval_sym(t.base, env))
    elseif t isa Dist
        pos = Any[_eval_sym(a, env) for a in t.args]
        if isempty(t.kwargs)
            return t.ctor(pos...)
        else
            kw_nt = NamedTuple{Tuple(kw.key for kw in t.kwargs)}(Tuple(_eval_sym(kw.val, env) for kw in t.kwargs))
            return t.ctor(pos...; kw_nt...)
        end
    elseif t isa Scale
        c = MeasureBase.asnonstatic(_eval_sym(t.factor, env))
        b = _eval_sym(t.base, env)
        c < 0 && throw(ArgumentError("Scale factor must be nonnegative, got $c"))
        return MeasureBase.weightedmeasure(Float64(log(float(c))), b)
    elseif t isa Weight
        w_raw = _eval_sym(t.potential, env)
        b = _eval_sym(t.base, env)
        if w_raw isa Number
            w = MeasureBase.asnonstatic(w_raw)
            return MeasureBase.weightedmeasure(Float64(log(float(w))), b)
        end
        return MeasureBase.mintegrate(w_raw, b)
    elseif t isa LogWeight
        lp_raw = _eval_sym(t.logpotential, env)
        b = _eval_sym(t.base, env)
        if lp_raw isa Number
            lp = MeasureBase.asnonstatic(lp_raw)
            return MeasureBase.weightedmeasure(Float64(lp), b)
        end
        return MeasureBase.mintegrate_exp(lp_raw, b)
    elseif t isa RestrictTerm
        p = _eval_sym(t.predicate, env)
        b = _eval_sym(t.base, env)
        return MeasureBase.restrict(p, b)
    elseif t isa Superpose
        cs = Any[_eval_sym(c, env) for c in t.components]
        return MeasureBase.superpose(cs...)
    elseif t isa Product
        fs = Tuple(Any[_eval_sym(f, env) for f in t.factors])
        return MeasureBase.productmeasure(fs)
    elseif t isa NamedProduct
        fs = Tuple(Any[_eval_sym(f, env) for f in t.factors])
        return MeasureBase.productmeasure(NamedTuple{t.names}(fs))
    elseif t isa Power
        b = _eval_sym(t.base, env)
        d = _eval_sym(t.dims, env)
        return MeasureBase.powermeasure(b, d)
    elseif t isa IndexedProduct
        inds = _eval_sym(t.index_set, env)
        k = _eval_sym(t.kernel, env)
        return MeasureTheory.For(k, inds)
    elseif t isa SymPushforward
        f = _eval_sym(t.map, env)
        b = _eval_sym(t.base, env)
        # Non-invertible maps (like projections or diagonal `x -> (x, x)`) push root measure forward
        inv_f = InverseFunctions.inverse(f)
        style = inv_f isa InverseFunctions.NoInverse ? MeasureBase.PushfwdRootMeasure() : MeasureBase.AdaptRootMeasure()
        return MeasureBase.pushfwd(f, b, style)
    elseif t isa SymBind
        b = _eval_sym(t.base, env)
        k = _eval_sym(t.kernel, env)
        return MeasureBase.mbind(k, b)
    elseif t isa Joint
        b = _eval_sym(t.base, env)
        k = _eval_sym(t.kernel, env)
        fc = t.combinator === :merge ? merge : tuple
        return MeasureBase.mbind(k, b, fc)
    elseif t isa Mass
        m = _eval_sym(t.measure, env)
        return MeasureBase.massof(m)
    elseif t isa LogMass
        m = _eval_sym(t.measure, env)
        ms = MeasureBase.massof(m)
        return ms isa MeasureBase.AbstractUnknownMass ? ms : log(float(MeasureBase.asnonstatic(ms)))
    elseif t isa Normalize
        m = _eval_sym(t.measure, env)
        return LinearAlgebra.normalize(m)
    elseif t isa LogDensity
        m = _eval_sym(t.measure, env)
        x = _eval_sym(t.point, env)
        return DensityInterface.logdensityof(m, x)
    elseif t isa LogDensityRel
        μ = _eval_sym(t.target, env)
        ν = _eval_sym(t.base, env)
        x = _eval_sym(t.point, env)
        return MeasureBase.logdensity_rel(μ, ν, x)
    end
    return t
end
