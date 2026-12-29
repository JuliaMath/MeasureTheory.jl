# Standalone interpreter / materializer for `MeasureTheory.Symbolic` expressions,
# extending `SymbolicCodegen.eval_scalar` (`eval_ext_term`) with measure & query nodes.

"""
    materialize(term, env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)

Evaluate a symbolic expression, map, reduction, measure, kernel, or basic query into a
concrete Julia object or `MeasureBase.AbstractMeasure` under variable assignment `env`.
"""
function materialize(
    raw_term,
    env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}();
    kwargs...,
)
    return SymbolicCodegen.eval_scalar(raw_term, env; kwargs...)
end

function SymbolicCodegen.eval_ext_term(t::AbstractMeasureSymTerm, env::Dict{Variable,Any})
    _ev(x) = SymbolicCodegen._eval_core(x, env)
    if t isa LogMonomialPotential
        x = _ev(t.var)
        a = _ev(t.a)
        b = _ev(t.b)
        c = _ev(t.c)
        return MeasureTheory._xlogy(a, x) + MeasureTheory._xlog1py(b, -x) + c
    elseif t isa QuadraticPotential1D
        x = _ev(t.var)
        J = _ev(t.J)
        h = _ev(t.h)
        c = _ev(t.c)
        return -0.5 * J * x^2 + h * x + c
    elseif t isa LebesgueTerm
        return MeasureBase.Lebesgue(_ev(t.domain))
    elseif t isa CountingTerm
        dom = _ev(t.domain)
        return dom === MeasureBase.ℤ ? MeasureBase.CountingBase() : MeasureBase.Counting(dom)
    elseif t isa DiracTerm
        return MeasureBase.Dirac(_ev(t.atom))
    elseif t isa HalfTerm
        return MeasureBase.half(_ev(t.base))
    elseif t isa Dist
        pos = Any[_ev(a) for a in t.args]
        if isempty(t.kwargs)
            return t.ctor(pos...)
        else
            kw_nt = NamedTuple{Tuple(kw.key for kw in t.kwargs)}(Tuple(_ev(kw.val) for kw in t.kwargs))
            return t.ctor(pos...; kw_nt...)
        end
    elseif t isa Scale
        c = MeasureBase.asnonstatic(_ev(t.factor))
        b = _ev(t.base)
        c < 0 && throw(ArgumentError("Scale factor must be nonnegative, got $c"))
        return MeasureBase.weightedmeasure(Float64(log(float(c))), b)
    elseif t isa Weight
        w_raw = _ev(t.potential)
        b = _ev(t.base)
        if w_raw isa Number
            w = MeasureBase.asnonstatic(w_raw)
            return MeasureBase.weightedmeasure(Float64(log(float(w))), b)
        end
        return MeasureBase.mintegrate(w_raw, b)
    elseif t isa LogWeight
        lp_raw = _ev(t.logpotential)
        b = _ev(t.base)
        if lp_raw isa Number
            lp = MeasureBase.asnonstatic(lp_raw)
            return MeasureBase.weightedmeasure(Float64(lp), b)
        end
        return MeasureBase.mintegrate_exp(lp_raw, b)
    elseif t isa RestrictTerm
        p = _ev(t.predicate)
        b = _ev(t.base)
        return MeasureBase.restrict(p, b)
    elseif t isa Superpose
        cs = Any[_ev(c) for c in t.components]
        return MeasureBase.superpose(cs...)
    elseif t isa Product
        fs = Tuple(Any[_ev(f) for f in t.factors])
        return MeasureBase.productmeasure(fs)
    elseif t isa NamedProduct
        fs = Tuple(Any[_ev(f) for f in t.factors])
        return MeasureBase.productmeasure(NamedTuple{t.names}(fs))
    elseif t isa Power
        b = _ev(t.base)
        d = _ev(t.dims)
        return MeasureBase.powermeasure(b, d)
    elseif t isa IndexedProduct
        inds = _ev(t.index_set)
        k = _ev(t.kernel)
        return MeasureTheory.For(k, inds)
    elseif t isa SymPushforward
        f = _ev(t.map)
        b = _ev(t.base)
        inv_f = InverseFunctions.inverse(f)
        style = inv_f isa InverseFunctions.NoInverse ? MeasureBase.PushfwdRootMeasure() : MeasureBase.AdaptRootMeasure()
        return MeasureBase.pushfwd(f, b, style)
    elseif t isa SymBind
        b = _ev(t.base)
        k = _ev(t.kernel)
        return MeasureBase.mbind(k, b)
    elseif t isa Joint
        b = _ev(t.base)
        k = _ev(t.kernel)
        fc = t.combinator === :merge ? merge : tuple
        return MeasureBase.mbind(k, b, fc)
    elseif t isa Mass
        m = _ev(t.measure)
        return MeasureBase.massof(m)
    elseif t isa LogMass
        m = _ev(t.measure)
        ms = MeasureBase.massof(m)
        return ms isa MeasureBase.AbstractUnknownMass ? ms : log(float(MeasureBase.asnonstatic(ms)))
    elseif t isa Normalize
        m = _ev(t.measure)
        return LinearAlgebra.normalize(m)
    elseif t isa LogDensity
        m = _ev(t.measure)
        x = _ev(t.point)
        return DensityInterface.logdensityof(m, x)
    elseif t isa LogDensityRel
        μ = _ev(t.target)
        ν = _ev(t.base)
        x = _ev(t.point)
        return MeasureBase.logdensity_rel(μ, ν, x)
    end
    return t
end
