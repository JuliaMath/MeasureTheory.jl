# `TermInterface` v2 registration and structural equality/hashing for measure-specific
# `MeasureTheory.Symbolic` nodes (extending `SymbolicCodegen`).

import TermInterface as TI

kw(k::Symbol, v) = KwArg(k, v)

TI.isexpr(::ZeroMeasure) = false
TI.iscall(::ZeroMeasure) = false

TI.operation(::KwArg) = kw
TI.arguments(e::KwArg) = Any[e.key, e.val]

TI.operation(d::Dist) = d.ctor
TI.arguments(d::Dist) = Any[d.args..., d.kwargs...]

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

SymbolicCodegen.construct_term(::typeof(kw), args) = KwArg(args[1]::Symbol, args[2])
function SymbolicCodegen.construct_term(op::Type{<:MeasureBase.AbstractMeasure}, args)
    kws = KwArg[]
    pos = Any[]
    for a in args
        if a isa KwArg
            push!(kws, a)
        else
            push!(pos, a)
        end
    end
    if isempty(kws) && !isempty(pos) && op <: MeasureBase.ParameterizedMeasure
        inst = op(pos...)
        return tosym(inst)::Dist
    end
    return Dist(op, kws, pos)
end

SymbolicCodegen.construct_term(::Type{LogMonomialPotential}, args) = LogMonomialPotential(args[1], args[2], args[3], args[4])
SymbolicCodegen.construct_term(::Type{QuadraticPotential1D}, args) = QuadraticPotential1D(args[1], args[2], args[3], args[4])
SymbolicCodegen.construct_term(::Type{LebesgueTerm}, args) = isempty(args) ? LebesgueTerm() : LebesgueTerm(args[1])
SymbolicCodegen.construct_term(::Type{CountingTerm}, args) = isempty(args) ? CountingTerm() : CountingTerm(args[1])
SymbolicCodegen.construct_term(::Type{DiracTerm}, args) = DiracTerm(args[1])
SymbolicCodegen.construct_term(::Type{HalfTerm}, args) = HalfTerm(args[1])
SymbolicCodegen.construct_term(::Type{Scale}, args) = Scale(args[1], args[2])
SymbolicCodegen.construct_term(::Type{Weight}, args) = Weight(args[1], args[2])
SymbolicCodegen.construct_term(::Type{LogWeight}, args) = LogWeight(args[1], args[2])
SymbolicCodegen.construct_term(::Type{RestrictTerm}, args) = RestrictTerm(args[1], args[2])
SymbolicCodegen.construct_term(::Type{Superpose}, args) = Superpose(collect(Any, args))
SymbolicCodegen.construct_term(::Type{Product}, args) = Product(collect(Any, args))
SymbolicCodegen.construct_term(::Type{NamedProduct}, args) =
    NamedProduct(args[1]::Tuple{Vararg{Symbol}}, collect(Any, @view args[2:end]))
SymbolicCodegen.construct_term(::Type{Power}, args) = Power(args[1], args[2])
SymbolicCodegen.construct_term(::Type{IndexedProduct}, args) = IndexedProduct(args[1], args[2])
SymbolicCodegen.construct_term(::Type{SymPushforward}, args) = SymPushforward(args[1], args[2])
SymbolicCodegen.construct_term(::Type{SymBind}, args) = SymBind(args[1], args[2])
SymbolicCodegen.construct_term(::Type{Joint}, args) =
    length(args) == 2 ? Joint(args[1], args[2]) : Joint(args[1], args[2], args[3]::Symbol)
SymbolicCodegen.construct_term(::Type{Scan}, args) = Scan(args[1], args[2], args[3])
SymbolicCodegen.construct_term(::Type{Mass}, args) = Mass(args[1])
SymbolicCodegen.construct_term(::Type{LogMass}, args) = LogMass(args[1])
SymbolicCodegen.construct_term(::Type{Integral}, args) = Integral(args[1], args[2])
SymbolicCodegen.construct_term(::Type{Marginal}, args) = Marginal(args[1], args[2])
SymbolicCodegen.construct_term(::Type{Disintegrate}, args) =
    length(args) == 2 ? Disintegrate(args[1], args[2]) : Disintegrate(args[1], args[2], args[3])
SymbolicCodegen.construct_term(::Type{Conditioned}, args) =
    length(args) == 3 ? Conditioned(args[1], args[2], args[3]) : Conditioned(args[1], args[2], args[3], args[4])
SymbolicCodegen.construct_term(::Type{Normalize}, args) = Normalize(args[1])
SymbolicCodegen.construct_term(::Type{NormalizeAndMass}, args) = NormalizeAndMass(args[1])
SymbolicCodegen.construct_term(::Type{LogDensity}, args) = LogDensity(args[1], args[2])
SymbolicCodegen.construct_term(::Type{LogDensityRel}, args) = LogDensityRel(args[1], args[2], args[3])

const _build_symterm = SymbolicCodegen.construct_term
