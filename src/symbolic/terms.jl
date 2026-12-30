# Symbolic measure and kernel constructors for MeasureTheory.Symbolic.

struct KwArg <: AbstractMeasureSymTerm
    key::Symbol
    val::Any

    KwArg(key::Symbol, val) = new(key, tosym(val))
end
SymbolicCodegen.sortof(::KwArg) = SORT_POINT
Base.show(io::IO, kw::KwArg) = print(io, kw.key, " = ", kw.val)

struct ZeroMeasure <: AbstractMeasureSymTerm end
SymbolicCodegen.sortof(::ZeroMeasure) = SORT_MEASURE
Base.show(io::IO, ::ZeroMeasure) = print(io, "ZeroMeasure()")

struct LebesgueTerm <: AbstractMeasureSymTerm
    domain::Any
end
LebesgueTerm() = LebesgueTerm(MeasureBase.ℝ)
SymbolicCodegen.sortof(::LebesgueTerm) = SORT_MEASURE
Base.show(io::IO, l::LebesgueTerm) = print(io, "Lebesgue(", l.domain, ")")

struct CountingTerm <: AbstractMeasureSymTerm
    domain::Any
end
CountingTerm() = CountingTerm(MeasureBase.ℤ)
SymbolicCodegen.sortof(::CountingTerm) = SORT_MEASURE
Base.show(io::IO, c::CountingTerm) = print(io, "Counting(", c.domain, ")")

struct DiracTerm <: AbstractMeasureSymTerm
    atom::Any
    DiracTerm(a) = new(tosym(a))
end
SymbolicCodegen.sortof(::DiracTerm) = SORT_MEASURE
Base.show(io::IO, d::DiracTerm) = print(io, "Dirac(", d.atom, ")")

"""
    Dist(ctor, kwargs::Vector{KwArg}, args::Vector{Any})

Symbolic parametric statistical family term (e.g. `Normal`, `Beta`, `Binomial`, `BetaBinomial`).
"""
struct Dist <: AbstractMeasureSymTerm
    ctor::Any
    kwargs::Vector{KwArg}
    args::Vector{Any}

    function Dist(ctor, kwargs::AbstractVector{KwArg} = KwArg[], args::AbstractVector = Any[])
        # Sort keyword arguments canonically by key name so `Normal(σ=s, μ=m) == Normal(μ=m, σ=s)`
        sorted_kws = sort(KwArg[kw for kw in kwargs]; by = kw -> kw.key)
        return new(ctor, sorted_kws, Any[tosym(a) for a in args])
    end
end
SymbolicCodegen.sortof(::Dist) = SORT_MEASURE

function Base.show(io::IO, d::Dist)
    cname = d.ctor isa Type ? string(nameof(d.ctor)) : string(d.ctor)
    print(io, cname, "(")
    parts = Any[d.args..., d.kwargs...]
    join(io, parts, ", ")
    print(io, ")")
end

struct HalfTerm <: AbstractMeasureSymTerm
    base::Any
    HalfTerm(b) = new(tosym(b))
end
SymbolicCodegen.sortof(::HalfTerm) = SORT_MEASURE
Base.show(io::IO, h::HalfTerm) = print(io, "Half(", h.base, ")")

"""
    Scale(factor, base)

Scalar multiplication of a measure `factor * base` (`factor >= 0`, including `Inf`).
"""
struct Scale <: AbstractMeasureSymTerm
    factor::Any
    base::Any
    Scale(c, b) = new(tosym(c), tosym(b))
end
SymbolicCodegen.sortof(::Scale) = SORT_MEASURE
Base.show(io::IO, s::Scale) = print(io, "Scale(", s.factor, ", ", s.base, ")")

"""
    Weight(potential, base)

Measure weighted by a nonnegative potential function `w(x) * base(dx)`.
"""
struct Weight <: AbstractMeasureSymTerm
    potential::Any
    base::Any
    Weight(w, b) = new(tosym(w), tosym(b))
end
SymbolicCodegen.sortof(::Weight) = SORT_MEASURE
Base.show(io::IO, w::Weight) = print(io, "Weight(", w.potential, ", ", w.base, ")")

"""
    LogWeight(logpotential, base)

Measure weighted by `exp(ℓ(x)) * base(dx)` (scalar log-weight or `Lambda` log-potential).
"""
struct LogWeight <: AbstractMeasureSymTerm
    logpotential::Any
    base::Any
    LogWeight(ℓ, b) = new(tosym(ℓ), tosym(b))
end
SymbolicCodegen.sortof(::LogWeight) = SORT_MEASURE
Base.show(io::IO, w::LogWeight) = print(io, "LogWeight(", w.logpotential, ", ", w.base, ")")

struct RestrictTerm <: AbstractMeasureSymTerm
    predicate::Any
    base::Any
    RestrictTerm(p, b) = new(tosym(p), tosym(b))
end
SymbolicCodegen.sortof(::RestrictTerm) = SORT_MEASURE
Base.show(io::IO, r::RestrictTerm) = print(io, "Restrict(", r.predicate, ", ", r.base, ")")

struct Superpose <: AbstractMeasureSymTerm
    components::Vector{Any}
    Superpose(cs::AbstractVector) = new(Any[tosym(c) for c in cs])
end
Superpose(c1, c2, rest...) = Superpose(Any[c1, c2, rest...])
SymbolicCodegen.sortof(::Superpose) = SORT_MEASURE

function Base.show(io::IO, s::Superpose)
    print(io, "Superpose(")
    join(io, s.components, ", ")
    print(io, ")")
end

"""
    Product(factors::Vector{Any})

Independent tuple product `μ₁ ⊗ μ₂ ⊗ ⋯`.
"""
struct Product <: AbstractMeasureSymTerm
    factors::Vector{Any}
    Product(fs::AbstractVector) = new(Any[tosym(f) for f in fs])
end
Product(f1, f2, rest...) = Product(Any[f1, f2, rest...])
SymbolicCodegen.sortof(::Product) = SORT_MEASURE

function Base.show(io::IO, p::Product)
    print(io, "Product(")
    join(io, p.factors, ", ")
    print(io, ")")
end

"""
    NamedProduct(names::Tuple{Vararg{Symbol}}, factors::Vector{Any})

Independent `NamedTuple`-valued product `(k₁ = μ₁) ⊗ (k₂ = μ₂) ⊗ ⋯`.
"""
struct NamedProduct <: AbstractMeasureSymTerm
    names::Tuple{Vararg{Symbol}}
    factors::Vector{Any}

    function NamedProduct(names::Tuple{Vararg{Symbol}}, factors::AbstractVector)
        length(names) == length(factors) ||
            throw(ArgumentError("NamedProduct names and factors must have equal length"))
        return new(names, Any[tosym(f) for f in factors])
    end
end
NamedProduct(nt::NamedTuple{N}) where {N} = NamedProduct(N, collect(Any, values(nt)))
SymbolicCodegen.sortof(::NamedProduct) = SORT_MEASURE

function Base.show(io::IO, np::NamedProduct)
    print(io, "NamedProduct((")
    for (i, (k, f)) in enumerate(zip(np.names, np.factors))
        i > 1 && print(io, ", ")
        print(io, k, " = ", f)
    end
    length(np.names) == 1 && print(io, ",")
    print(io, "))")
end

"""
    Power(base, dims)

IID product measure `base^dims`.
"""
struct Power <: AbstractMeasureSymTerm
    base::Any
    dims::Any
    Power(b, d) = new(tosym(b), tosym(d))
end
SymbolicCodegen.sortof(::Power) = SORT_MEASURE
Base.show(io::IO, p::Power) = print(io, "Power(", p.base, ", ", p.dims, ")")

"""
    IndexedProduct(index_set, kernel)

Indexed independent product `⨂_{i ∈ index_set} kernel(i)`.
"""
struct IndexedProduct <: AbstractMeasureSymTerm
    index_set::Any
    kernel::Any
    IndexedProduct(I, k) = new(tosym(I), tosym(k))
end
SymbolicCodegen.sortof(::IndexedProduct) = SORT_MEASURE
Base.show(io::IO, ip::IndexedProduct) = print(io, "IndexedProduct(", ip.index_set, ", ", ip.kernel, ")")

"""
    SymPushforward(map, base)

Symbolic pushforward measure `map_* base` (also constructed via `pushfwd(map, base)` or `map ⋄ base`).
"""
struct SymPushforward <: AbstractMeasureSymTerm
    map::Any
    base::Any
    SymPushforward(f, b) = new(tosym(f), tosym(b))
end
SymbolicCodegen.sortof(::SymPushforward) = SORT_MEASURE
Base.show(io::IO, pf::SymPushforward) = print(io, "SymPushforward(", pf.map, ", ", pf.base, ")")

"""
    SymBind(base, kernel)

Symbolic monadic measure bind `base >>= kernel` (integrating out `base`'s variate).
"""
struct SymBind <: AbstractMeasureSymTerm
    base::Any
    kernel::Any
    SymBind(b, k) = new(tosym(b), tosym(k))
end
SymbolicCodegen.sortof(::SymBind) = SORT_MEASURE
Base.show(io::IO, b::SymBind) = print(io, "SymBind(", b.base, ", ", b.kernel, ")")

"""
    Joint(base, kernel, combinator = :tuple)

Dependent product `(base ⋉ kernel)(dx, dy) = base(dx) kernel(x, dy)`.
`combinator` is `:tuple` (yielding `(x, y)`) or `:merge` (yielding `merge(x, y)` on `NamedTuple`s).
"""
struct Joint <: AbstractMeasureSymTerm
    base::Any
    kernel::Any
    combinator::Symbol

    function Joint(b, k, comb::Symbol = :tuple)
        comb in (:tuple, :merge) ||
            throw(ArgumentError("Joint combinator must be :tuple or :merge, got :$comb"))
        return new(tosym(b), tosym(k), comb)
    end
end
SymbolicCodegen.sortof(::Joint) = SORT_MEASURE
Base.show(io::IO, j::Joint) =
    j.combinator === :tuple ? print(io, "Joint(", j.base, ", ", j.kernel, ")") :
                              print(io, "Joint(", j.base, ", ", j.kernel, ", :", j.combinator, ")")

"""
    Scan(init, kernel, index_set)

Markov / autoregressive sequential trajectory measure over `index_set`:
`x₁ ~ init`, `x_t ~ kernel(t, x_{t-1})` (or `kernel(x_{t-1})`).
"""
struct Scan <: AbstractMeasureSymTerm
    init::Any
    kernel::Any
    index_set::Any
    Scan(init, k, I) = new(tosym(init), tosym(k), tosym(I))
end
SymbolicCodegen.sortof(::Scan) = SORT_MEASURE
Base.show(io::IO, s::Scan) = print(io, "Scan(", s.init, ", ", s.kernel, ", ", s.index_set, ")")

###############################################################################
# `tosym`: Lift MeasureBase/MeasureTheory measures into `SymbolicCodegen.SymTerm`

SymbolicCodegen.contains_ext_sym(::MeasureBase.AbstractMeasure) = true
SymbolicCodegen.sym_measure_pow(a::SymTerm, b) = Power(a, b)
SymbolicCodegen.is_ext_finite_domain(::Union{MeasureBase.IntegerValues,MeasureBase.RealValues}) = false
SymbolicCodegen.is_ext_finite_domain(c::CountingTerm) = SymbolicCodegen.is_finite_domain(c.domain)
function SymbolicCodegen.is_ext_finite_domain(dom::MeasureBase.BoundedInts)
    l = MeasureBase.asnonstatic(dom.lower)
    u = MeasureBase.asnonstatic(dom.upper)
    return (l isa Real && u isa Real && isfinite(l) && isfinite(u))
end

function SymbolicCodegen.tosym(d::MeasureBase.ParameterizedMeasure{N}) where {N}
    ctor = Base.typename(typeof(d)).wrapper
    pars = MeasureBase.paramsof(d)
    kws = KwArg[KwArg(k, tosym(getfield(pars, k))) for k in N]
    return Dist(ctor, kws, Any[])
end

SymbolicCodegen.tosym(d::MeasureBase.Lebesgue) = LebesgueTerm(d.support)
SymbolicCodegen.tosym(::MeasureBase.LebesgueBase) = LebesgueTerm(MeasureBase.ℝ)
SymbolicCodegen.tosym(d::MeasureBase.Counting) = CountingTerm(d.support)
SymbolicCodegen.tosym(::MeasureBase.CountingBase) = CountingTerm(MeasureBase.ℤ)
SymbolicCodegen.tosym(d::MeasureBase.Dirac) = DiracTerm(tosym(d.x))
SymbolicCodegen.tosym(d::MeasureBase.Half) = HalfTerm(tosym(MeasureBase.unhalf(d)))

function SymbolicCodegen.tosym(d::MeasureBase.PowerMeasure)
    dims = length(d.axes) == 1 ? length(d.axes[1]) : map(length, d.axes)
    return Power(tosym(d.parent), tosym(dims))
end

function SymbolicCodegen.tosym(d::MeasureBase.ProductMeasure)
    mar = MeasureBase.marginals(d)
    if mar isa NamedTuple
        return NamedProduct(keys(mar), Any[tosym(v) for v in values(mar)])
    elseif mar isa Tuple
        return Product(Any[tosym(v) for v in mar])
    end
    return d
end

function SymbolicCodegen.tosym(d::MeasureTheory.For)
    inds = length(d.inds) == 1 ? d.inds[1] : d.inds
    k = d.f isa SymTerm ? d.f : OpaqueMap(d.f)
    return IndexedProduct(tosym(inds), k)
end

SymbolicCodegen.tosym(d::MeasureBase.WeightedMeasure) = LogWeight(tosym(MeasureBase.asnonstatic(d.logweight)), tosym(d.base))
SymbolicCodegen.tosym(d::MeasureBase.SuperpositionMeasure) = Superpose(Any[tosym(c) for c in d.components])
SymbolicCodegen.tosym(d::MeasureBase.PushforwardMeasure) =
    SymPushforward(d.f isa SymTerm ? d.f : OpaqueMap(d.f), tosym(d.origin))

function SymbolicCodegen.tosym(d::MeasureBase.Bind)
    k = d.f_β isa SymTerm ? d.f_β : OpaqueMap(d.f_β)
    if d.f_c === Tuple || d.f_c === tuple
        return Joint(tosym(d.α), k, :tuple)
    elseif d.f_c === merge
        return Joint(tosym(d.α), k, :merge)
    else
        return SymBind(tosym(d.α), k)
    end
end

function SymbolicCodegen.tosym(mc::MeasureTheory.MarkovChain)
    init = tosym(mc.initial)
    mc.n == 1 && return Power(init, 1)
    t, x = variable(:t), variable(:x_prev)
    # A transition that can't be traced, such as one that branches on the state, stays opaque
    step = try
        tosym(trace_call(mc.transition, x))
    catch
        nothing
    end
    step isa SymTerm || (step = SymCall(mc.transition, Any[x]))
    return Scan(init, Lambda((t, x), step), 2:mc.n)
end

MeasureBase.pushfwd(f::SymTerm, μ::MeasureBase.AbstractMeasure; varsize = nothing) = SymPushforward(f, μ)
MeasureBase.pushfwd(f::SymTerm, μ::SymTerm; varsize = nothing) = SymPushforward(f, μ)
MeasureBase.mbind(k::SymTerm, α::MeasureBase.AbstractMeasure) = SymBind(α, k)
MeasureBase.mbind(k::SymTerm, α::SymTerm) = SymBind(α, k)
MeasureBase.MeasureOperators.:⋄(f::SymTerm, μ::SymTerm) = SymPushforward(f, μ)
MeasureBase.MeasureOperators.:⋄(f::SymTerm, μ::MeasureBase.AbstractMeasure) = SymPushforward(f, μ)
MeasureBase.MeasureOperators.:▷(μ::SymTerm, k::SymTerm) = SymBind(μ, k)
MeasureBase.MeasureOperators.:▷(μ::MeasureBase.AbstractMeasure, k::SymTerm) = SymBind(μ, k)
Base.:^(μ::MeasureBase.AbstractMeasure, n::SymTerm) = Power(μ, n)
