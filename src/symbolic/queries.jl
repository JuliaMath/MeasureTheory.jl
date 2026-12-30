# First-class symbolic query expressions over measures.

struct Mass <: AbstractMeasureSymTerm
    measure::Any
    Mass(m) = new(tosym(m))
end
SymbolicCodegen.sortof(::Mass) = SORT_QUERY
Base.show(io::IO, q::Mass) = print(io, "Mass(", q.measure, ")")

struct LogMass <: AbstractMeasureSymTerm
    measure::Any
    LogMass(m) = new(tosym(m))
end
SymbolicCodegen.sortof(::LogMass) = SORT_QUERY
Base.show(io::IO, q::LogMass) = print(io, "LogMass(", q.measure, ")")

struct Integral <: AbstractMeasureSymTerm
    integrand::Any
    measure::Any
    Integral(f, m) = new(tosym(f), tosym(m))
end
SymbolicCodegen.sortof(::Integral) = SORT_QUERY
Base.show(io::IO, q::Integral) = print(io, "Integral(", q.integrand, ", ", q.measure, ")")

"""
    Marginal(measure, coords)

Marginalize `measure` onto `coords` (e.g. `1`, `2` for tuple joints, `:x` or `(:x, :z)`
for named joints/products, or an index vector/tuple `[1, 3]` for `IndexedProduct`).
"""
struct Marginal <: AbstractMeasureSymTerm
    measure::Any
    coords::Any
    Marginal(m, coords) = new(tosym(m), coords)
end
SymbolicCodegen.sortof(::Marginal) = SORT_MEASURE
Base.show(io::IO, q::Marginal) = print(io, "Marginal(", q.measure, ", ", repr(q.coords), ")")

"""
    Disintegrate(measure, target, reference = :auto)

Symbolic disintegration of joint `measure` along coordinate `target` with respect to
`reference`, producing a kernel `obs ↦ unnormalized_posterior_measure`.
"""
struct Disintegrate <: AbstractMeasureSymTerm
    measure::Any
    target::Any
    reference::Any
    Disintegrate(m, target, ref = :auto) = new(tosym(m), target, tosym(ref))
end
SymbolicCodegen.sortof(::Disintegrate) = SORT_KERNEL
Base.show(io::IO, q::Disintegrate) =
    q.reference === :auto ? print(io, "Disintegrate(", q.measure, ", ", repr(q.target), ")") :
                            print(io, "Disintegrate(", q.measure, ", ", repr(q.target), ", ", q.reference, ")")

"""
    Conditioned(measure, target, obs, reference = :auto)

Condition `measure` on `target = obs` (equivalent to applying `Disintegrate(measure, target, reference)` at `obs`),
returning the **unnormalized** posterior measure (preserving exact marginal evidence).
"""
struct Conditioned <: AbstractMeasureSymTerm
    measure::Any
    target::Any
    obs::Any
    reference::Any
    Conditioned(m, target, obs, ref = :auto) = new(tosym(m), target, tosym(obs), tosym(ref))
end
SymbolicCodegen.sortof(::Conditioned) = SORT_MEASURE
Base.show(io::IO, q::Conditioned) =
    print(io, "Conditioned(", q.measure, ", ", repr(q.target), ", ", q.obs, ")")

struct Normalize <: AbstractMeasureSymTerm
    measure::Any
    Normalize(m) = new(tosym(m))
end
SymbolicCodegen.sortof(::Normalize) = SORT_MEASURE
Base.show(io::IO, q::Normalize) = print(io, "Normalize(", q.measure, ")")

struct NormalizeAndMass <: AbstractMeasureSymTerm
    measure::Any
    NormalizeAndMass(m) = new(tosym(m))
end
SymbolicCodegen.sortof(::NormalizeAndMass) = SORT_QUERY
Base.show(io::IO, q::NormalizeAndMass) = print(io, "NormalizeAndMass(", q.measure, ")")

struct LogDensity <: AbstractMeasureSymTerm
    measure::Any
    point::Any
    LogDensity(m, x) = new(tosym(m), tosym(x))
end
SymbolicCodegen.sortof(::LogDensity) = SORT_POINT
Base.show(io::IO, q::LogDensity) = print(io, "LogDensity(", q.measure, ", ", q.point, ")")

struct LogDensityRel <: AbstractMeasureSymTerm
    target::Any
    base::Any
    point::Any
    LogDensityRel(μ, ν, x) = new(tosym(μ), tosym(ν), tosym(x))
end
SymbolicCodegen.sortof(::LogDensityRel) = SORT_POINT
Base.show(io::IO, q::LogDensityRel) = print(io, "LogDensityRel(", q.target, ", ", q.base, ", ", q.point, ")")

# Lowercase functional query constructors
marginal(μ, coords) = Marginal(μ, coords)
disintegrate(μ, target, reference = :auto) = Disintegrate(μ, target, reference)
condition_measure(μ, target, obs, reference = :auto) = Conditioned(μ, target, obs, reference)
normalize_measure(μ) = Normalize(μ)
MeasureTheory.normalize_and_mass(μ::SymTerm) = NormalizeAndMass(μ)
integral(f, μ) = Integral(f, μ)
