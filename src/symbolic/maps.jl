# Structured measure-theoretic potential nodes extending `SymbolicCodegen`.

abstract type AbstractMeasureSymTerm <: SymTerm end

"""
    LogMonomialPotential(var, a, b, c)

Structured log-potential `a * log(var) + b * log(1 - var) + c` on `(0, 1)`.
"""
struct LogMonomialPotential <: AbstractMeasureSymTerm
    var::Any
    a::Any
    b::Any
    c::Any

    LogMonomialPotential(v, a, b, c) = new(tosym(v), tosym(a), tosym(b), tosym(c))
end

SymbolicCodegen.sortof(::LogMonomialPotential) = SORT_LOGPOTENTIAL

"""
    QuadraticPotential1D(var, J, h, c)

Structured 1D Gaussian information log-potential `-0.5 * J * var^2 + h * var + c`.
"""
struct QuadraticPotential1D <: AbstractMeasureSymTerm
    var::Any
    J::Any
    h::Any
    c::Any

    QuadraticPotential1D(v, J, h, c) = new(tosym(v), tosym(J), tosym(h), tosym(c))
end

SymbolicCodegen.sortof(::QuadraticPotential1D) = SORT_LOGPOTENTIAL
