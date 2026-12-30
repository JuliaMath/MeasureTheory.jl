
export normalize_and_mass

"""
    normalize_and_mass(μ::AbstractMeasure)

Factor a finite positive measure `μ` into `(LinearAlgebra.normalize(μ), massof(μ))`,
separating its normalized probability distribution from its total mass.
"""
normalize_and_mass(μ::AbstractMeasure) = (LinearAlgebra.normalize(μ), massof(μ))

as(μ::AbstractWeightedMeasure) = as(μ.base)
