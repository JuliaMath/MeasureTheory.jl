export normalize_and_mass

"""
    normalize_and_mass(μ::AbstractMeasure)

Split a measure with a finite total mass into a probability measure and its mass.

```jldoctest
julia> normalize_and_mass(2 * Normal())
(Normal(), 2.0)
```
"""
normalize_and_mass(μ::AbstractMeasure) = (LinearAlgebra.normalize(μ), massof(μ))
