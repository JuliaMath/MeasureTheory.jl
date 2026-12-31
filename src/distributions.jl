export distproxy

"""
    distproxy(μ::AbstractMeasure)

The same distribution as `μ`, from [Distributions.jl](https://github.com/JuliaStats/Distributions.jl). This needs
`import Distributions`, because it's in a package extension. In the other direction, `asmeasure(dist)` is a measure for
a distribution.
"""
function distproxy end
