export Ordered

"""
    Ordered(transformation, n::Int)
    Ordered(n::Int)

A transform from ``n`` real numbers to vectors of length ``n`` in increasing order. `transformation` says which values
the elements can have, `asℝ` by default. This is what you get from `as(Sorted(μ, n))`, and it needs
`import TransformVariables as TV`.
"""
function Ordered end
