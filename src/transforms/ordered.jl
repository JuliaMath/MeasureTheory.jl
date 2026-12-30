export Ordered

"""
    Ordered(transformation, dim::Int)
    Ordered(dim::Int)

`TransformVariables` vector bijection mapping `ℝ^dim` onto strictly increasing
vectors `y₁ < y₂ < ⋯ < y_dim` whose elements lie in the codomain of the scalar
`transformation` (defaulting to `asℝ`). Returned by `as(Sorted(μ, dim))` for
continuous scalar measures `μ`. Requires loading `TransformVariables`
(e.g. `import TransformVariables as TV`).
"""
function Ordered end
