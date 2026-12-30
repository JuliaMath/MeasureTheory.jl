export asConst

"""
    asConst(x)

Zero-dimensional `TransformVariables` transform that maps an empty slice of real
parameters to the constant value `x` with zero log-Jacobian. Returned by
`as(Dirac(x))` and used by [`asparams`](@ref) to pin constrained parameters.
Requires loading `TransformVariables` (e.g. `import TransformVariables as TV`).
"""
function asConst end
