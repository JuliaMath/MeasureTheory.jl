export asConst

"""
    asConst(x)

A transform for TransformVariables that needs no numbers, and always gives `x`. It's what you get from `as(Dirac(x))`,
and what [`asparams`](@ref) uses for fixed parameters. This needs `import TransformVariables as TV`.
"""
function asConst end
