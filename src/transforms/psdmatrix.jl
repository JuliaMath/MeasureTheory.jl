export PSDMatrix

"""
    PSDMatrix(p::Integer)

A transform from ``p (p + 1) / 2`` real numbers to symmetric positive definite matrices of size ``p × p``. The numbers
make up a lower triangular matrix `L`, with the logarithms of its diagonal, and the result is `L * L'`. This is what you
get from `as` for a [`Wishart`](@ref) or [`InverseWishart`](@ref), and it needs `import TransformVariables as TV`.
"""
function PSDMatrix end
