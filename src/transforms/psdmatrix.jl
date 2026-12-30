export PSDMatrix

"""
    PSDMatrix(p::Integer)

`TransformVariables` bijection mapping ``p(p + 1)/2`` unconstrained real numbers
onto ``p × p`` symmetric positive-definite matrices via Stan's Cholesky-factor
covariance transform `X = L * L'` with `L[j, j] = exp(z_diag)`. Returned by
`as(Wishart(...))` and `as(InverseWishart(...))`. Requires loading
`TransformVariables` (e.g. `import TransformVariables as TV`).
"""
function PSDMatrix end
