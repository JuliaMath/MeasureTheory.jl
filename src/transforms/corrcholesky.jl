export CorrCholesky

struct _CorrCholeskyTag end

"""
    CorrCholesky(n)

`TransformVariables` bijection mapping ``n(n - 1)/2`` unconstrained real numbers
to a `LinearAlgebra.Cholesky` factorization `C` of an ``n × n`` correlation
matrix `C.U' * C.U` (positive definite, with unit diagonal). Returned by
`as(LKJCholesky(n, η))`. Requires loading `TransformVariables`
(e.g. `import TransformVariables as TV`).
"""
function CorrCholesky end
