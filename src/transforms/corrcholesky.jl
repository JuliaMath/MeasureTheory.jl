export CorrCholesky

struct _CorrCholeskyTag end

"""
    CorrCholesky(n)

A transform from ``n (n - 1) / 2`` real numbers to correlation matrices of size ``n × n``, in the form of their
`Cholesky` factorization. This is what you get from `as(LKJCholesky(n, η))`, and it needs
`import TransformVariables as TV`.
"""
function CorrCholesky end
