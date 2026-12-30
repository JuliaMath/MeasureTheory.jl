export tvtransform

"""
    tvtransform(t)

Wrap a `TransformVariables.AbstractTransform` (or `CallableTransform` /
`CallableInverse`) as a `Function` supporting `InverseFunctions.inverse`,
`ChangesOfVariables.with_logabsdet_jacobian`, and `pushfwd` / `pullbck`
on `MeasureBase` measures. Requires loading `TransformVariables`
(e.g. `import TransformVariables as TV`).
"""
function tvtransform end

_to_pushfwd_style(::True) = MeasureBase.AdaptRootMeasure()
_to_pushfwd_style(::False) = MeasureBase.PushfwdRootMeasure()
_to_pushfwd_style(b::Bool) = b ? MeasureBase.AdaptRootMeasure() : MeasureBase.PushfwdRootMeasure()
_to_pushfwd_style(s::MeasureBase.PushFwdStyle) = s

_as_pushfwd_map(f) = f

@deprecate Pushforward(f, μ) pushfwd(_as_pushfwd_map(f), μ)
@deprecate Pushforward(f, μ, logjac) pushfwd(_as_pushfwd_map(f), μ, _to_pushfwd_style(logjac))

@deprecate Pullback(f, ν) pullbck(_as_pushfwd_map(f), ν)
@deprecate Pullback(f, ν, logjac) pullbck(_as_pushfwd_map(f), ν, _to_pushfwd_style(logjac))
