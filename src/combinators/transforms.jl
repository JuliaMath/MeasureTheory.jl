export tvtransform

"""
    tvtransform(t)

Turn a transform `t` from TransformVariables into a function that you can use with [`pushfwd`](@ref) and
[`pullbck`](@ref). It has an `inverse` and a `with_logabsdet_jacobian`. This needs `import TransformVariables as TV`.

```jldoctest
julia> import TransformVariables as TV

julia> f = tvtransform(TV.asℝ₊);

julia> f(0.0)
1.0
```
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
