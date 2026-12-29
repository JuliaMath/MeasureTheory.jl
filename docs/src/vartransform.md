# Variate Transformations

Often one needs to find a map `f` that transports samples of probability measure `μ` into samples of another probability measure `v`. More generally, `μ` to `v` can be measures. Then `v` is the [pushforward measure](https://en.wikipedia.org/wiki/Pushforward_measure) of  measure `μ` under such `f`.

Using [`transport_to`](@ref) we can (for many measures) automatically generate this function `f = transport_to(v, μ)` so that [`pushfwd(f, μ)`](@ref) becomes equivalent to `v` (up to normalization). Instead of sampling `∫(L, v)` we can now sample `∫(L ∘ f, μ)` by transforming the sampled points `X_μ` to sample points `X_v = transports(f, X_μ)` (or `f.(X_μ)`).

A typical application arises in nested sampling which natively uses `μ = StdUniform()^n` as its base measure, while many MCMC sampling algorithms work best in an unbounded space and prefer base measures such as `μ = StdNormal()^n` or `μ = StdLogistic()^n`. You may also pass standard measure types such as `StdUniform`, `StdNormal`, or `StdLogistic` directly as the source or target.

Transformation functions `f = transport_to(v, μ)` support `f_inverse = inverse(f)` (via `InverseFunctions.inverse`) and `x_v, ladj = ChangesOfVariables.with_logabsdet_jacobian(f, x_μ)`.

## Example

```jldoctest
julia> using MeasureTheory

julia> target = For(1:3) do j
           Normal(j, 2.0)
       end;

julia> f = transport_to(target, StdNormal);

julia> z = [0.0, 0.5, -1.0];

julia> y = f(z)
3-element Vector{Float64}:
 1.0
 3.0
 1.0

julia> inverse(f)(y) ≈ z
true
```

