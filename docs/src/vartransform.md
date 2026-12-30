```@meta
CurrentModule = MeasureTheory
DocTestSetup = :(using MeasureTheory; import TransformVariables as TV; using TransformVariables: transform, asℝ, asℝ₊, as𝕀)
```

# Variate & Parameter Transforms

`MeasureTheory.jl` supports two complementary families of differentiable bijections:

1. **Measure-to-measure probability transports** via `transport_to` (from `MeasureBase.jl`), mapping draws of a source measure (such as `StdNormal`, `StdUniform`, `StdLogistic`, or `StdExponential`) directly to draws of a target measure.
2. **Unconstrained Euclidean space bijections** via [`TransformVariables.jl`](https://github.com/tpapp/TransformVariables.jl) (`as`, [`asparams`](@ref), and [`tvtransform`](@ref)), mapping $\mathbb{R}^d$ onto constrained variate supports or parameter spaces with log-Jacobian tracking for HMC, NUTS, ADVI, and Laplace approximations.

---

## 1. Measure-to-Measure Transport (`transport_to`)

Given continuous measures $\mu$ and $\nu$ with known finite positive total mass and matching degrees of freedom (`getdof`), `f = transport_to(ν, μ)` constructs a map $f$ such that the pushforward `pushfwd(f, μ)` matches $\nu$ (up to normalization). Instead of integrating $\int L(y)\,d\nu(y)$ directly, algorithms such as nested sampling (which works over `StdUniform()^d`) or whitened MCMC (which works over `StdNormal()^d` or `StdLogistic()^d`) can sample $x \sim \mu$ and evaluate $L(f(x))$.

Transport maps support:
- `inverse(f)` via `InverseFunctions.inverse`
- `y, ladj = ChangesOfVariables.with_logabsdet_jacobian(f, x)`
- Batched application via `transports(f, X)`
- Passing standard measure types (`StdNormal`, `StdUniform`, `StdLogistic`, `StdExponential`) directly as source or target, including structured targets such as [`For`](@ref), [`MvNormal`](@ref), [`CompoundNormal`](@ref), [`Dirichlet`](@ref), [`LKJCholesky`](@ref), [`NormalInvChiSq`](@ref), and [`Sorted`](@ref).

```jldoctest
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

---

## 2. Variate Support Bijections (`as`)

Loading `TransformVariables` via `import TransformVariables as TV` (or selective imports such as `using TransformVariables: transform, asℝ, asℝ₊, as𝕀`, avoiding export collisions on `as` and `inverse`) activates `MeasureTheoryTransformVariablesExt`. Calling [`as`](@ref)`(μ)` returns a `TransformVariables.AbstractTransform` mapping unconstrained $\mathbb{R}^d$ diffeomorphically onto the open interior of `μ`'s support (differing from closed/half-closed supports such as $[0, 1]$ or $[0, \infty)$ only on a Lebesgue-null boundary):

| Measure `μ` | Transform `as(μ)` | Unconstrained Dimension |
|:---|:---|:---|
| `Normal(...)`, `StudentT(...)`, `Laplace(...)`, `Lebesgue()` | `asℝ` | `1` |
| `Gamma(...)`, `Exponential(...)`, `HalfNormal(...)`, `ScaleFree()` | `asℝ₊` | `1` |
| `Beta(...)`, `Uniform()` | `as𝕀` | `1` |
| `Uniform(a, b)`, `truncated(μ, lo, hi)` | `as(Real, eff_lo, eff_hi)` | `1` |
| `Dirichlet(k, α)` | `TV.UnitSimplex(k)` | `k - 1` |
| `LKJCholesky(k, η)` | [`CorrCholesky`](@ref)`(k)` | `k * (k - 1) ÷ 2` |
| `Wishart(ν, S)`, `InverseWishart(ν, Ψ)` | [`PSDMatrix`](@ref)`(p)` | `p * (p + 1) ÷ 2` |
| `Sorted(μ, n)` | [`Ordered`](@ref)`(as(μ), n)` | `n` |
| `Dirac(c)` | [`asConst`](@ref)`(c)` | `0` |
| `For(...)`, `μ^dims`, `ProductMeasure(...)` | Array / Tuple / NamedTuple transform | Sum of component dimensions |

```jldoctest
julia> import TransformVariables as TV

julia> t = as(productmeasure((p = Dirichlet(3, 2.0), σ = HalfNormal(1.0), x = Sorted(Normal(), 3))));

julia> TV.dimension(t)
6

julia> val = TV.transform(t, zeros(6));

julia> sum(val.p) ≈ 1.0 && val.σ > 0 && issorted(val.x)
true
```

---

## 3. Parameter Space Bijections (`asparams`)

While `as(μ)` maps into the *variate* space of `μ`, [`asparams`](@ref) constructs a `TransformVariables` bijection into the *parameter* space of a `ParameterizedMeasure` type (e.g. `asparams(Normal{(:μ, :σ)})`) or an instance (`asparams(d)`). Discrete or fixed parameters (such as trial counts `n` in `Binomial`, or dimension `k` in `LKJCholesky`) are pinned automatically when calling `asparams(d)` on an instance, or manually via a `constraints` `NamedTuple` (using [`asConst`](@ref)):

```jldoctest
julia> import TransformVariables as TV

julia> t_norm = asparams(Normal{(:μ, :σ)});

julia> TV.transform(t_norm, [1.5, 0.0])
(μ = 1.5, σ = 1.0)

julia> t_binom = asparams(Binomial{(:n, :p)}, (n = 10,));

julia> TV.dimension(t_binom)
1

julia> Binomial(TV.transform(t_binom, [0.0]))
Binomial(n = 10, p = 0.5)
```

---

## 4. Pushing & Pulling Measures Through `TransformVariables` (`tvtransform`)

To push a measure forward (`pushfwd` / `⋄`) or pull a measure back (`pullbck` / `⊙`) through a `TransformVariables` transform with automatic domain checks and log-Jacobian corrections, wrap the transform with [`tvtransform`](@ref):

```jldoctest
julia> import TransformVariables as TV

julia> f = tvtransform(TV.asℝ₊); # x ↦ exp(x)

julia> lognormal = pushfwd(f, Normal(0.0, 1.0));

julia> insupportof(lognormal, -1.0)
false

julia> logdensityof(lognormal, 2.0) ≈ logdensityof(Normal(0.0, 1.0), log(2.0)) - log(2.0)
true
```
