###############################################################################
# AffinePushfwd

export affine

"""
    affine(par::NamedTuple, μ::AbstractMeasure)
    affine(f::AffineTransform, μ::AbstractMeasure)
    affine(f)

The measure of `σ * z + μ`, where `z` is a draw from a measure. The parameters are a named tuple with `μ`, and either
`σ` or its inverse `λ`, or an [`AffineTransform`](@ref). The last form returns a function, for `ν |> affine(f)`.

```jldoctest
julia> d = affine((μ = 1.0, σ = 2.0), Gamma(3.0));

julia> smf(d, 7.0) ≈ smf(Gamma(3.0), 3.0)
true
```

The result is usually an [`AffinePushfwd`](@ref).
"""
affine(f::AffineTransform, μ::AbstractMeasure) = AffinePushfwd(f, μ)

affine(nt::NamedTuple, μ::AbstractMeasure) = affine(AffineTransform(nt), μ)

affine(f) = Base.Fix1(affine, f)

function affine(f::AffineTransform, parent::WeightedMeasure)
    WeightedMeasure(parent.logweight, affine(f, parent.base))
end

using MeasureBase: RealValues

function affine(
    f::AffineTransform{(:μ, :σ),T},
    parent::Lebesgue{RealValues},
) where {T<:Tuple{Number,Number}}
    affine(AffineTransform((σ = f.σ,)), parent)
end

function affine(
    f::AffineTransform{(:μ, :λ),T},
    parent::Lebesgue{RealValues},
) where {T<:Tuple{Number,Number}}
    affine(AffineTransform((λ = f.λ,)), parent)
end

function affine(
    f::AffineTransform{N,T},
    μ::LebesgueBase,
) where {N,T<:Union{Tuple{Number},Tuple{Number,Number}}}
    weightedmeasure(-logjac(f), μ)
end

function affine(
    f::AffineTransform{N,T},
    μ::MeasureBase.PowerMeasure{L},
) where {
    N,
    L<:Union{LebesgueBase,Lebesgue{RealValues}},
    T,
}
    _affine_power_lebesgue_base(f, μ)
end
