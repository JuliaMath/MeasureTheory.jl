###############################################################################
# AffinePushfwd

export affine

"""
    affine(nt::NamedTuple, μ::AbstractMeasure)
    affine(f::AffineTransform, μ::AbstractMeasure)
    affine(f)

Smart constructor for [`AffinePushfwd`](@ref)`(f, μ)` that simplifies weights
and Lebesgue base measures algebraically before constructing an `AffinePushfwd`.
Single-argument `affine(f)` returns the curried combinator `μ -> affine(f, μ)`.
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
