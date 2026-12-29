import Distributions

export Dists, distproxy
const Dists = Distributions

"""
    distproxy(d::AbstractMeasure)::Distributions.Distribution

Return a `Distributions.Distribution` corresponding to `d`.
"""
function distproxy(d::AbstractMeasure)
    if applicable(proxy, d)
        p = proxy(d)
        p !== d && return distproxy(p)
    end
    throw(MethodError(distproxy, (d,)))
end

distproxy(d::AffinePushfwd{(:μ,),M,<:Tuple{Real}}) where {M} = distproxy(parent(d)) + d.μ
distproxy(d::AffinePushfwd{(:σ,),M,<:Tuple{Real}}) where {M} = d.σ * distproxy(parent(d))
distproxy(d::AffinePushfwd{(:λ,),M,<:Tuple{Real}}) where {M} = inv(d.λ) * distproxy(parent(d))
distproxy(d::AffinePushfwd{(:μ, :σ),M,<:Tuple{Real,Real}}) where {M} = d.σ * distproxy(parent(d)) + d.μ
distproxy(d::AffinePushfwd{(:μ, :λ),M,<:Tuple{Real,Real}}) where {M} = inv(d.λ) * distproxy(parent(d)) + d.μ

@inline function as(d, _data::NamedTuple)
    if hasmethod(Dists.support, (typeof(d),))
        return asTransform(Dists.support(d))
    end

    error("Not implemented:\nas($d)")
end

function asTransform(supp::Dists.RealInterval)
    lo = isinf(supp.lb) ? -TV.∞ : supp.lb
    hi = isinf(supp.ub) ? TV.∞ : supp.ub
    return as(Real, lo, hi)
end

as(μ::AbstractMeasure, _data::NamedTuple) = as(μ)

as(d::Dists.AbstractMvNormal, _data::NamedTuple = NamedTuple()) = TV.as(Array, size(d))

function as(d::Dists.Distribution{Dists.Univariate}, _data::NamedTuple = NamedTuple())
    sup = Dists.support(d)
    lo = isinf(sup.lb) ? -TV.∞ : sup.lb
    hi = isinf(sup.ub) ? TV.∞ : sup.ub
    as(Real, lo, hi)
end

function as(d::Dists.Product, _data::NamedTuple = NamedTuple())
    n = length(d)
    v = d.v
    as(Vector, as(v[1]), n)
end
