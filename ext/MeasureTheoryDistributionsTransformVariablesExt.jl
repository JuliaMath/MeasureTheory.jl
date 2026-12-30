module MeasureTheoryDistributionsTransformVariablesExt

using Distributions: Distributions
using TransformVariables: TransformVariables, as
using MeasureTheory: MeasureTheory

const Dists = Distributions
const TV = TransformVariables

function _as_dist_interval(supp::Dists.RealInterval)
    lo = isinf(supp.lb) ? -TV.∞ : supp.lb
    hi = isinf(supp.ub) ? TV.∞ : supp.ub
    return TV.as(Real, lo, hi)
end

MeasureTheory.as(d::Dists.AbstractMvNormal, _data::NamedTuple = NamedTuple()) =
    TV.as(Array, size(d))

function MeasureTheory.as(
    d::Dists.Distribution{Dists.Univariate},
    _data::NamedTuple = NamedTuple(),
)
    return _as_dist_interval(Dists.support(d))
end

function MeasureTheory.as(d::Dists.Product, _data::NamedTuple = NamedTuple())
    v = d.v
    isempty(v) && return TV.as(Array, TV.asℝ, 0)
    t1 = MeasureTheory.as(first(v))
    all(vi -> MeasureTheory.as(vi) == t1, v) ||
        throw(ArgumentError("as(::Distributions.Product) requires homogeneous component supports"))
    return TV.as(Array, t1, length(v))
end

end # module MeasureTheoryDistributionsTransformVariablesExt
