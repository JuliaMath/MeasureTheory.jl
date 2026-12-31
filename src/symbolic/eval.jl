# The value of each term, as `SymbolicCodegen.runtime` defines it: a function, and the terms for
# its arguments. The same definition serves `materialize` and generated code.

"""
    materialize(term, env = Dict{Variable,Any}(); kwargs...)

The value of a term, such as a measure or a log-density, for values of its variables. They are
given by variable in `env`, or by name as keyword arguments.
"""
materialize(term, env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...) =
    eval_scalar(term, env; kwargs...)

import .SymbolicCodegen: runtime

runtime(d::Dist) = (_member, Any[d.ctor, NamedTupleTerm(keys(parameters(d)), collect(Any, parameters(d))), d.args...])
runtime(::ZeroMeasure) = (_zero_measure, Any[])
runtime(t::LebesgueTerm) = (MeasureBase.Lebesgue, Any[t.domain])
runtime(t::CountingTerm) = (MeasureBase.Counting, Any[t.domain])
runtime(t::DiracTerm) = (MeasureBase.Dirac, Any[t.atom])
runtime(t::HalfTerm) = (MeasureBase.half, Any[t.base])
runtime(t::Scale) = (_scaled, Any[t.factor, t.base])
runtime(t::Weight) = (_weighted, Any[t.potential, t.base])
runtime(t::LogWeight) = (_logweighted, Any[t.logpotential, t.base])
runtime(t::RestrictTerm) = (MeasureBase.restrict, Any[t.predicate, t.base])
runtime(t::Superpose) = (MeasureBase.superpose, t.components)
runtime(t::Product) = (MeasureBase.productmeasure, Any[TupleTerm(t.factors)])
runtime(t::NamedProduct) = (MeasureBase.productmeasure, Any[NamedTupleTerm(t.names, t.factors)])
runtime(t::Power) = (MeasureBase.powermeasure, Any[t.base, t.dims])
runtime(t::IndexedProduct) = (MeasureTheory.For, Any[t.kernel, t.index_set])
runtime(t::SymPushforward) = (_pushforward, Any[t.map, t.base])
runtime(t::SymBind) = (MeasureBase.mbind, Any[t.kernel, t.base])
runtime(t::Joint) = (MeasureBase.mbind, Any[t.kernel, t.base, t.combinator === :merge ? merge : tuple])
runtime(t::Scan) = _runtime_chain(t.kernel, t)
runtime(t::Normalize) = (LinearAlgebra.normalize, Any[t.measure])
runtime(t::Mass) = (MeasureBase.massof, Any[t.measure])
runtime(t::LogMass) = (_logmass, Any[t.measure])
runtime(t::NormalizeAndMass) = (MeasureTheory.normalize_and_mass, Any[t.measure])
runtime(t::LogDensity) = (DensityInterface.logdensityof, Any[t.measure, t.point])
runtime(t::LogDensityRel) = (MeasureBase.logdensity_rel, Any[t.target, t.base, t.point])
runtime(t::Union{Marginal,Disintegrate,Conditioned}) =
    throw(ArgumentError("`$t` has to be simplified before it can be evaluated"))

@inline _member(::Type{F}, pars::NamedTuple, args...) where {F} = F(args...; pars...)
_zero_measure() = MeasureBase.weightedmeasure(-Inf, MeasureBase.LebesgueBase())

@inline _scaled(c, μ) = c >= 0 || isnan(c) ? _weighted(c, μ) :
    throw(ArgumentError("The factor of a measure can't be negative, got $c"))
@inline _weighted(w::Number, μ) = MeasureBase.weightedmeasure(log(float(MeasureBase.asnonstatic(w))), μ)
@inline _weighted(w, μ) = MeasureBase.mintegrate(w, μ)
@inline _logweighted(ℓ::Number, μ) = MeasureBase.weightedmeasure(float(MeasureBase.asnonstatic(ℓ)), μ)
@inline _logweighted(ℓ, μ) = MeasureBase.mintegrate_exp(ℓ, μ)

_logmass(μ) = _log_or_unknown(MeasureBase.massof(μ))
_log_or_unknown(m) = log(float(MeasureBase.asnonstatic(m)))
_log_or_unknown(m::MeasureBase.AbstractUnknownMass) = m

# Without an inverse there is no density, but the measure can still be sampled
_pushforward(f, μ) = MeasureBase.pushfwd(f, μ, _volume_style(InverseFunctions.inverse(f)))
_volume_style(_) = MeasureBase.AdaptRootMeasure()
_volume_style(::InverseFunctions.NoInverse) = MeasureBase.PushfwdRootMeasure()

# Transitions that don't use the index make a `MarkovChain`
_runtime_chain(kernel, t) = (ScanMeasure, Any[t.init, kernel, t.index_set])
function _runtime_chain(kernel::Lambda, t)
    index..., x = kernel.vars
    isdisjoint(index, freevars(kernel.body)) || return (ScanMeasure, Any[t.init, kernel, t.index_set])
    return (MeasureTheory.markov_chain, Any[t.init, Lambda(x, kernel.body), length(tosym(t.index_set)) + 1])
end

"A Markov chain whose transition also depends on the index. See [`Scan`](@ref)."
struct ScanMeasure{M,K,I} <: AbstractMeasure
    init::M
    kernel::K
    index_set::I
end

function MeasureBase.logdensityof_impl(d::ScanMeasure, x::AbstractVector)
    length(x) == length(d.index_set) + 1 || MeasureBase._throw_size_mismatch()
    ℓ = DensityInterface.logdensityof(d.init, first(x))
    for (k, t) in zip(eachindex(x), d.index_set)
        # Outside the support, the next transition may not exist
        ℓ > -Inf || return ℓ
        ℓ += DensityInterface.logdensityof(d.kernel(t, x[k]), x[nextind(x, k)])
    end
    return ℓ
end
MeasureBase.logdensityof_impl(::ScanMeasure, _) = MeasureBase._throw_size_mismatch()
