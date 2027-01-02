# The value of each term, as `SymbolicCodegen.runtime` defines it: a function, and the terms for
# its arguments. The same definition serves `materialize` and generated code.

"""
    materialize(term, env = Dict{Variable,Any}(); kwargs...)

The value of a term, such as a measure or a log-density, for values of its variables. They are
given by variable in `env`, or by name as keyword arguments.
"""
function materialize(term, env::AbstractDict{Variable,<:Any} = Dict{Variable,Any}(); kwargs...)
    t = tosym(term)
    if !isempty(kwargs)
        names = map(var_name, SymbolicCodegen.ordered_freevars(t))
        for name in keys(kwargs)
            name in names || throw(ArgumentError("Unknown variable `$name`"))
        end
    end
    return eval_scalar(t, env; kwargs...)
end

function SymbolicCodegen.runtime(d::Dist)
    pars = _constructor_parameters(d.ctor, parameters(d))
    return (_member, Any[d.ctor, NamedTupleTerm(keys(pars), collect(Any, pars)), d.args...])
end

# Dist sorts its fields so equal terms compare equal. Restore the declared
# order when generating code, so a draw or density never sorts at run time.
_constructor_parameters(_, pars) = pars
function _constructor_parameters(F::Type{<:MeasureTheory.MeasureFamily}, pars)
    length(pars) < 2 && return pars
    for names in MeasureTheory.accepted_params(F)
        length(names) == length(pars) && keys(pars) ⊆ names && return NamedTuple{names}(pars)
    end
    return pars  # Aliases and custom constructors
end
SymbolicCodegen.runtime(::ZeroMeasure) = (_zero_measure, Any[])
SymbolicCodegen.runtime(t::LebesgueTerm) = (MeasureBase.Lebesgue, Any[t.domain])
SymbolicCodegen.runtime(t::CountingTerm) = (MeasureBase.Counting, Any[t.domain])
SymbolicCodegen.runtime(t::DiracTerm) = (MeasureBase.Dirac, Any[t.atom])
SymbolicCodegen.runtime(t::HalfTerm) = (MeasureBase.half, Any[t.base])
SymbolicCodegen.runtime(t::Scale) = (_scaled, Any[t.factor, t.base])
SymbolicCodegen.runtime(t::Weight) = (_weighted, Any[t.potential, t.base])
SymbolicCodegen.runtime(t::LogWeight) = (_logweighted, Any[t.logpotential, t.base])
SymbolicCodegen.runtime(t::RestrictTerm) = (MeasureBase.restrict, Any[t.predicate, t.base])
SymbolicCodegen.runtime(t::Superpose) = isempty(t.components) ? (_zero_measure, ()) : (MeasureBase.superpose, t.components)
SymbolicCodegen.runtime(t::Product) = (MeasureBase.productmeasure, Any[TupleTerm(t.factors)])
SymbolicCodegen.runtime(t::NamedProduct) = (MeasureBase.productmeasure, Any[NamedTupleTerm(t.names, t.factors)])
SymbolicCodegen.runtime(t::Power) = (MeasureBase.powermeasure, Any[t.base, t.dims])
SymbolicCodegen.runtime(t::IndexedProduct) = (_indexed_product, Any[t.kernel, t.index_set])
# The index sets may have been computed together in an earlier stage.
_indexed_product(f, sets::Tuple) = MeasureTheory.For(f, sets...)
_indexed_product(f, set) = MeasureTheory.For(f, set)
SymbolicCodegen.runtime(t::SymPushforward) = (_pushforward, Any[t.map, t.base])
SymbolicCodegen.runtime(t::SymBind) = (MeasureBase.mbind, Any[t.kernel, t.base])
SymbolicCodegen.runtime(t::Joint) = (MeasureBase.mbind, Any[t.kernel, t.base, t.combinator === :merge ? merge : tuple])
SymbolicCodegen.runtime(t::Scan) = _runtime_chain(t.kernel, t)
function SymbolicCodegen.runtime(t::Normalize)
    m = t.measure
    # Once a likelihood becomes an ordinary closure, the runtime cannot
    # recover its integral. Ask the same e-graph used by simplify while
    # the likelihood is still visible, even inside a product.
    if _has_likelihood(m)
        m = optimize(m; theories = (:cone_weight, :mixture))
        # The evidence may be known even without a posterior family.
        ℓ = _known_mass(LogMass(m))
        ℓ === nothing || return (_normalize_finite, (m, ℓ))
    end
    return (LinearAlgebra.normalize, (m,))
end
function _normalize_finite(m, ℓ)
    isfinite(ℓ) || throw(ArgumentError("Can't normalize a measure of zero or infinite mass"))
    return MeasureBase.NormalizedMeasure(m, ℓ)
end
_has_likelihood(_) = false
_has_likelihood(m::LogWeight) = is_function(m.logpotential) || _has_likelihood(m.base)
_has_likelihood(m::Weight) = is_function(m.potential) || _has_likelihood(m.base)
_has_likelihood(m::Scale) = _has_likelihood(m.base)
function _known_mass(q)
    _has_likelihood(q.measure) || return nothing
    t = optimize(q; theories = (:mass_marginal, :cone_weight, :mixture, :integral))
    return _pending_mass(t) ? nothing : t
end
_pending_mass(::Union{Mass,LogMass,Integral}) = true
_pending_mass(t) = t isa SymTerm && TI.isexpr(t) && any(_pending_mass, TI.arguments(t))
function SymbolicCodegen.runtime(t::Union{Mass,LogMass})
    value = _known_mass(t)
    value === nothing || return (identity, (value,))
    return (t isa Mass ? MeasureBase.massof : _logmass, (t.measure,))
end
function SymbolicCodegen.runtime(t::NormalizeAndMass)
    m = t.measure
    _has_likelihood(m) && return (tuple, (Normalize(m), Mass(m)))
    return (MeasureTheory.normalize_and_mass, (m,))
end
SymbolicCodegen.runtime(t::LogDensity) = (DensityInterface.logdensityof, Any[t.measure, t.point])
SymbolicCodegen.runtime(t::LogDensityRel) = (MeasureBase.logdensity_rel, Any[t.target, t.base, t.point])
SymbolicCodegen.runtime(t::Union{Marginal,Disintegrate,Conditioned}) =
    throw(ArgumentError("`$t` has to be simplified before it can be evaluated"))

@inline _member(::Type{F}, pars::NamedTuple, args...) where {F} = F(args...; pars...)
_zero_measure() = MeasureBase.weightedmeasure(-Inf, MeasureBase.LebesgueBase())

# Use the same conversions when simplifying and materializing. Combining integer
# weights before converting to floating point can wrap a positive mass to zero.
@inline _float_weight(w) = float(MeasureBase.asnonstatic(w))
_float_weight(w::SymTerm) = _call(float, w)
# These queries already produce log values. Keep evidence in its canonical form.
_float_weight(w::Union{LogDensity,LogDensityRel,LogMass}) = w

@inline _scaled(c, μ) = c >= 0 || isnan(c) ? _weighted(c, μ) :
    throw(ArgumentError("The factor of a measure can't be negative, got $c"))
@inline _weighted(w::Number, μ) = _logweighted(log(_float_weight(w)), μ)
@inline _weighted(w, μ) = MeasureBase.mintegrate(w, μ)
@inline function _logweighted(ℓ::Number, μ)
    lw = _float_weight(ℓ)
    if lw == -Inf && μ isa MeasureBase.WeightedMeasure
        T = typeof(float(lw + MeasureBase.asnonstatic(μ.logweight)))
        return MeasureBase.weightedmeasure(T(-Inf), μ.base)
    end
    return MeasureBase.weightedmeasure(lw, μ)
end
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
function _transition(kernel::Lambda)
    index..., x = kernel.vars
    return isdisjoint(index, freevars(kernel.body)) ? Lambda(x, kernel.body) : kernel
end
function _runtime_chain(kernel::Lambda, t)
    step = _transition(kernel)
    length(step.vars) == 1 || return (ScanMeasure, Any[t.init, kernel, t.index_set])
    return (MeasureTheory.markov_chain, Any[t.init, step, length(tosym(t.index_set)) + 1])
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
