# The masses on both sides of a point `x`: `P(X ≤ x)`, which includes an atom at `x`, and `P(X > x)`, which doesn't.
#
# These are `smf` and `csmf`, or the logs of them, but the smaller one is always accurate. They also work for mixtures and
# for `Dirac`, which don't have an `smf` in MeasureBase.

const _Mixture = MeasureBase.SuperpositionMeasure

@inline function _tails(μ::AbstractMeasure, x)
    p = smf(μ, x)
    p isa MeasureBase.NoSMF && return p
    # `1 - p` only loses digits above 1/2
    q = _primal_val(p) > 0.5 ? MeasureBase.csmf(μ, x) : MeasureBase.NoSMF()
    return promote(float(p), q isa MeasureBase.NoSMF ? one(p) - p : float(q))
end
@inline _tails(μ::Dirac, x) = map(exp, _log_tails(μ, x))
# A component can have zero probability and a nonzero derivative. Add the
# probabilities directly and keep the log sums for tails that underflow.
@inline _tails(μ::_Mixture, x) = mapreduce(c -> _component_tails(c, x), _add_tails, μ.components)
@inline _add_tails(a, b) = map(+, a, b)
@inline _component_tails(w::WeightedMeasure, x) = exp(w.logweight) .* _component_tails(w.base, x)
@inline _component_tails(c::_Mixture, x) = _tails(c, x)
@inline function _component_tails(c::MeasureFamily, x)
    t = _tails(c, x)
    t isa MeasureBase.NoSMF && _throw_needs_smf(c)
    return t
end
@inline _component_tails(c, x) = promote(exp(_log_left_tail(c, x)), exp(_log_right_tail(c, x)))
# Some families compute both at once
@inline _tails(d::MeasureFamily, x) = _tails(cdfrule(d), d, x)
@inline _tails(r::AnyTails, d, x) = _between_ends(z -> tails(d, z), r, d, x, (0, 1), (1, 0))
@inline _tails(r, d, x) = invoke(_tails, Tuple{AbstractMeasure,Any}, d, x)

@inline function _log_tails(μ::AbstractMeasure, x)
    t = _tails(μ, x)
    t isa MeasureBase.NoSMF && return t
    return _log_tails(t, (() -> MeasureBase.logsmf(μ, x), () -> MeasureBase.logcsmf(μ, x)))
end
@inline _log_tails(μ::Dirac, x) = promote(_log_left_tail(μ, x), _log_right_tail(μ, x))
@inline _log_tails(μ::_Mixture, x) = _log_tails(_tails(μ, x), (() -> _log_left_tail(μ, x), () -> _log_right_tail(μ, x)))

# From the tails themselves. The logs of very small ones come from `rare`, a tuple of functions.
@inline function _log_tails((p, q)::Tuple{Any,Any}, rare)
    return (_log_tail(p, q, first(rare)), _log_tail(q, p, last(rare)))
end
@inline function _log_tail(p, q, rare::F) where {F}
    pv = _primal_val(p)
    pv > 0.5 && return log1p(-q)
    pv < floatmin(pv) || return log(p)
    ℓ = rare()
    return ℓ isa MeasureBase.NoSMF ? log(p) : oftype(log(p), ℓ)
end

# The point with tails `p` and `q`, from the smaller one
@inline function _from_tails(μ::AbstractMeasure, p, q)
    if _primal_val(q) < _primal_val(p)
        x = MeasureBase.invcsmf(μ, q)
        x isa MeasureBase.NoSMFInverse || return x
    end
    return invsmf(μ, p)
end
@inline function _from_log_tails(μ::AbstractMeasure, lp, lq)
    x = _primal_val(lq) < _primal_val(lp) ? MeasureBase.invlogcsmf(μ, lq) : MeasureBase.invlogsmf(μ, lp)
    x isa MeasureBase.NoSMFInverse || return x
    return _from_tails(μ, exp(lp), exp(lq))
end

###############################################################################
# The log of one tail, or of the atom in between. The total mass doesn't have to be 1 here, and can be infinite.

for (f, holds) in ((:_log_left_tail, :<=), (:_atom_logmass, :(==)), (:_log_right_tail, :>))
    @eval begin
        @inline function $f(d::Dirac, x::Real)
            T = float(promote_type(typeof(d.x), typeof(x)))
            return $holds(_primal_val(d.x), _primal_val(x)) ? zero(T) : oftype(zero(T), -Inf)
        end
        @inline $f(w::WeightedMeasure, x::Real) = MeasureBase._add_logweight(w.logweight, $f(w.base, x))
        @inline $f(s::_Mixture{<:Tuple}, x::Real) =
            reduce(_logadd_mass, map(c -> $f(c, x), s.components))
        # logsumexp compares inputs. Two empty tails must compare equal even
        # when their weights have different partials.
        $f(s::_Mixture, x::Real) = LogExpFunctions.logsumexp(_without_nan_partials($f(c, x)) for c in s.components)
    end
end

function _log_left_tail(μ::AbstractMeasure, x::Real)
    ℓ = _from_the_left(MeasureBase.logsmf, MeasureBase._log_smf, μ, x)
    ℓ isa MeasureBase.NoSMF && _throw_needs_smf(μ)
    return _without_nan_partials(float(ℓ))
end
@noinline _throw_needs_smf(μ) =
    throw(ArgumentError("this needs the probability of an interval, but there's no `smf` for $(nameof(typeof(μ)))"))

# If there's an infinite mass to the left, `smf` counts from somewhere else, such as zero for `Lebesgue()`
@inline function _from_the_left(f::F, link::L, μ::AbstractMeasure, x) where {F,L}
    m = massof(μ)
    m isa MeasureBase.AbstractUnknownMass || !isinf(MeasureBase.asnonstatic(m)) || return link(x == -Inf ? 0.0 : smf(μ, -Inf, x))
    return f(μ, x)
end

# The derivative of `log(p)` for `p = 0` is infinite or `NaN`
@inline _without_nan_partials(ℓ) = _is_ad_dual(ℓ) && _primal_val(ℓ) == -Inf ? oftype(ℓ, -Inf) : ℓ

# The partials of logaddexp(-Inf, -Inf) are undefined. An empty tail or
# absent atom contributes nothing, even if a later component has mass.
@inline _logadd_mass(a, b) = _without_nan_partials(LogExpFunctions.logaddexp(a, b))

function _log_right_tail(μ::AbstractMeasure, x::Real)
    ℓ = MeasureBase.logcsmf(μ, x)
    return _without_nan_partials(ℓ isa MeasureBase.NoSMF ? log(_right_tail(μ, x)) : float(ℓ))
end
function _right_tail(μ::AbstractMeasure, x::Real)
    c = MeasureBase.csmf(μ, x)
    c isa MeasureBase.NoSMF || return float(c)
    m, s = massof(μ), smf(μ, x)
    (m isa MeasureBase.AbstractUnknownMass || s isa MeasureBase.NoSMF) && _throw_needs_smf(μ)
    p = float(MeasureBase.asnonstatic(m) - s)
    return x == Inf ? zero(p) : max(p, zero(p))
end
_right_tail(μ::Union{_Mixture,WeightedMeasure}, x::Real) = last(_component_tails(μ, x))
_right_tail(μ::Dirac, x::Real) = exp(_log_right_tail(μ, x))

# `P(X ≥ k) = P(X > k - 1)` on the integers. This takes just one tail
# evaluation. At the smallest machine integer, subtraction would wrap.
@inline function _log_right_tail_with_atom(d::MeasureFamily, k::Base.BitInteger)
    cdfrule(d) isa IntegerTails && k > typemin(typeof(k)) && return _log_right_tail(d, k - 1)
    return _log_tail_plus_atom(d, k)
end

@inline _log_right_tail_with_atom(μ::AbstractMeasure, x::Real) = _log_tail_plus_atom(μ, x)
function _log_tail_plus_atom(μ, x)
    ℓ = _log_right_tail(μ, x)
    _has_atoms(μ) || return ℓ
    ℓ_atom = _atom_logmass(μ, x)
    R = float(promote_type(typeof(ℓ), typeof(ℓ_atom)))
    # Two absent atoms give logaddexp(-Inf, -Inf), whose partials are undefined.
    _primal_val(ℓ_atom) == -Inf && return convert(R, ℓ)
    if _primal_val(ℓ) == -Inf && isfinite(ℓ_atom) && _is_ad_dual(ℓ)
        # The mass is zero, but its derivative may not be
        q = _right_tail(μ, x)
        return convert(R, ℓ_atom + (_primal_iszero(q) ? log1p(q * exp(-ℓ_atom)) : zero(R)))
    end
    return convert(R, LogExpFunctions.logaddexp(ℓ, ℓ_atom))
end
