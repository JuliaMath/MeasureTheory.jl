# Relational & three-valued proposition queries for `MeasureTheory.Symbolic`:
# mass finiteness/normalization (`true` | `false` | `nothing` for Unknown) and
# reference-measure domination / mutual singularity (`RefRelation`).

@enum RefRelation begin
    REL_EQUIVALENT
    REL_DOMINATED
    REL_SINGULAR
    REL_UNKNOWN
end

const _KNOWN_PROBABILITY_CTORS = Set{Any}([
    MeasureTheory.Normal,
    MeasureTheory.HalfNormal,
    MeasureTheory.Cauchy,
    MeasureTheory.HalfCauchy,
    MeasureTheory.StudentT,
    MeasureTheory.HalfStudentT,
    MeasureTheory.Laplace,
    MeasureTheory.Uniform,
    MeasureTheory.Beta,
    MeasureTheory.BetaPrime,
    MeasureTheory.Dirichlet,
    MeasureTheory.Gumbel,
    MeasureTheory.Exponential,
    MeasureTheory.MvNormal,
    MeasureTheory.InverseGamma,
    MeasureTheory.Bernoulli,
    MeasureTheory.Poisson,
    MeasureTheory.Binomial,
    MeasureTheory.Multinomial,
    MeasureTheory.LKJCholesky,
    MeasureTheory.NegativeBinomial,
    MeasureTheory.BetaBinomial,
    MeasureTheory.Gamma,
    MeasureTheory.SnedecorF,
    MeasureTheory.ScaledInvChiSq,
    MeasureTheory.NormalInvChiSq,
])

const _CONTINUOUS_1D_CTORS = Set{Any}([
    MeasureTheory.Normal,
    MeasureTheory.HalfNormal,
    MeasureTheory.Cauchy,
    MeasureTheory.HalfCauchy,
    MeasureTheory.StudentT,
    MeasureTheory.HalfStudentT,
    MeasureTheory.Laplace,
    MeasureTheory.Uniform,
    MeasureTheory.Beta,
    MeasureTheory.BetaPrime,
    MeasureTheory.Gumbel,
    MeasureTheory.Exponential,
    MeasureTheory.InverseGamma,
    MeasureTheory.Gamma,
    MeasureTheory.SnedecorF,
    MeasureTheory.ScaledInvChiSq,
])

const _DISCRETE_1D_CTORS = Set{Any}([
    MeasureTheory.Bernoulli,
    MeasureTheory.Poisson,
    MeasureTheory.Binomial,
    MeasureTheory.NegativeBinomial,
    MeasureTheory.BetaBinomial,
])

function _dist_kw_dict(d::Dist)::Dict{Symbol,Any}
    out = Dict{Symbol,Any}()
    for kw in d.kwargs
        out[kw.key] = kw.val
    end
    return out
end

# Guard check: returns `false` only if a concrete numeric parameter violates support,
# `true` if concrete parameters are valid or symbolic parameters are unconstrained/assumed in domain.
function _valid_dist_domain(d::Dist)::Bool
    kws = _dist_kw_dict(d)
    if d.ctor === MeasureTheory.Normal
        haskey(kws, :σ) && kws[:σ] isa Real && !(kws[:σ] > 0) && return false
        haskey(kws, :σ²) && kws[:σ²] isa Real && !(kws[:σ²] > 0) && return false
        haskey(kws, :τ) && kws[:τ] isa Real && !(kws[:τ] > 0) && return false
        return true
    elseif d.ctor === MeasureTheory.Beta
        haskey(kws, :α) && kws[:α] isa Real && !(kws[:α] > 0) && return false
        haskey(kws, :β) && kws[:β] isa Real && !(kws[:β] > 0) && return false
        return true
    elseif d.ctor === MeasureTheory.Binomial
        haskey(kws, :n) && kws[:n] isa Real && !(kws[:n] >= 0 && isinteger(kws[:n])) && return false
        haskey(kws, :p) && kws[:p] isa Real && !(0 <= kws[:p] <= 1) && return false
        return true
    elseif d.ctor === MeasureTheory.BetaBinomial
        haskey(kws, :n) && kws[:n] isa Real && !(kws[:n] >= 0 && isinteger(kws[:n])) && return false
        haskey(kws, :α) && kws[:α] isa Real && !(kws[:α] > 0) && return false
        haskey(kws, :β) && kws[:β] isa Real && !(kws[:β] > 0) && return false
        return true
    elseif d.ctor === MeasureTheory.Exponential || d.ctor === MeasureTheory.Poisson
        haskey(kws, :λ) && kws[:λ] isa Real && !(kws[:λ] > 0) && return false
        haskey(kws, :β) && kws[:β] isa Real && !(kws[:β] > 0) && return false
        return true
    elseif d.ctor === MeasureTheory.Bernoulli
        haskey(kws, :p) && kws[:p] isa Real && !(0 <= kws[:p] <= 1) && return false
        return true
    end
    return true
end

"""
    is_probability(μ) -> Union{Bool, Nothing}

Three-valued check (`true`, `false`, or `nothing` when unknown) of whether `μ`
has total mass `1`. Failure to prove `true` returns `nothing` rather than `false`
unless `μ` is provably non-unit-mass.
"""
function is_probability(raw_μ)::Union{Bool,Nothing}
    μ = tosym(raw_μ)
    if μ isa Dist
        μ.ctor in _KNOWN_PROBABILITY_CTORS && _valid_dist_domain(μ) && return true
        return nothing
    elseif μ isa DiracTerm
        return true
    elseif μ isa ZeroMeasure || μ isa LebesgueTerm || μ isa CountingTerm
        if μ isa LebesgueTerm && (μ.domain === MeasureBase.ℝ || μ.domain isa MeasureBase.RealValues)
            return false
        elseif μ isa CountingTerm && (μ.domain === MeasureBase.ℤ || μ.domain isa MeasureBase.IntegerValues)
            return false
        elseif μ isa ZeroMeasure
            return false
        end
        return nothing
    elseif μ isa HalfTerm
        return is_probability(μ.base)
    elseif μ isa SymPushforward
        return is_probability(μ.base)
    elseif μ isa Normalize
        return true
    elseif μ isa Scale
        p = is_probability(μ.base)
        if p === true && μ.factor isa Real
            return μ.factor == 1
        end
        return nothing
    elseif μ isa Product
        all_one = true
        for f in μ.factors
            pf = is_probability(f)
            pf === false && return false
            pf === nothing && (all_one = false)
        end
        return all_one ? true : nothing
    elseif μ isa NamedProduct
        all_one = true
        for f in μ.factors
            pf = is_probability(f)
            pf === false && return false
            pf === nothing && (all_one = false)
        end
        return all_one ? true : nothing
    elseif μ isa Power
        return is_probability(μ.base)
    elseif μ isa IndexedProduct
        if μ.kernel isa Lambda
            return is_probability(μ.kernel.body)
        end
        return nothing
    elseif μ isa Joint || μ isa SymBind
        p1 = is_probability(μ.base)
        p1 === false && return false
        if μ.kernel isa Lambda
            p2 = is_probability(μ.kernel.body)
            (p1 === true && p2 === true) && return true
        end
        return nothing
    end
    return nothing
end

function _is_1d_lebesgue_like(μ)::Bool
    return (μ isa LebesgueTerm && (μ.domain === MeasureBase.ℝ || μ.domain isa MeasureBase.RealValues)) ||
           (μ isa Dist && μ.ctor in _CONTINUOUS_1D_CTORS)
end

function _is_1d_atomic_like(μ)::Bool
    return μ isa DiracTerm || μ isa CountingTerm ||
           (μ isa Dist && μ.ctor in _DISCRETE_1D_CTORS)
end

# Detect diagonal/lower-dimensional tuple embedding `(@λ x -> (e1(x), e2(x), ...))_* μ`
# from a 1D base measure into a k-tuple (`k >= 2`).
function _is_lower_dim_tuple_embedding(μ)::Union{Int,Nothing}
    if μ isa SymPushforward && μ.map isa Lambda && length(μ.map.vars) == 1 &&
       μ.map.body isa TupleTerm && length(μ.map.body.elems) >= 2 &&
       (_is_1d_lebesgue_like(μ.base) || _is_1d_atomic_like(μ.base))
        return length(μ.map.body.elems)
    end
    return nothing
end

function _is_full_rank_lebesgue_tuple(μ)::Union{Int,Nothing}
    if μ isa Product && length(μ.factors) >= 2 && all(_is_1d_lebesgue_like, μ.factors)
        return length(μ.factors)
    elseif μ isa Power && _is_1d_lebesgue_like(μ.base) && μ.dims isa Integer && μ.dims >= 2
        return Int(μ.dims)
    end
    return nothing
end

"""
    reference_relation(μ, ν) -> RefRelation

Determine the symbolic domination / singularity relationship between measures `μ` and `ν`:
- `REL_EQUIVALENT`: mutually absolutely continuous (`μ ≪ ν` and `ν ≪ μ`)
- `REL_DOMINATED`: `μ ≪ ν`
- `REL_SINGULAR`: `μ ⊥ ν` (mutually singular)
- `REL_UNKNOWN`: cannot be established statically
"""
function reference_relation(raw_μ, raw_ν)::RefRelation
    μ = tosym(raw_μ)
    ν = tosym(raw_ν)
    alphaequiv(μ, ν) && return REL_EQUIVALENT

    # Lower-dimensional diagonal embedding (e.g. `(x -> (x, x))_* Normal()`) is singular
    # relative to k-dimensional product Lebesgue / continuous product measures!
    emb_k = _is_lower_dim_tuple_embedding(μ)
    leb_k = _is_full_rank_lebesgue_tuple(ν)
    if emb_k !== nothing && leb_k !== nothing && emb_k == leb_k
        return REL_SINGULAR
    end
    emb_k2 = _is_lower_dim_tuple_embedding(ν)
    leb_k2 = _is_full_rank_lebesgue_tuple(μ)
    if emb_k2 !== nothing && leb_k2 !== nothing && emb_k2 == leb_k2
        return REL_SINGULAR
    end

    # Atomic vs continuous 1D measures are mutually singular
    if (_is_1d_atomic_like(μ) && _is_1d_lebesgue_like(ν)) ||
       (_is_1d_lebesgue_like(μ) && _is_1d_atomic_like(ν))
        return REL_SINGULAR
    end

    # Full-support 1D continuous families (Normal, Cauchy, Laplace, StudentT, Logistic, Lebesgue(ℝ))
    if μ isa LebesgueTerm && (μ.domain === MeasureBase.ℝ || μ.domain isa MeasureBase.RealValues) &&
       ν isa Dist && ν.ctor in (MeasureTheory.Normal, MeasureTheory.Cauchy, MeasureTheory.Laplace, MeasureTheory.StudentT)
        return REL_EQUIVALENT
    end
    if ν isa LebesgueTerm && (ν.domain === MeasureBase.ℝ || ν.domain isa MeasureBase.RealValues) && _is_1d_lebesgue_like(μ)
        return (μ isa Dist && μ.ctor in (MeasureTheory.Normal, MeasureTheory.Cauchy, MeasureTheory.Laplace, MeasureTheory.StudentT)) ?
               REL_EQUIVALENT : REL_DOMINATED
    end

    # Product componentwise relation
    if μ isa Product && ν isa Product && length(μ.factors) == length(ν.factors)
        rels = RefRelation[reference_relation(a, b) for (a, b) in zip(μ.factors, ν.factors)]
        any(==(REL_SINGULAR), rels) && return REL_SINGULAR
        all(==(REL_EQUIVALENT), rels) && return REL_EQUIVALENT
        all(r -> r in (REL_EQUIVALENT, REL_DOMINATED), rels) && return REL_DOMINATED
    end

    # Product of 1D continuous vs Power(Lebesgue(), k)
    if μ isa Product && ν isa Power && ν.dims isa Integer && length(μ.factors) == ν.dims
        rels = RefRelation[reference_relation(f, ν.base) for f in μ.factors]
        any(==(REL_SINGULAR), rels) && return REL_SINGULAR
        all(==(REL_EQUIVALENT), rels) && return REL_EQUIVALENT
        all(r -> r in (REL_EQUIVALENT, REL_DOMINATED), rels) && return REL_DOMINATED
    end
    if emb_k !== nothing && ν isa Power && ν.dims isa Integer && emb_k == ν.dims && _is_1d_lebesgue_like(ν.base)
        return REL_SINGULAR
    end

    # Weighted / Scaled preserves domination of base
    if μ isa LogWeight
        r = reference_relation(μ.base, ν)
        r in (REL_EQUIVALENT, REL_DOMINATED) && return REL_DOMINATED
        r === REL_SINGULAR && return REL_SINGULAR
    end
    if μ isa Scale && !(μ.factor isa Real && iszero(μ.factor))
        return reference_relation(μ.base, ν)
    end

    return REL_UNKNOWN
end

is_dominated_by(μ, ν)::Union{Bool,Nothing} = (
    r = reference_relation(μ, ν);
    r in (REL_EQUIVALENT, REL_DOMINATED) ? true : (r === REL_SINGULAR ? false : nothing)
)

is_mutually_singular(μ, ν)::Union{Bool,Nothing} = (
    r = reference_relation(μ, ν);
    r === REL_SINGULAR ? true : (r in (REL_EQUIVALENT, REL_DOMINATED) ? false : nothing)
)
