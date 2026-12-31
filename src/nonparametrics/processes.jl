# Assignments, Dirichlet & Pitman-Yor processes, AtomicMeasure, and MixtureProcess

export AbstractAssignment, Assignment, IndexedAssignment, InfiniteAssignment, assignedat
export AbstractProcess, DirichletProcess, PitmanYorProcess, ChineseRestaurant
export AtomicMeasure, expected_distinct, log_eppf
export MixtureProcess, InfiniteMixtureSample

###############################################################################
# Assignment & IndexedAssignment

"""
    AbstractAssignment <: AbstractVector{Union{Missing,Int}}

Abstract supertype for cluster assignment vectors mapping observation indices to
positive integer cluster labels (or `missing` when unassigned).
"""
abstract type AbstractAssignment <: AbstractVector{Union{Missing,Int}} end

Base.getindex(::AbstractAssignment, ::Missing) = missing

"""
    Assignment <: AbstractAssignment

Mutable cluster assignment vector tracking category indices, an assigned mask,
and an incrementally maintained [`CountVector`](@ref).
"""
struct Assignment <: AbstractAssignment
    cats::Vector{Int}
    assigned::BitVector
    counts::CountVector
end

getcounts(asgn::Assignment) = asgn.counts

function Assignment(cats::AbstractVector{<:Integer})
    ivec = Int[Int(c) for c in cats]
    counts = getcounts(ivec)
    return Assignment(ivec, trues(length(ivec)), counts)
end

Assignment() = Assignment(Int[])

function Assignment(n::Int)
    n ≥ 0 || throw(ArgumentError("Assignment length must be non-negative"))
    return Assignment(Vector{Int}(undef, n), falses(n), CountVector())
end

function Base.:(==)(a::Assignment, b::Assignment)
    a.assigned == b.assigned || return false
    return @views a.cats[a.assigned] == b.cats[b.assigned]
end

"""
    assignedat(asgn::AbstractAssignment, index::Int) -> Bool

Return `true` if `index` is within bounds and currently assigned to a cluster.
"""
function assignedat(asgn::Assignment, index::Int)
    return checkbounds(Bool, asgn.assigned, index) && @inbounds asgn.assigned[index]
end

assignedat(asgn::AbstractAssignment, index::Int) =
    checkbounds(Bool, asgn, index) && !ismissing(asgn[index])

function isconsistent(asgn::Assignment)
    isconsistent(asgn.counts) || return false
    actual = getcounts(Union{Missing,Int}[asgn[i] for i in 1:length(asgn)])
    return asgn.counts == actual
end

Base.size(asgn::Assignment) = (length(asgn.cats),)
Base.length(asgn::Assignment) = length(asgn.cats)

function Base.getindex(asgn::Assignment, n::Int)
    @boundscheck checkbounds(asgn, n)
    return @inbounds asgn.assigned[n] ? asgn.cats[n] : missing
end

function Base.push!(asgn::Assignment, cat::Int)
    push!(asgn.counts, cat)
    push!(asgn.cats, cat)
    push!(asgn.assigned, true)
    return asgn
end

function Base.insert!(asgn::Assignment, index::Int, cat::Int)
    checkbounds(asgn.cats, index)
    !assignedat(asgn, index) ||
        throw(ArgumentError("Assignment index $index is already assigned"))
    push!(asgn.counts, cat)
    @inbounds asgn.cats[index] = cat
    @inbounds asgn.assigned[index] = true
    return asgn
end

function Base.popat!(asgn::Assignment, index::Int)
    assignedat(asgn, index) ||
        throw(ArgumentError("Assignment index $index is not currently assigned"))
    k = @inbounds asgn.cats[index]
    popat!(asgn.counts, k)
    @inbounds asgn.assigned[index] = false
    return k
end

function Base.deleteat!(asgn::Assignment, index::Int)
    popat!(asgn, index)
    return asgn
end

"""
    IndexedAssignment{A,I} <: AbstractAssignment

Two-level hierarchical cluster assignment `base[indices]` where `indices[i]` maps
item `i` to an intermediate table/group and `base` maps that group to a top-level
dish/cluster.
"""
struct IndexedAssignment{A<:AbstractAssignment,I<:AbstractAssignment} <: AbstractAssignment
    base::A
    indices::I
end

Base.length(asgn::IndexedAssignment) = length(asgn.indices)
Base.size(asgn::IndexedAssignment) = (length(asgn.indices),)
Base.getindex(base::AbstractAssignment, index::AbstractAssignment) =
    IndexedAssignment(base, index)
Base.getindex(asgn::IndexedAssignment, index::Int) = asgn.base[asgn.indices[index]]

###############################################################################
# AtomicMeasure (realization of G ~ DirichletProcess(α, G₀) / PitmanYorProcess(α, d, G₀))

"""
    AtomicMeasure{T<:AbstractFloat,A<:AbstractInfiniteVector} <: AbstractMeasure

A random discrete probability measure `G = ∑_{k=1}^∞ w_k δ_{θ_k}` represented by
lazy stick-breaking weights `sticks::StickSequence{T}` and lazy atom draws
`atoms::A`.

Drawing `rand(rng, G)` samples `k ~ StickBreakingDiscrete(G.sticks)` and returns
`G.atoms[k]`.
"""
struct AtomicMeasure{T<:AbstractFloat,A<:AbstractInfiniteVector} <: AbstractMeasure
    sticks::StickSequence{T}
    atoms::A
end

MeasureBase.massof(::AtomicMeasure) = static(1.0)
MeasureBase.testvalue(::Type{T}, m::AtomicMeasure) where {T} = m.atoms[1]

MeasureBase.rand_impl(ctx::GenContext, m::AtomicMeasure) = m.atoms[rand_impl(ctx, StickBreakingDiscrete(m.sticks))]

###############################################################################
# DirichletProcess and PitmanYorProcess

"""
    AbstractProcess <: AbstractMeasure

Abstract supertype for nonparametric stochastic process measures such as
[`DirichletProcess`](@ref) and [`PitmanYorProcess`](@ref).
"""
abstract type AbstractProcess <: AbstractMeasure end

Pretty.tile(proc::AbstractProcess) = Pretty.literal(string(nameof(typeof(proc)))) * Pretty.tile(paramsof(proc))

"""
    DirichletProcess(α)
    DirichletProcess(α, base::AbstractMeasure)

Dirichlet process with concentration parameter `α`:

- **Partition form `DirichletProcess(α)`** (no base measure): Exchangeable
  partition process (Chinese Restaurant Process) over integer cluster assignments
  `(z₁, z₂, ...)`. `rand(dp)` returns a lazy [`InfiniteAssignment`](@ref);
  `logdensityof(dp, z)` evaluates the exact Ewens EPPF on canonical cluster
  assignment prefixes; `dp | counts` gives the one-step conditional distribution
  over `OldCat(j)` / `NewCat`.
- **Random measure form `DirichletProcess(α, base)`**: Distribution over random
  discrete probability measures with base measure `base` (`G₀`). `rand(dp)`
  returns an [`AtomicMeasure`](@ref) `G` from which clustered atoms `θ ~ G` can
  be drawn.
"""
struct DirichletProcess{A<:Real,B<:Union{Nothing,AbstractMeasure}} <: AbstractProcess
    α::A
    base::B

    function DirichletProcess(α::A, base::B = nothing) where {A<:Real,B<:Union{Nothing,AbstractMeasure}}
        α ≥ zero(A) || throw(DomainError(α, "DirichletProcess concentration α must be ≥ 0"))
        return new{A,B}(α, base)
    end
end

DirichletProcess(α::Real, base) = DirichletProcess(α, asmeasure(base))
DirichletProcess(; α = 1.0, base = nothing) = DirichletProcess(α, base)
DirichletProcess(nt::NamedTuple{(:α,)}) = DirichletProcess(nt.α, nothing)
DirichletProcess(nt::NamedTuple{(:α, :base)}) = DirichletProcess(nt.α, nt.base)

MeasureBase.paramsof(proc::DirichletProcess{<:Real,Nothing}) = (α = proc.α,)
MeasureBase.paramsof(proc::DirichletProcess) = (α = proc.α, base = proc.base)

"""
    PitmanYorProcess(α, d)
    PitmanYorProcess(α, d, base::AbstractMeasure)

Two-parameter Pitman-Yor process with strength `α` and discount `d`
(`0 ≤ d < 1`, `α > -d`, and `α ≥ 0` when `d == 0`).

Like [`DirichletProcess`](@ref), supports both the partition / urn form (without
`base`) and the random discrete measure form (with `base`).

For a large discount, most of the mass can be on atoms far down the list. A draw from an
[`AtomicMeasure`](@ref) realizes all atoms before its own, so for `d` above about `0.7`, some
draws need more memory than there is, and throw an error. The partition form has no such limit.
"""
struct PitmanYorProcess{T<:Real,B<:Union{Nothing,AbstractMeasure}} <: AbstractProcess
    α::T
    d::T
    base::B

    function PitmanYorProcess(
        α_in::Real,
        d_in::Real,
        base::B = nothing,
    ) where {B<:Union{Nothing,AbstractMeasure}}
        α, d = promote(α_in, d_in)
        T = typeof(α)
        zero(T) ≤ d < one(T) ||
            throw(DomainError(d, "PitmanYorProcess discount d must satisfy 0 ≤ d < 1"))
        (iszero(d) ? α ≥ zero(T) : α > -d) ||
            throw(DomainError(α, "PitmanYorProcess strength α must satisfy α > -d (and α ≥ 0 when d == 0)"))
        return new{T,B}(α, d, base)
    end
end

PitmanYorProcess(α::Real, d::Real, base) = PitmanYorProcess(α, d, asmeasure(base))
PitmanYorProcess(; α = 0.0, d = 0.5, base = nothing) = PitmanYorProcess(α, d, base)
PitmanYorProcess(nt::NamedTuple{(:α, :d)}) = PitmanYorProcess(nt.α, nt.d, nothing)
PitmanYorProcess(nt::NamedTuple{(:α, :d, :base)}) = PitmanYorProcess(nt.α, nt.d, nt.base)

MeasureBase.paramsof(proc::PitmanYorProcess{<:Real,Nothing}) = (α = proc.α, d = proc.d)
MeasureBase.paramsof(proc::PitmanYorProcess) = (α = proc.α, d = proc.d, base = proc.base)

"""
    ChineseRestaurant(α) -> DirichletProcess(α)
    ChineseRestaurant(α, d) -> PitmanYorProcess(α, d)

Convenience constructor for the partition-only Chinese Restaurant Process (and
its two-parameter Pitman-Yor generalization).
"""
ChineseRestaurant(α::Real) = DirichletProcess(α)
ChineseRestaurant(α::Real, d::Real) = iszero(d) ? DirichletProcess(α) : PitmanYorProcess(α, d)
ChineseRestaurant(; α = 1.0, d = 0.0) = ChineseRestaurant(α, d)

const _PartitionProcess = Union{
    DirichletProcess{<:Real,Nothing},
    PitmanYorProcess{<:Real,Nothing},
}
const _RandomMeasureProcess = Union{
    DirichletProcess{<:Real,<:AbstractMeasure},
    PitmanYorProcess{<:Real,<:AbstractMeasure},
}

@inline _proc_discount(::DirichletProcess{A}) where {A} = zero(float(A))
@inline _proc_discount(p::PitmanYorProcess{T}) where {T} = float(T)(p.d)

MeasureBase.massof(::AbstractProcess) = static(1.0)

"""
    expected_distinct(proc::AbstractProcess, n::Int) -> Float64

Expected number of distinct clusters in a sample of size `n` from a Dirichlet or
Pitman-Yor process.
"""
function expected_distinct(proc::AbstractProcess, n::Int)
    n ≥ 0 || throw(DomainError(n, "Sample size n must be non-negative"))
    n == 0 && return 0.0
    α, d = Float64(proc.α), Float64(_proc_discount(proc))
    # After `i` draws, a new cluster has probability `(α + d * clusters) / (α + i)`
    clusters = 1.0
    for i in 1:(n - 1)
        α + i < 100 || return _distinct_after(α, d, clusters, i, n)
        clusters += (α + d * clusters) / (α + i)
    end
    return clusters
end

# From `i` to `n` draws, `α + d * clusters` is multiplied by `Γ(α + n + d) / Γ(α + n) * Γ(α + i) / Γ(α + i + d)`. The
# difference of `loggamma`s would cancel for a large `α`, so this uses their asymptotic series in `w`.
function _distinct_after(α, d, clusters, i, n)
    w, w_end = α + i + (d - 1) / 2, α + n + (d - 1) / 2
    series(w) = (1 - d^2) / 24 * (inv(w^2) - (7 - 3d^2) / 40 * inv(w^4))
    growth = log1p((n - i) / w) + (series(w_end) - series(w))
    return clusters + (α + d * clusters) * (iszero(d) ? growth : expm1(d * growth) / d)
end

###############################################################################
# Exchangeable Partition Probability Function (EPPF) & Partition Measure API

"""
    log_eppf(proc::AbstractProcess, counts)

Compute Pitman's log Exchangeable Partition Probability Function (EPPF) for a
labeled partition with non-empty cluster sizes `counts = (c₁, ..., c_K)`:

```math
\\log p(A_1, \\dots, A_K) = \\sum_{k=1}^{K-1} \\log(\\alpha + k d)
    + \\sum_{j=1}^K \\log \\frac{\\Gamma(c_j - d)}{\\Gamma(1 - d)}
    - \\log \\frac{\\Gamma(\\alpha + n)}{\\Gamma(\\alpha + 1)}
```

(note: this is the probability of a specific partition, without combinatorial
allelic-spectrum multiplicity factors).
"""
function log_eppf(proc::AbstractProcess, counts)
    α, d = promote(float(proc.α), _proc_discount(proc))
    first_term = loggamma(1 - d)
    ℓ = zero(α)
    K = n = 0
    for c in counts
        c > 0 || continue
        # Of the factors `α + i` in the denominator, take one for each cluster, because for a large `α` they nearly cancel
        # those in the numerator
        K > 0 && (ℓ += _log_ratio(α + K * d, α + K, K * (d - 1)))
        c > 1 && (ℓ += loggamma(c - d) - first_term)
        K += 1
        n += c
    end
    return n ≤ 1 ? ℓ : ℓ - _log_rising(α + K, log(α + K), n - K)
end

"`log(a / b)`, given `a - b`"
@inline _log_ratio(a, b, a_minus_b) = 2a > b ? log1p(a_minus_b / b) : log(a / b)

function _is_canonical_partition(z::AbstractVector)
    isempty(z) && return true
    max_k = 0
    for x in z
        (x isa Real && isfinite(x) && isinteger(x)) || return false
        (1 ≤ x ≤ max_k + 1) || return false
        xi = Int(x)
        if xi > max_k
            max_k = xi
        end
    end
    return true
end

MeasureBase.basemeasure(::_PartitionProcess) = IID(CountingBase())
MeasureBase.testvalue(::Type{T}, ::_PartitionProcess) where {T} = [1, 1]

function MeasureBase.insupportof(proc::_PartitionProcess, z::AbstractVector)
    _is_canonical_partition(z) || return false
    if iszero(proc.α) && iszero(_proc_discount(proc)) && !isempty(z)
        return all(==(1), z)
    end
    return true
end
MeasureBase.insupportof(::_PartitionProcess, ::Any) = false
is_variate(::_PartitionProcess, x) = _is_real_vector(x)
describe_variate(::_PartitionProcess) = "a vector of cluster labels"

function MeasureBase.logdensity_def(proc::_PartitionProcess, z::AbstractVector)
    _is_canonical_partition(z) || return promote_type(float(typeof(proc.α)), typeof(_proc_discount(proc)))(-Inf)
    return log_eppf(proc, getcounts(_as_integers(z)).prefix)
end

###############################################################################
# One-step CRP Conditional Predictive: `proc | counts`

const _NextCluster = MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector}

MeasureBase.basemeasure(::_NextCluster) = CountingBase()
MeasureBase.massof(::_NextCluster) = static(1.0)
MeasureBase.testvalue(::Type{T}, d::_NextCluster) where {T} =
    iszero(sum(d.constraint)) ? NewCat : OldCat(findfirst(>(0), d.constraint.prefix))

# The probabilities are these weights over `α + n`, except that the first draw always makes a new cluster
_cluster_weight(d::_NextCluster, cat::OldCat) =
    cat.index ≥ 1 && d.constraint[cat.index] > 0 ? d.constraint[cat.index] - _proc_discount(d.parent) :
    zero(_proc_discount(d.parent))
_cluster_weight(d::_NextCluster, ::NewCatType) =
    d.parent.α + max(num_nonzeros(d.constraint), 1) * _proc_discount(d.parent)

MeasureBase.insupportof(d::_NextCluster, cat::OldCat) = _cluster_weight(d, cat) > 0
MeasureBase.insupportof(d::_NextCluster, cat::NewCatType) =
    iszero(sum(d.constraint)) || _cluster_weight(d, cat) > 0
MeasureBase.insupportof(::_NextCluster, ::Any) = false
is_variate(::_NextCluster, x) = x isa ClusterChoice
describe_variate(::_NextCluster) = "an `OldCat` or `NewCat`"

function MeasureBase.logdensity_def(d::_NextCluster, cat::ClusterChoice)
    n = sum(d.constraint)
    w, total = promote(float(_cluster_weight(d, cat)), float(d.parent.α + n))
    iszero(n) && return cat isa NewCatType ? zero(w) : oftype(w, -Inf)
    return log(w / total)
end

function MeasureBase.rand_impl(ctx::GenContext, d::_NextCluster)
    counts = d.constraint
    n = sum(counts)
    iszero(n) && return NewCat
    discount = _proc_discount(d.parent)
    F = promote_type(get_precision(ctx), typeof(d.parent.α), typeof(discount))
    left = rand(get_rng(ctx), F) * F(n + d.parent.α)
    for (i, c) in enumerate(counts.prefix)
        c > 0 || continue
        left -= F(c - discount)
        left < 0 && return OldCat(i)
    end
    return NewCat
end

###############################################################################
# InfiniteAssignment & Random Sampling from Processes

"""
    InfiniteAssignment{P<:_PartitionProcess} <: AbstractInfiniteVector{Int}

Lazy infinite sequence of integer cluster assignments generated sequentially via
the Chinese Restaurant / Pitman-Yor urn scheme.
"""
struct InfiniteAssignment{P<:_PartitionProcess} <: AbstractInfiniteVector{Int}
    rng::Random.Xoshiro
    process::P
    samples::Assignment

    function InfiniteAssignment(rng::AbstractRNG, process::P) where {P<:_PartitionProcess}
        return new{P}(sample_xoshiro(rng), process, Assignment())
    end
end

prefix(asgn::InfiniteAssignment) = asgn.samples.cats

function extend!(v::InfiniteAssignment)
    cat = rand(v.rng, v.process | v.samples.counts)
    n = getcat!(v.samples.counts, cat)
    push!(v.samples, n)
    return v
end

function Base.truncate(asgn::InfiniteAssignment, n::Int)
    n ≥ 0 || throw(ArgumentError("truncate length must be non-negative"))
    n == 0 && return Assignment()
    ensure_samples!(asgn, n)
    return Assignment(asgn.samples.cats[1:n])
end

MeasureBase.rand_impl(ctx::GenContext, proc::_PartitionProcess) = InfiniteAssignment(get_rng(ctx), proc)

MeasureBase.rand_impl(ctx::GenContext, proc::_RandomMeasureProcess) =
    AtomicMeasure(_rand_weights(ctx, proc), rand_impl(ctx, iid(proc.base)))

function _rand_weights(ctx, proc)
    T, α, d = get_precision(ctx), proc.α, _proc_discount(proc)
    # There's only one atom
    iszero(α) && iszero(d) && return StickSequence(StickCCDF(get_rng(ctx), one(T), zero(T), T[1, 0]))
    return rand_impl(ctx, StickBreaking(α, d))
end

###############################################################################
# MixtureProcess (generative nonparametric mixture measure)

@inline _unwrap_mixture_kernel(κ::ComposedFunction{typeof(iid)}) = κ.inner
@inline _unwrap_mixture_kernel(κ) = κ

"""
    InfiniteMixtureSample{S,A,C,V} <: AbstractInfiniteVector{S}

Lazy infinite sample from a [`MixtureProcess`](@ref), exposing:
- `assignments`: lazy cluster indices `(z₁, z₂, ...)`
- `components`: lazy component measures `(κ(θ₁), κ(θ₂), ...)`
- `samples`: lazy observations `y_i ~ components[assignments[i]]`

Indexing `mix[i]` or `mix[1:n]` directly indexes the observation sequence `samples`.
"""
struct InfiniteMixtureSample{S,A,C,V<:InfiniteSampleVector{S}} <: AbstractInfiniteVector{S}
    assignments::A
    components::C
    samples::V
end

prefix(m::InfiniteMixtureSample) = prefix(m.samples)
extend!(m::InfiniteMixtureSample) = (extend!(m.samples); m)
ensure_samples!(m::InfiniteMixtureSample, n::Int) = (ensure_samples!(m.samples, n); m)

"""
    MixtureProcess(κ, prior, process)
    MixtureProcess(κ, dp_with_base)

Generative nonparametric infinite mixture measure combining:
- `κ`: Observation kernel mapping component parameter `θ` to an `AbstractMeasure`
  (e.g., `Normal`, `θ -> Normal(θ.μ, θ.σ)`, or `iid ∘ Normal`)
- `prior`: Component parameter prior `G₀` (e.g., `NormalInvChiSq(0, 1, 1, 1)`)
- `process`: Partition or weight process (`DirichletProcess(α)`,
  `PitmanYorProcess(α, d)`, or `StickBreaking(α, d)`)
"""
struct MixtureProcess{K,Prior<:AbstractMeasure,Proc<:AbstractMeasure} <: AbstractMeasure
    κ::K
    prior::Prior
    process::Proc

    function MixtureProcess(κ_in, prior_in, process_in)
        κ = _unwrap_mixture_kernel(κ_in)
        prior = asmeasure(prior_in)
        process = asmeasure(process_in)
        return new{Core.Typeof(κ),typeof(prior),typeof(process)}(κ, prior, process)
    end
end

# Without the type parameters, which say nothing new
function Pretty.tile(d::Union{AtomicMeasure,MixtureProcess,StickBreakingIIDPredictive})
    fields = [Pretty.literal(repr(getfield(d, i))) for i in 1:fieldcount(typeof(d))]
    return Pretty.list_layout(fields; prefix = nameof(typeof(d)))
end

MixtureProcess(κ, proc::_RandomMeasureProcess) = MixtureProcess(κ, proc.base, _partition_process(proc))

_partition_process(proc::DirichletProcess) = DirichletProcess(proc.α)
_partition_process(proc::PitmanYorProcess) = PitmanYorProcess(proc.α, proc.d)

MeasureBase.massof(::MixtureProcess) = static(1.0)

function MeasureBase.rand_impl(ctx::GenContext, mp::MixtureProcess)
    asgn = _sample_assignments(ctx, mp.process)
    thetas = rand_impl(ctx, iid(mp.prior))
    components = mp.κ.(thetas)
    samples = InfiniteSampleVector(get_rng(ctx), get_precision(ctx), components[asgn])
    return InfiniteMixtureSample(asgn, components, samples)
end

_sample_assignments(ctx, proc) = rand_impl(ctx, proc)
_sample_assignments(ctx, sb::StickBreaking) = rand_impl(ctx, iid(StickBreakingDiscrete(rand_impl(ctx, sb))))

###############################################################################
# What nonparametric measures have in common with families

const HasVariateCheck = Union{IID,StickBreaking,StickBreakingIIDPredictive,_PartitionProcess,_NextCluster}

@inline MeasureBase.logdensityof_impl(d::HasVariateCheck, x) = _checked_logdensityof(d, x)

# `rand(rng, T, d)` with a `T` that isn't a floating-point type
MeasureBase.rand_impl(
    source::MeasureBase._TypedDraw,
    d::Union{HasVariateCheck,_RandomMeasureProcess,AtomicMeasure,MixtureProcess},
) = rand_impl(GenContext{Float64}(source.rng), d)
