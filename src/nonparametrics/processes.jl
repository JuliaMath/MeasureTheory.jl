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

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, m::AtomicMeasure)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, m)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, m::AtomicMeasure) where {T}
    k = rand(rng, Int, StickBreakingDiscrete(m.sticks))
    return m.atoms[k]
end

###############################################################################
# DirichletProcess and PitmanYorProcess

"""
    AbstractProcess <: AbstractMeasure

Abstract supertype for nonparametric stochastic process measures such as
[`DirichletProcess`](@ref) and [`PitmanYorProcess`](@ref).
"""
abstract type AbstractProcess <: AbstractMeasure end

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

Base.:(==)(a::DirichletProcess, b::DirichletProcess) = a.α == b.α && a.base == b.base

function Pretty.tile(proc::DirichletProcess{<:Real,Nothing})
    return Pretty.literal("DirichletProcess(α = ") *
           Pretty.tile(proc.α) *
           Pretty.literal(")")
end

function Pretty.tile(proc::DirichletProcess)
    return Pretty.literal("DirichletProcess(α = ") *
           Pretty.tile(proc.α) *
           Pretty.literal(", base = ") *
           Pretty.tile(proc.base) *
           Pretty.literal(")")
end

MeasureBase.paramsof(proc::DirichletProcess{<:Real,Nothing}) = (α = proc.α,)
MeasureBase.paramsof(proc::DirichletProcess) = (α = proc.α, base = proc.base)

"""
    PitmanYorProcess(α, d)
    PitmanYorProcess(α, d, base::AbstractMeasure)

Two-parameter Pitman-Yor process with strength `α` and discount `d`
(`0 ≤ d < 1`, `α > -d`, and `α ≥ 0` when `d == 0`).

Like [`DirichletProcess`](@ref), supports both the partition / urn form (without
`base`) and the random discrete measure form (with `base`).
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

Base.:(==)(a::PitmanYorProcess, b::PitmanYorProcess) =
    a.α == b.α && a.d == b.d && a.base == b.base

function Pretty.tile(proc::PitmanYorProcess{<:Real,Nothing})
    return Pretty.literal("PitmanYorProcess(α = ") *
           Pretty.tile(proc.α) *
           Pretty.literal(", d = ") *
           Pretty.tile(proc.d) *
           Pretty.literal(")")
end

function Pretty.tile(proc::PitmanYorProcess)
    return Pretty.literal("PitmanYorProcess(α = ") *
           Pretty.tile(proc.α) *
           Pretty.literal(", d = ") *
           Pretty.tile(proc.d) *
           Pretty.literal(", base = ") *
           Pretty.tile(proc.base) *
           Pretty.literal(")")
end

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

function logrising(x, n::Integer)
    return loggamma(x + n) - loggamma(x)
end

"""
    expected_distinct(proc::AbstractProcess, n::Int) -> Float64

Expected number of distinct clusters in a sample of size `n` from a Dirichlet or
Pitman-Yor process.
"""
function expected_distinct(proc::AbstractProcess, n::Int)
    n ≥ 0 || throw(DomainError(n, "Sample size n must be non-negative"))
    n == 0 && return 0.0
    n == 1 && return 1.0
    α = float(proc.α)
    d = _proc_discount(proc)
    if iszero(d)
        iszero(α) && return 1.0
        return α * (digamma(α + n) - digamma(α))
    elseif iszero(α)
        return exp(loggamma(one(d) + d + (n - 1)) - loggamma(one(d) + d) - loggamma(n))
    else
        return (exp(logrising(α + d, n) - logrising(α + 1, n - 1)) - α) / d
    end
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
    α = float(proc.α)
    d = _proc_discount(proc)
    T = promote_type(typeof(α), typeof(d))
    K = 0
    n = 0
    ℓ_clusters = zero(T)
    for c_raw in counts
        c = Int(c_raw)
        c > 0 || continue
        K += 1
        n += c
        if c ≥ 2
            if iszero(d)
                ℓ_clusters += T(loggamma(c))
            else
                ℓ_clusters += T(loggamma(c - d) - loggamma(one(T) - d))
            end
        end
    end
    n ≤ 1 && return zero(T)

    ℓ_new = zero(T)
    if K ≥ 2
        if iszero(d)
            iszero(α) && return T(-Inf)
            ℓ_new = (K - 1) * log(T(α))
        else
            for k in 1:(K - 1)
                ℓ_new += log(T(α) + k * T(d))
            end
        end
    end

    ℓ_denom = T(loggamma(T(α) + n) - loggamma(T(α) + one(T)))
    return ℓ_new + ℓ_clusters - ℓ_denom
end

function _is_canonical_partition(z::AbstractVector)
    isempty(z) && return true
    max_k = 0
    for x in z
        (x isa Real && isfinite(x) && isinteger(x)) || return false
        xi = Int(x)
        (1 ≤ xi ≤ max_k + 1) || return false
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

function MeasureBase.logdensity_def(proc::_PartitionProcess, z::AbstractVector)
    T = float(promote_type(typeof(proc.α), typeof(_proc_discount(proc))))
    isempty(z) && return zero(T)
    _is_canonical_partition(z) || return T(-Inf)
    cv = getcounts(Int[Int(x) for x in z])
    return log_eppf(proc, cv.prefix)
end

###############################################################################
# One-step CRP Conditional Predictive: `proc | counts`

MeasureBase.basemeasure(
    ::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
) = CountingBase()

MeasureBase.massof(
    ::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
) = static(1.0)

MeasureBase.testvalue(
    ::Type{T},
    d::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
) where {T} = sum(d.constraint) == 0 ? NewCat : OldCat(findfirst(>(0), d.constraint.prefix))

function MeasureBase.insupportof(
    d::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
    cat::OldCat,
)
    counts = d.constraint
    sum(counts) == 0 && return false
    return cat.index ≥ 1 && counts[cat.index] > 0
end

function MeasureBase.insupportof(
    d::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
    ::NewCatType,
)
    counts = d.constraint
    sum(counts) == 0 && return true
    proc = d.parent
    return (float(proc.α) + num_nonzeros(counts) * _proc_discount(proc)) > 0
end

MeasureBase.insupportof(
    ::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
    ::Any,
) = false

function MeasureBase.logdensity_def(
    cm::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
    cat::OldCat,
)
    proc = cm.parent
    counts = cm.constraint
    α = float(proc.α)
    d = _proc_discount(proc)
    F = promote_type(typeof(α), typeof(d))
    n = sum(counts)
    n == 0 && return F(-Inf)
    cj = cat.index ≥ 1 ? counts[cat.index] : 0
    cj > 0 || return F(-Inf)
    return log(F(cj - d)) - log(F(n + α))
end

function MeasureBase.logdensity_def(
    cm::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
    ::NewCatType,
)
    proc = cm.parent
    counts = cm.constraint
    α = float(proc.α)
    d = _proc_discount(proc)
    F = promote_type(typeof(α), typeof(d))
    n = sum(counts)
    n == 0 && return zero(F)
    k = num_nonzeros(counts)
    num = F(α + k * d)
    num > zero(F) || return F(-Inf)
    return log(num) - log(F(n + α))
end

@inline function MeasureBase.rand_impl(
    ctx::MeasureBase.GenContext,
    cm::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, cm)
end

function Base.rand(
    rng::AbstractRNG,
    ::Type{R},
    cm::MeasureBase.ConditionalMeasure{<:_PartitionProcess,CountVector},
) where {R}
    counts = cm.constraint
    n = sum(counts)
    n == 0 && return NewCat
    proc = cm.parent
    α = float(proc.α)
    d = _proc_discount(proc)
    F = R <: AbstractFloat ? promote_type(R, typeof(α), typeof(d)) : promote_type(Float64, typeof(α), typeof(d))
    rng isa ConstantRNG && return OldCat(findfirst(>(0), counts.prefix))

    total_weight = F(n) + F(α)
    r = rand(rng, F) * total_weight
    cdf = zero(F)
    @inbounds for (ix, w) in enumerate(counts.prefix)
        if w > 0
            cdf += F(w) - F(d)
            r < cdf && return OldCat(ix)
        end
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
    cat = rand(v.rng, Float64, v.process | v.samples.counts)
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

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, proc::_PartitionProcess)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, proc)
end

function Base.rand(rng::AbstractRNG, ::Type, proc::_PartitionProcess)
    return InfiniteAssignment(rng, proc)
end

@inline function MeasureBase.rand_impl(
    ctx::MeasureBase.GenContext,
    proc::_RandomMeasureProcess,
)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, proc)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, proc::DirichletProcess{<:Real,<:AbstractMeasure}) where {T}
    FT = T <: AbstractFloat ? T : Float64
    iszero(proc.α) && return AtomicMeasure(
        StickSequence(StickCCDF(rng, one(FT), zero(FT), FT[one(FT), zero(FT)])),
        rand(rng, T, iid(proc.base)),
    )
    sticks = rand(rng, FT, StickBreaking(proc.α))
    atoms = rand(rng, T, iid(proc.base))
    return AtomicMeasure(sticks, atoms)
end

function Base.rand(rng::AbstractRNG, ::Type{T}, proc::PitmanYorProcess{<:Real,<:AbstractMeasure}) where {T}
    FT = T <: AbstractFloat ? T : Float64
    if iszero(proc.α) && iszero(proc.d)
        return AtomicMeasure(
            StickSequence(StickCCDF(rng, one(FT), zero(FT), FT[one(FT), zero(FT)])),
            rand(rng, T, iid(proc.base)),
        )
    end
    sticks = rand(rng, FT, StickBreaking(proc.α, proc.d))
    atoms = rand(rng, T, iid(proc.base))
    return AtomicMeasure(sticks, atoms)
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

function MixtureProcess(κ, proc::_RandomMeasureProcess)
    p_no_base = proc isa DirichletProcess ? DirichletProcess(proc.α) : PitmanYorProcess(proc.α, proc.d)
    return MixtureProcess(κ, proc.base, p_no_base)
end

MeasureBase.massof(::MixtureProcess) = static(1.0)

@inline function MeasureBase.rand_impl(ctx::MeasureBase.GenContext, mp::MixtureProcess)
    T = MeasureBase.get_precision(ctx)
    return rand(MeasureBase.get_rng(ctx), T, mp)
end

function _sample_assignments(rng::AbstractRNG, ::Type{T}, proc::_PartitionProcess) where {T}
    return rand(rng, T, proc)
end

function _sample_assignments(rng::AbstractRNG, ::Type{T}, sb::StickBreaking) where {T}
    sticks = rand(rng, T, sb)
    return rand(rng, Int, iid(StickBreakingDiscrete(sticks)))
end

function Base.rand(rng::AbstractRNG, ::Type{T}, mp::MixtureProcess) where {T}
    asgn = _sample_assignments(rng, T, mp.process)
    thetas = rand(rng, T, iid(mp.prior))
    κ = mp.κ
    components = κ.(thetas)
    obs_measures = components[asgn]
    samples = InfiniteSampleVector(rng, T, obs_measures)
    return InfiniteMixtureSample(asgn, components, samples)
end
