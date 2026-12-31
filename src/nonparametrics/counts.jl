# Cluster choice and CountVector for nonparametric partition tracking

export ClusterChoice, OldCat, NewCat, NewCatType
export CountVector, getcounts, num_nonzeros, isconsistent

"""
    ClusterChoice

Algebraic union representing either joining an existing cluster `OldCat(index)`
or creating a new cluster `NewCat`.
"""
abstract type ClusterChoice end

"""
    OldCat(index::Int) <: ClusterChoice

Cluster choice selecting an existing occupied cluster `index ≥ 1`.
"""
struct OldCat <: ClusterChoice
    index::Int
end

"""
    NewCatType <: ClusterChoice

Singleton type of [`NewCat`](@ref), representing creation of a new cluster.
"""
struct NewCatType <: ClusterChoice end

"""
    NewCat

Singleton [`ClusterChoice`](@ref) value representing creation of a new cluster
in a Chinese Restaurant / Pitman-Yor conditional step `proc | counts`.
"""
const NewCat = NewCatType()

Base.show(io::IO, ::NewCatType) = print(io, "NewCat")

"""
    CountVector <: AbstractInfiniteVector{Int}

Infinite integer sequence tracking non-negative cluster counts with `O(1)` total
sum and `O(1)` empty-slot recycling.
"""
mutable struct CountVector <: AbstractInfiniteVector{Int}
    const prefix::Vector{Int}
    const empties::Set{Int}
    n_counts::Int
end

CountVector() = CountVector(Int[], Set{Int}(), 0)

function CountVector(counts::AbstractVector{<:Integer})
    pref = Vector{Int}(undef, length(counts))
    empties = Set{Int}()
    total = 0
    for (i, c_raw) in enumerate(counts)
        c = Int(c_raw)
        c ≥ 0 || throw(ArgumentError("CountVector counts must be non-negative, got $c"))
        @inbounds pref[i] = c
        if iszero(c)
            push!(empties, i)
        else
            total += c
        end
    end
    return CountVector(pref, empties, total)
end

prefix(cv::CountVector) = cv.prefix
default_element(::CountVector, ::Int) = 0

function extend!(cv::CountVector)
    push!(cv.prefix, 0)
    push!(cv.empties, lastindex(cv.prefix))
    return cv
end

Base.sum(cv::CountVector) = cv.n_counts

"""
    num_nonzeros(cv::CountVector) -> Int

Return the number of occupied (positive-count) clusters in `cv` in `O(1)` time.
"""
num_nonzeros(cv::CountVector) = length(cv.prefix) - length(cv.empties)

function Base.getindex(cv::CountVector, j::Int)
    j ≥ 1 || throw(BoundsError(cv, j))
    return get(cv.prefix, j, 0)
end

function Base.getindex(cv::CountVector, r::AbstractUnitRange{<:Integer})
    isempty(r) && return Int[]
    first(r) ≥ 1 || throw(BoundsError(cv, r))
    return Int[cv[Int(j)] for j in r]
end

function Base.getindex(cv::CountVector, inds::AbstractVector{<:Integer})
    isempty(inds) && return Int[]
    return Int[cv[Int(j)] for j in inds]
end

function Base.setindex!(::CountVector, ::Int, ::Int)
    throw(ArgumentError("setindex! is not supported for CountVector; use push! and popat!"))
end

# Zeros at the end don't matter
_occupied(cv::CountVector) = @view cv.prefix[1:something(findlast(!iszero, cv.prefix), 0)]
Base.:(==)(c1::CountVector, c2::CountVector) = _occupied(c1) == _occupied(c2)
Base.isequal(c1::CountVector, c2::CountVector) = c1 == c2
Base.hash(cv::CountVector, h::UInt) = hash(_occupied(cv), hash(CountVector, h))

"""
    isconsistent(x) -> Bool

Verify internal invariants of a [`CountVector`](@ref) or [`Assignment`](@ref).
"""
function isconsistent(cv::CountVector)
    sum(cv) == sum(cv.prefix; init = 0) || return false
    for (j, cj) in enumerate(cv.prefix)
        cj < 0 && return false
        if iszero(cj)
            j ∈ cv.empties || return false
        else
            j ∉ cv.empties || return false
        end
    end
    return all(j -> j ∈ eachindex(cv.prefix), cv.empties)
end

function popzero!(cv::CountVector)
    if isempty(cv.empties)
        push!(cv.prefix, 0)
        return lastindex(cv.prefix)
    else
        return pop!(cv.empties)
    end
end

getcat!(::CountVector, cat::OldCat) = cat.index
getcat!(cv::CountVector, ::NewCatType) = popzero!(cv)

function Base.push!(cv::CountVector, j::Int)
    j ≥ 1 || throw(BoundsError(cv, j))
    pref = cv.prefix
    empties = cv.empties
    if j ∈ eachindex(pref)
        delete!(empties, j)
    else
        k = length(pref)
        for idx in (k + 1):(j - 1)
            push!(empties, idx)
        end
        append!(pref, FillArrays.Zeros{Int}(j - k))
    end
    @inbounds pref[j] += 1
    cv.n_counts += 1
    return cv
end

function Base.popat!(cv::CountVector, j::Int)
    pref = cv.prefix
    j ∈ eachindex(pref) || throw(BoundsError(cv, j))
    cj = @inbounds pref[j]
    cj ≥ 1 || throw(ArgumentError("Cannot popat! position $j with zero count"))
    @inbounds pref[j] = cj - 1
    cv.n_counts -= 1
    if cj == 1
        push!(cv.empties, j)
    end
    return j
end

"""
    getcounts(v) -> CountVector

Build a [`CountVector`](@ref) tallying positive integer category indices from a
vector (skipping `missing` entries) or extract the maintained counts of an
[`Assignment`](@ref). It has a count for each index up to the largest one, so a huge index
needs a lot of memory.
"""
function getcounts(v::AbstractVector{<:Integer})
    isempty(v) && return CountVector()
    m = Int(maximum(v))
    minimum(v) ≥ 1 || throw(ArgumentError("Category indices in getcounts must be ≥ 1"))
    pref = zeros(Int, m)
    for j in v
        @inbounds pref[Int(j)] += 1
    end
    empties = Set{Int}(i for (i, c) in enumerate(pref) if iszero(c))
    return CountVector(pref, empties, length(v))
end

function getcounts(v::AbstractVector{<:Union{Missing,Integer}})
    cv = CountVector()
    for j in skipmissing(v)
        push!(cv, Int(j))
    end
    return cv
end
