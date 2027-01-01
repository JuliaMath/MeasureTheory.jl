# Summaries of data that stand in for a pass over it: moments, groups, and the triangular
# factor of a least-squares problem. Each is computed when data is bound, and read by a
# function whose cost does not depend on the number of data.

###############################################################################
# Moments

"""
    sumsq_about(M::Moments, μ, s)

`Σ ((xᵢ - μ) / s)²` from the moments of the `xᵢ`.
"""
@inline function sumsq_about(M::Moments, μ, s)
    t = checked_div((M.anchor - wide(μ)) + M.shift, s)
    return M.n * checked_pow(t, 2) + checked_div(checked_div(M.m2, s), s)
end

# Keep the indices themselves, including repeated or non-contiguous
# indices. Never evaluate a branch on a row belonging to the other one.
function partition_rows(domain, predicate::F) where {F}
    yes, no = eltype(domain)[], eltype(domain)[]
    for i in domain
        push!(predicate(i) ? yes : no, i)
    end
    return (yes, no)
end
selected_rows(partition, branch) = branch ? first(partition) : last(partition)

###############################################################################
# Groups

"""
    GroupedTable

The positions of a domain, grouped by a key. For the `k`-th distinct key, `unique_keys[k]` is
the first index with that key and `counts[k]` the number of them; `labels` gives the group of
each position.
"""
struct GroupedTable{I}
    unique_keys::Vector{I}
    counts::Vector{Int}
    labels::Vector{Int}
end

groups(tbl::GroupedTable) = eachindex(tbl.counts)

"""
    group_by(domain, key) -> GroupedTable
"""
function group_by(domain, key::F) where {F}
    isempty(domain) && return GroupedTable(collect(domain), Int[], Int[])
    seen = Dict{typeof(key(first(domain))),Int}()
    tbl = _group_by(seen, domain, key)
    return tbl === nothing ? _group_by(Dict{Any,Int}(), domain, key) : tbl
end

# `nothing` if a key is not of the type that `seen` holds
function _group_by(seen::Dict{K,Int}, domain, key::F) where {K,F}
    tbl = GroupedTable(eltype(domain)[], Int[], Int[])
    for i in domain
        k = key(i)
        k isa K || return nothing
        label = get!(seen, k, length(seen) + 1)
        if label > length(tbl.counts)
            push!(tbl.unique_keys, i)
            push!(tbl.counts, 0)
        end
        tbl.counts[label] += 1
        push!(tbl.labels, label)
    end
    return tbl
end

"""
    reduce_grouped(monoid, tbl::GroupedTable, domain, f)

One reduction of `f(i)` for each group of `tbl`, in a single pass over the domain.
"""
function reduce_grouped(m::AbstractMonoid, tbl::GroupedTable, domain, f::F) where {F}
    accs = Vector{typeof(first_acc(m, f(first(domain))))}(undef, length(tbl.counts))
    return _reduce_grouped!(accs, m, tbl, domain, f)
end

function _reduce_grouped!(accs::Vector{A}, m, tbl, domain, f::F) where {A,F}
    started = fill(false, length(accs))
    for (i, k) in zip(domain, tbl.labels)
        acc = started[k] ? step(m, accs[k], f(i)) : first_acc(m, f(i))
        # Elements of several types: start over with room for all of them
        acc isa A || return _reduce_grouped!(Vector{Any}(undef, length(accs)), m, tbl, domain, f)
        accs[k] = acc
        started[k] = true
    end
    return map(acc -> result(m, acc, acc), accs)
end

###############################################################################
# Least squares: `Σᵢ ((zᵢ + Σ_c X[i, c] θ[c]) / s)²`
#
# With `X = QR` this is `‖(Q'z)₁ + Rθ‖² / s² + ‖(Q'z)₂‖² / s²`. QR avoids squaring the
# condition number, but rounding in the factorization can still swamp small residuals.
# Use the column norms to check for cancellation when the coefficients are known.
#
# The columns of `X` come in blocks. A block is a function `i -> X[i, c]` for a single
# column, or a pair `(J, (i, j) -> X[i, j])` for a column for each `j ∈ J`. The coefficients
# are given by block too, as a number or as a function of `j`.

struct LeastSquaresDesign{F,T,A<:Tuple}
    factor::F
    triangle::Matrix{T}     # R', since evaluation reads it by rows of R
    axes::A                 # for each block, `J` or `nothing`
    workspace::Vector{T}    # saves allocating a copy of the response each time it changes
end

struct LeastSquares{T,A<:Tuple}
    triangle::Matrix{T}
    projection::Vector{T}
    rest::T
    axes::A
    column_norms::Vector{T}
end
function LeastSquares(triangle, projection, rest, axes)
    # R is stored transposed. Each row has the norm of the corresponding column of X.
    return LeastSquares(triangle, projection, rest, axes, map(LinearAlgebra.norm, eachrow(triangle)))
end

# Rounding errors in the fitted values scale with Σⱼ ‖X[:,j]‖ |θⱼ|, even
# when they cancel one another or the response. If over six digits could
# be lost relative to the residual or noise scale, use the original sum.
@inline function _checked_ssq(ssq, scale, magnitude)
    magnitude / abs(scale) <= 1e6 * max(1, sqrt(ssq)) && return ssq
    return _nan(ssq)
end

_axis(_) = nothing
_axis((J, _)::Tuple) = J
_width(_) = 1
_width((J, _)::Tuple) = length(J)

# Write row `i` of the design matrix to `row`, starting at column `c`
@inline _fill_block!(row, c, i, f) = (row[c] = wide(f(i)); c + 1)
@inline function _fill_block!(row, c, i, (J, f)::Tuple)
    for j in J
        row[c] = wide(f(i, j))
        c += 1
    end
    return c
end
@inline _fill_row!(_, _, _, ::Tuple{}) = nothing
@inline _fill_row!(row, c, i, blocks::Tuple) =
    _fill_row!(row, _fill_block!(row, c, i, first(blocks)), i, Base.tail(blocks))

function _fill_rows!(X, domain, blocks)
    foreach((k, i) -> _fill_row!(view(X, k, :), 1, i, blocks), axes(X, 1), domain)
    return X
end

_entry(i, f) = wide(f(i))
_entry(i, (J, f)::Tuple) = wide(f(i, first(J)))
function _entry_type(domain, blocks)
    T = promote_type(map(b -> typeof(_entry(first(domain), b)), blocks)...)
    # At dependent columns the QR factors need not be differentiable even
    # though the sum of squares is. Let the runner use the definition for
    # dual-valued inputs to the factorization. Coefficients are applied later.
    T <: AbstractFloat || throw(ArgumentError("QR summaries require floating-point entries"))
    return T
end

"""
    l2_qr_design(domain, blocks...)

The QR factorization of the design matrix with a row for each `i ∈ domain`.
"""
function l2_qr_design(domain, blocks::Vararg{Any,B}) where {B}
    T = _entry_type(domain, blocks)
    X = Matrix{T}(undef, length(domain), sum(_width, blocks))
    F = LinearAlgebra.qr!(_fill_rows!(X, domain, blocks))
    return LeastSquaresDesign(F, permutedims(F.R), map(_axis, blocks), Vector{T}(undef, length(domain)))
end

"""
    l2_qr_project(design, domain, z) -> LeastSquares

The least-squares summary for the response `z(i)`.
"""
function l2_qr_project(design::LeastSquaresDesign, domain, z::F) where {F}
    T = promote_type(eltype(design.workspace), typeof(wide(z(first(domain)))))
    v = T === eltype(design.workspace) ? design.workspace : Vector{T}(undef, length(domain))
    for (k, i) in enumerate(domain)
        v[k] = wide(z(i))
    end
    LinearAlgebra.lmul!(design.factor.Q', v)
    m = size(design.triangle, 2)
    triangle = convert(Matrix{T}, design.triangle)
    return LeastSquares(triangle, v[1:m], LinearAlgebra.norm(view(v, (m + 1):length(v))), design.axes)
end

"""
    l2_triangle(domain, z, blocks...) -> LeastSquares

The same summary as `l2_qr_project(l2_qr_design(domain, blocks...), domain, z)`, from one pass
over the data that stores a few rows at a time instead of the whole factorization.
"""
function l2_triangle(domain, z::F, blocks::Vararg{Any,B}) where {F,B}
    buffer = _triangle_buffer(domain, z, blocks)
    return _summary!(buffer, domain, z, blocks)
end

function _triangle_buffer(domain, z, blocks)
    P = sum(_width, blocks)
    # The first `P + 1` rows hold the triangle of the rows seen so far
    return zeros(_entry_type(domain, (blocks..., z)), 4 * (P + 1) + 32, P + 1)
end

function _summary!(buffer, domain, z, blocks)
    P = size(buffer, 2) - 1
    _triangle!(buffer, domain, (blocks..., z))
    return LeastSquares(
        permutedims(buffer[1:P, 1:P]), buffer[1:P, P + 1], abs(buffer[P + 1, P + 1]), map(_axis, blocks),
    )
end

"""
    grouped_triangles(table, domain, z, blocks...)

One triangular least-squares summary per group. Bucket the original indices
in linear time so that the QR scratch space can be reused across groups.
Only the summaries survive preparation.
"""
function grouped_triangles(tbl::GroupedTable{I}, domain, z::F, blocks::Vararg{Any,B}) where {I,F,B}
    rows = Vector{I}(undef, length(tbl.labels))
    ends = cumsum(tbl.counts)
    pos = ends .- tbl.counts
    for (i, k) in zip(domain, tbl.labels)
        pos[k] += 1
        rows[pos[k]] = i
    end
    buffer = _triangle_buffer(domain, z, blocks)
    return map(groups(tbl)) do k
        first_row = ends[k] - tbl.counts[k] + 1
        fill!(buffer, zero(eltype(buffer)))
        _summary!(buffer, view(rows, first_row:ends[k]), z, blocks)
    end
end

# A function of its own, since the element type of `buffer` may not be inferred above
function _triangle!(buffer, domain, columns)
    first_free = size(buffer, 2) + 1
    row = first_free
    for i in domain
        if row > size(buffer, 1)
            _retriangulate!(buffer)
            row = first_free
        end
        _fill_row!(view(buffer, row, :), 1, i, columns)
        row += 1
    end
    return _retriangulate!(buffer)
end

# Replace the rows of `A` by those of its triangular factor
function _retriangulate!(A)
    for k in axes(A, 2)
        below = view(A, k:size(A, 1), k)
        τ = LinearAlgebra.reflector!(below)
        LinearAlgebra.reflectorApply!(below, τ, view(A, k:size(A, 1), (k + 1):size(A, 2)))
        fill!(view(below, 2:length(below)), 0)
    end
    return A
end

"""
    l2_qr_eval_ssq(S::LeastSquares, s, θ...)

`Σᵢ ((zᵢ + Σ_c X[i, c] θ[c]) / s)²`, where `θ` gives the coefficients of each block. This only
occurs in terms. Its value is defined by [`least_squares_term`](@ref).
"""
function l2_qr_eval_ssq end

###############################################################################

"""
    tabulate(f, domains...)

The array of `f(j...)` for `j` in the product of the domains.
"""
tabulate(f::F, domains...) where {F} = map(js -> f(js...), Iterators.product(domains...))
