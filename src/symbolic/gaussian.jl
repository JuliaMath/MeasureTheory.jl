# A Gaussian prior x and an observation H*x + b + ε. A single triangular
# factorization gives both the predictive law and the conditional law.
# These rules apply to full-dimensional real Gaussians only. A rectangular
# scatter factor can change the reference measure.

function conjugate(::Type{MvNormal}, F::Union{Type{MvNormal},Type{Normal}}, prior::NamedTuple, like::NamedTuple, x)
    scalar = F === Normal
    line = _observation(get(like, :μ, nothing), x, scalar)
    line === nothing && return nothing
    H, shift = line
    noise = scalar ? (σ = _normal_sd(like),) : _scatter(like)
    scatter = _scatter(prior)
    (x in freevars(tosym(noise)) || !_full_scatter(noise) || !_full_scatter(scatter)) && return nothing
    μ = get(prior, :μ, nothing)
    dim = _factor_size(scatter, μ)
    dim === nothing && return nothing
    _compatible_shapes(H, dim, noise, shift, scalar) || return nothing
    S = SymCall(_root_factor, (scatter, dim))
    center = μ === nothing ? SymCall(_centered_at_zero, (S,)) : μ
    # Keep location out of the QR so changing a mean reuses the factors.
    blocks = SymCall(_gaussian_blocks, (S, H, noise, scalar))
    point = !scalar && _is(H, 1) && _is(shift, 0) ? center : SymCall(_predicted_mean, (H, center, shift, scalar))
    observed = symfield(blocks, :observed)
    sd = scalar ? SymCall(_projection_sd, (observed,)) : observed
    marginal = _dist(F; μ = point, σ = sd)
    posterior(y) = _dist(MvNormal; μ = SymCall(_conditional_mean, (blocks, center, y, point)),
                         σ = symfield(blocks, :conditional))
    return marginal, posterior
end

# Recognize a linear map followed by translations. An arbitrary independent
# expression may supply the matrix, the translation or the observation scale.
_observation(t, x, scalar) = !scalar && t == x ? (1., 0.) : nothing
function _observation(t::SymCall, x, scalar)
    length(t.args) == 2 || return nothing
    a, b = t.args
    if scalar && t.op === LinearAlgebra.dot
        a == x && !(x in freevars(b)) && return (b, 0.)
        b == x && !(x in freevars(a)) && return (a, 0.)
    elseif !scalar && t.op === (*) && b == x && !(x in freevars(a))
        return (a, 0.)
    elseif t.op in (+, -)
        left = x in freevars(a)
        part, offset = left ? (a, b) : (b, a)
        x in freevars(offset) && return nothing
        line = _observation(part, x, scalar)
        line === nothing && return nothing
        H, shift = line
        if !left && t.op === (-)
            return (SymCall(-, (H,)), _call(-, offset, shift))
        end
        return (H, _call(t.op, shift, offset))
    end
    return nothing
end

_scatter(p) = Base.structdiff(p, NamedTuple{(:μ,)})
function _full_scatter(p)
    isempty(p) && return true
    keys(p) in ((:σ,), (:Σ,), (:λ,), (:Λ,)) || return false
    f = only(p)
    f isa SymTerm && return true
    f isa Real && return MeasureTheory._ispos_real(f)
    f isa LinearAlgebra.Cholesky && return MeasureTheory._is_valid_factorization(f)
    f isa AbstractMatrix{<:Real} && size(f, 1) == size(f, 2) && all(isfinite, f) || return false
    (haskey(p, :Σ) || haskey(p, :Λ)) && return true # checked by the constructor
    return !iszero(last(LinearAlgebra.logabsdet(float(f))))
end

function _factor_size(scatter, μ)
    f = isempty(scatter) ? nothing : only(scatter)
    if f isa Union{AbstractMatrix,LinearAlgebra.Cholesky}
        μ isa AbstractVector && length(μ) != size(f, 1) && return nothing
        return size(f, 1)
    end
    μ === nothing && return f isa SymTerm ? SymCall(size, (f, 1)) : nothing
    return length(μ)
end

function _compatible_shapes(H, n, noise, shift, scalar)
    p = scalar ? 1 : H isa AbstractMatrix ? size(H, 1) : H isa Real ? n : nothing
    if n isa Integer
        H isa AbstractMatrix && size(H, 2) != n && return false
        H isa AbstractVector && length(H) != n && return false
    end
    if p isa Integer
        shift isa AbstractVector && length(shift) != p && return false
        R = isempty(noise) ? nothing : only(noise)
        R isa Union{AbstractMatrix,LinearAlgebra.Cholesky} && size(R, 1) != p && return false
    end
    return true
end

function _root_factor(p, n)
    if haskey(p, :Σ) || haskey(p, :Λ)
        L = MeasureTheory._with_lower(identity, MeasureTheory.with_cholesky(only(p)))
        p = haskey(p, :Σ) ? (σ = L,) : (λ = L',)
    end
    F = isempty(p) ? 1. : only(p)
    S = F isa Real ? LinearAlgebra.Diagonal(fill(float(F), n)) : float(F)
    size(S) == (n, n) || throw(DimensionMismatch("Expected a square Gaussian factor of size $n"))
    _full_scatter(p) || throw(ArgumentError("A Gaussian factor must be finite and have full rank"))
    return haskey(p, :λ) ? S \ LinearAlgebra.I : S
end

_centered_at_zero(S) = zeros(eltype(S), size(S, 1))
_projection_sd(S) = abs(only(S))
function _predicted_mean(H, m, b, scalar)
    predicted = scalar ? LinearAlgebra.dot(H, m) : H * m
    return b isa Real && iszero(b) && !scalar ? predicted : predicted + b
end

function _gaussian_blocks(S, H, noise, scalar)
    A = scalar ? transpose(H) * S : H * S
    p, n = size(A)
    R = _root_factor(noise, p)
    # In observation-first order the joint square root has rows [H*S R]
    # and [S 0]. Orthogonal changes of the independent standard variates
    # leave the law unchanged. Triangularizing makes the first p variates
    # determine y, with the remaining n independent of y.
    joint = [A R; S zeros(eltype(S), n, p)]
    L = _joint_root(joint)
    observed = LinearAlgebra.LowerTriangular(L[1:p, 1:p])
    cross = L[(p + 1):end, 1:p]
    conditional = LinearAlgebra.LowerTriangular(L[(p + 1):end, (p + 1):end])
    return (; observed, cross, conditional)
end

_lq_root(J) = transpose(LinearAlgebra.qr!(copy(transpose(J))).R)
function _joint_root(J::AbstractMatrix{T}) where {T}
    L = _lq_root(J)
    T <: Union{Float32,Float64} && !isempty(J) || return L
    # A tiny conditional root can lose all of its digits in rotations
    # involving the prior scale. Recompute just the factorization with
    # enough precision to cover the spread of the input exponents.
    large = maximum(abs, J)
    minimum(abs, LinearAlgebra.diag(L)) > sqrt(eps(T)) * large && return L
    isfinite(large) && !iszero(large) || return L
    small = minimum(abs(v) for v in J if !iszero(v))
    bits = max(256, 128 + exponent(large) - exponent(small))
    return setprecision(BigFloat, bits) do
        T.(_lq_root(BigFloat.(J)))
    end
end

function _conditional_mean(blocks, m, y, predicted)
    residual = y - predicted
    z = blocks.observed \ (residual isa Real ? [residual] : residual)
    return m + blocks.cross * z
end
