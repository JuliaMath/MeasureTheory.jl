# What can be said about measures without evaluating them: total mass, and whether one measure
# has a density with respect to another. Answers have three values, since "not known" is not "no".
#
# Parameters that are variables are assumed to have values that make sense for the family.

using .MeasureTheory:
    BetaBinomial, BetaPrime, Dirichlet, Gumbel, InverseGamma, LKJCholesky, Laplace, Multinomial, MvNormal,
    DirichletMultinomial, NegativeBinomial, NormalInvChiSq, ScaledInvChiSq, SnedecorF, StudentT

###############################################################################
# Families, by type. `test/symbolic/properties/simplify.jl` compares these with the package's own
# `massof` and `rootmeasure`, which need parameters that are numbers.

const PositiveOnReals = Union{Type{Normal},Type{Cauchy},Type{StudentT},Type{Laplace},Type{Gumbel}}
const PartOfReals = Union{
    Type{Uniform},Type{Beta},Type{BetaPrime},Type{Exponential},Type{InverseGamma},Type{Gamma},Type{SnedecorF},
    Type{ScaledInvChiSq},
}
const OnIntegers = Union{Type{Bernoulli},Type{Poisson},Type{Binomial},Type{NegativeBinomial},Type{BetaBinomial},Type{Categorical}}
const Multivariate = Union{
    Type{Dirichlet},Type{DirichletMultinomial},Type{MvNormal},Type{Multinomial},Type{LKJCholesky},Type{NormalInvChiSq},
}

"Whether each member of a family is a probability measure"
is_normalized_family(_) = false
is_normalized_family(::Union{PositiveOnReals,PartOfReals,OnIntegers,Multivariate}) = true

"The measure that the densities of a family refer to, or `nothing` if it isn't known"
family_root(_) = nothing
family_root(::Union{PositiveOnReals,PartOfReals}) = LebesgueTerm()
family_root(::OnIntegers) = CountingTerm()

"Whether the density of each member of a family is positive everywhere"
is_positive_family(_) = false
is_positive_family(::PositiveOnReals) = true

"Whether a parameter of a family can have this value. Variables and values not understood can."
is_valid_parameter(_, ::Val, _) = true
is_valid_parameter(_, ::Union{Val{:σ},Val{:σ²},Val{:τ},Val{:λ},Val{:k},Val{:α},Val{:β},Val{:ν},Val{:ν1},Val{:ν2},Val{:r},Val{:s²}}, x::Real) =
    0 < x < Inf
is_valid_parameter(_, ::Val{:p}, x::Real) = 0 <= x <= 1
is_valid_parameter(_, ::Val{:n}, x::Real) = MeasureTheory._isnonneg_int(x)
is_valid_parameter(_, ::Union{Val{:μ},Val{:logσ},Val{:logλ},Val{:logβ},Val{:logitp},Val{:a},Val{:b}}, x::Real) = isfinite(x)
is_valid_parameter(::Type{Beta}, ::Val{:μ}, x::Real) = 0 < x < 1
is_valid_parameter(::Union{Type{Dirichlet},Type{DirichletMultinomial}}, ::Val{:α}, x::AbstractArray{<:Real}) =
    all(MeasureTheory._ispos_real, x)
is_valid_parameter(::Type{Poisson}, ::Val{:λ}, x::Real) = MeasureTheory._isnonneg_real(x)
is_valid_parameter(::Type{NegativeBinomial}, ::Val{:p}, x::Real) = 0 <= x < 1

function are_valid(d::Dist)
    # Finite endpoints need not define an interval. Check their order when both are known.
    if d.ctor === Uniform
        p = parameters(d)
        if get(p, :a, nothing) isa Real && get(p, :b, nothing) isa Real
            return MeasureTheory.valid_params(Uniform(p.a, p.b))
        end
    elseif d.ctor === DirichletMultinomial
        p = parameters(d)
        categories = get(p, :α, get(p, :logα, get(p, :μ, nothing)))
        if categories isa AbstractVector && isempty(categories) && p.n isa Real
            return iszero(p.n)
        end
    elseif d.ctor === Categorical
        p = parameters(d)
        length(p) == 1 && only(p) isa AbstractVector{<:Real} && return MeasureTheory.valid_params(Categorical(; p...))
    end
    return all(a -> is_valid_parameter(d.ctor, Val(a.key), a.val), d.kwargs)
end

###############################################################################
# Mass

"""
    Linear()
    Logarithmic()

How to combine masses: as they are, or as their logarithms.
"""
struct Linear end
struct Logarithmic end

"""
    total_mass(scale::Union{Linear,Logarithmic}, μ)

The mass of `μ`, or its logarithm, as a term. It contains [`Mass`](@ref) or [`LogMass`](@ref) of
the parts of `μ` whose mass isn't known. The linear calculation returns `nothing` if the
product needs to be computed in log space, see `_linear_mass`.
"""
total_mass(scale, μ) = _unknown(scale, μ)
_unknown(::Linear, μ) = Mass(μ)
_unknown(::Logarithmic, μ) = LogMass(μ)
total_mass(scale, d::Dist) = is_normalized_family(d.ctor) && are_valid(d) ? _one(scale) : _unknown(scale, d)
total_mass(scale, ::DiracTerm) = _one(scale)
total_mass(scale, ::ZeroMeasure) = _number(scale, 0)
total_mass(scale, m::LebesgueTerm) = m.domain isa MeasureBase.RealValues ? _number(scale, Inf) : _unknown(scale, m)
total_mass(scale, m::CountingTerm) = m.domain isa MeasureBase.IntegerValues ? _number(scale, Inf) : _unknown(scale, m)
total_mass(scale, m::Union{HalfTerm,SymPushforward}) = total_mass(scale, m.base)
total_mass(scale, m::Scale) = _times(scale, _number(scale, m.factor), total_mass(scale, m.base))
total_mass(scale, m::Weight) = is_function(m.potential) ? _unknown(scale, m) :
    _times(scale, _number(scale, m.potential), total_mass(scale, m.base))
total_mass(scale, m::LogWeight) = is_function(m.logpotential) ? _unknown(scale, m) :
    _times(scale, _exp(scale, m.logpotential), total_mass(scale, m.base))
total_mass(scale, m::Union{Product,NamedProduct}) = _total_mass(scale, m.factors)
function total_mass(scale, m::Superpose)
    total = _number(scale, 0.)
    for part in m.components
        mass = total_mass(scale, part)
        mass === nothing && return nothing
        total = _plus_mass(scale, total, mass)
    end
    return total
end
_plus_mass(::Linear, a, b) = _sum(a, b)
_plus_mass(::Logarithmic, a, b) = _is(a, -Inf) ? b : _is(b, -Inf) ? a : logaddexp(a, b)
total_mass(scale, m::Power) = _repeated(scale, total_mass(scale, m.base), m.dims)
function total_mass(scale, m::IndexedProduct)
    k = m.kernel
    dims = _product_dims(m.index_set, k)
    dims === nothing && return _unknown(scale, m)
    mass = total_mass(scale, k.body)
    if isdisjoint(k.vars, freevars(mass))
        return _repeated(scale, mass, dims)
    end
    sets = _index_sets(m)
    all(d -> d isa AbstractArray, sets) || return _unknown(scale, m)
    return _total_mass(scale, Any[_factor(m, i) for i in 1:length(first(sets))])
end
function total_mass(scale, m::Union{Joint,SymBind})
    _unary(m.kernel) || return _unknown(scale, m)
    mass = total_mass(scale, m.kernel.body)
    return isdisjoint(m.kernel.vars, freevars(mass)) ? _times(scale, mass, total_mass(scale, m.base)) : _unknown(scale, m)
end
total_mass(scale, m::Normalize) = _is_normalizable(m.measure) ? _one(scale) : _unknown(scale, m)
_total_mass(scale, factors) = foldl((a, f) -> _times(scale, a, total_mass(scale, f)), factors; init = _one(scale))

_one(::Linear) = 1
_one(::Logarithmic) = 0.0
_number(::Linear, x) = _float_weight(x)
_number(::Logarithmic, x) = x isa Real && x < 0 ? NaN : log(x)
# Defer exponentiation until all log weights have been combined.
_exp(::Linear, ℓ) = nothing
_exp(::Logarithmic, ℓ) = _float_weight(ℓ)
_element_count(dims) = foldl(*, _dims(dims); init = 1)
function _repeated(scale, mass, dims)
    isequal(mass, _one(scale)) && return mass
    n = _element_count(dims)
    # An empty product has mass one even if the log mass of a factor is infinite.
    _is(n, 0) && return _one(scale)
    mass === nothing && return nothing
    result = _repeat(scale, mass, n)
    result === nothing && return nothing
    return n isa SymTerm ? IfTerm(symeq(n, 0), _one(scale), result) : result
end
_repeat(::Linear, mass, n) = _needs_logs(mass) ? nothing : _representable_product(mass^n)
_repeat(::Logarithmic, mass, n) = n * mass
# A part of mass zero makes the whole zero, even if another part is infinite
_times(::Linear, a, b) = _is(a, 0) || _is(b, 0) ? 0 : _product(a, b)
@inline _add_logmass(a::Real, b::Real) = (s = a + b; ifelse((a == -Inf) | (b == -Inf), oftype(s, -Inf), s))
SymbolicCodegen.never_throws(::typeof(_add_logmass)) = true
function _times(::Logarithmic, a, b)
    (_is(a, -Inf) || _is(b, -Inf)) && return -Inf
    ((_is(a, Inf) && b isa SymTerm) || (_is(b, Inf) && a isa SymTerm)) && return SymCall(_add_logmass, (a, b))
    return _sum(a, b)
end
_product(a::Real, b::Real) = _representable_product(a * b)
function _product(a, b)
    _is(a, 1) && return b
    _is(b, 1) && return a
    # A single symbolic multiplication rounds only the final answer. Reusing
    # it as an intermediate factor can lose an otherwise representable mass.
    (_needs_logs(a) || _needs_logs(b)) && return nothing
    return _call(*, a, b)
end
_needs_logs(x) = x === nothing || _is(x, Inf) || x isa IfTerm || x isa SymCall && x.op in (*, ^)
_representable_product(x::SymTerm) = x
function _representable_product(x::Real)
    # A dual can have a nonzero derivative even when its value underflows.
    v = MeasureTheory._primal_val(x)
    0 < v < Inf || return nothing
    v isa AbstractFloat && v < floatmin(typeof(v)) && return nothing
    return x
end
_sum(a::Real, b::Real) = a + b
_sum(a, b) = _call(+, a, b)

# Keep ordinary products like 2^3 exact. Switch to logs for log weights,
# nested symbolic products, and intermediate overflow or underflow. A
# discarded draw can use the log mass directly, without exponentiating it.
function _apply_mass(linear, logarithmic, m)
    mass = total_mass(Linear(), m)
    mass === nothing || return linear(mass)
    ℓ = total_mass(Logarithmic(), m)
    return ℓ isa LogMass ? linear(Mass(ℓ.measure)) : logarithmic(ℓ)
end
_linear_mass(m) = _apply_mass(identity, exp, m)

# A finite log mass certifies that the mass is finite and strictly positive
# even when its exponential is outside the range of the floating point type.
# See `is_normalizable` in `assumptions.jl`.

"""
    SemanticEquivalence

What two symbolic measure terms must agree on for a rewrite to equate them:

- `EQUIV_TRACE`: same measure, same reference measure, and the same sequence of random draws
  from a seeded generator ([`GenerativeTraceObjective`](@ref)).
- `EQUIV_ROOTED_DENSITY`: same measure on the same variate space and the same implicit
  reference measure (`rootmeasure`), so `logdensityof` agrees pointwise up to floating-point
  rounding ([`SimplicityObjective`](@ref), [`DensityObjective`](@ref)).
- `EQUIV_MEASURE`: same measure as a set function (`massof`, [`Integral`](@ref), collapsed
  sampling, and [`LogDensityRel`](@ref) against an explicit fixed reference), even where
  `rootmeasure` differs ([`CollapsedSamplingObjective`](@ref)).
"""
@enum SemanticEquivalence begin
    EQUIV_TRACE
    EQUIV_ROOTED_DENSITY
    EQUIV_MEASURE
end

"""
    is_probability(μ) -> Union{Bool,Nothing}

Whether `μ` has mass 1, or `nothing` if that isn't known.
"""
is_probability(μ) = _is_one(_linear_mass(tosym(μ)))
_is_one(_) = nothing
_is_one(mass::Real) = mass == 1

###############################################################################
# Reference measures

"""
    root_measure(μ) -> Union{SymTerm,Nothing}

The product of Lebesgue and counting measures that the log-densities of `μ` refer to, or `nothing`
if it isn't known.
"""
root_measure(_) = nothing
root_measure(::ZeroMeasure) = LebesgueTerm()
root_measure(d::Dist) = family_root(d.ctor)
root_measure(m::LebesgueTerm) = m.domain isa MeasureBase.RealValues ? m : nothing
root_measure(m::CountingTerm) = m.domain isa MeasureBase.IntegerValues ? m : nothing
root_measure(m::Union{HalfTerm,Scale,Weight,LogWeight,RestrictTerm}) = root_measure(m.base)
root_measure(m::Normalize) = root_measure(m.measure)
root_measure(m::Superpose) = _common_root(m.components)
root_measure(m::IfTerm) = _common_root((m.then_branch, m.else_branch))
function _common_root(parts)
    isempty(parts) && return nothing
    r = root_measure(first(parts))
    r === nothing && return nothing
    return all(p -> root_measure(p) == r, Iterators.drop(parts, 1)) ? r : nothing
end
root_measure(m::Product) = _root(Product, m.factors)
root_measure(m::NamedProduct) = _root(fs -> NamedProduct(m.names, fs), m.factors)
# Densities of infinite products don't refer to a product of the root measures
root_measure(m::Power) = _has_finite_size(m) ? _root(((r,),) -> Power(r, m.dims), Any[m.base]) : nothing
function root_measure(m::IndexedProduct)
    k = m.kernel
    dims = _product_dims(m.index_set, k)
    dims === nothing && return nothing
    r = root_measure(k.body)
    r === nothing && return nothing
    # Each factor may live in a space of a different dimension. In that
    # case the index and the array supplying its values belong to the root.
    isdisjoint(k.vars, freevars(r)) && return Power(r, dims)
    return _canonical(IndexedProduct(m.index_set, Lambda(k.vars, r)))
end
function _root(combine, parts)
    roots = Any[root_measure(p) for p in parts]
    return nothing in roots ? nothing : combine(roots)
end

"Whether `μ` has the same null sets as `root_measure(μ)`. `false` means that this isn't known."
is_equivalent_to_root(_) = false
is_equivalent_to_root(d::Dist) = is_positive_family(d.ctor) && are_valid(d)
is_equivalent_to_root(::Union{LebesgueTerm,CountingTerm}) = true
is_equivalent_to_root(m::Scale) = m.factor isa Real && m.factor > 0 && is_equivalent_to_root(m.base)
is_equivalent_to_root(m::LogWeight) = m.logpotential isa Real && m.logpotential > -Inf && is_equivalent_to_root(m.base)
is_equivalent_to_root(m::Union{Product,NamedProduct}) = all(is_equivalent_to_root, m.factors)
is_equivalent_to_root(m::Power) = is_equivalent_to_root(m.base)
is_equivalent_to_root(m::IndexedProduct) =
    _product_dims(m.index_set, m.kernel) !== nothing && is_equivalent_to_root(m.kernel.body)

"Whether `μ` is known to be concentrated on countably many points"
is_atomic(_) = false
is_atomic(::DiracTerm) = true
is_atomic(m::Union{Dist,CountingTerm}) = root_measure(m) isa CountingTerm

"""
How two measures relate: `REL_EQUIVALENT`, `REL_DOMINATED`, `REL_SINGULAR` or `REL_UNKNOWN`. See
[`reference_relation`](@ref).
"""
@enum RefRelation begin
    REL_EQUIVALENT
    REL_DOMINATED
    REL_SINGULAR
    REL_UNKNOWN
end

"""
    reference_relation(μ, ν) -> RefRelation

- `REL_EQUIVALENT`: `μ` and `ν` have the same null sets, so each has a density with respect to the other
- `REL_DOMINATED`: `μ` has a density with respect to `ν`
- `REL_SINGULAR`: there is a set that has all of `μ` and nothing of `ν`
- `REL_UNKNOWN`: none of these is known
"""
function reference_relation(μ, ν)
    μ, ν = tosym(μ), tosym(ν)
    alphaequiv(μ, ν) && return REL_EQUIVALENT
    (_are_singular(μ, ν) || _are_singular(ν, μ)) && return REL_SINGULAR
    root = root_measure(μ)
    # A scalar, a tuple and an array can have the same list of coordinates
    # while living on different spaces.
    root !== nothing && root == root_measure(ν) || return REL_UNKNOWN
    is_equivalent_to_root(ν) || return REL_UNKNOWN
    return is_equivalent_to_root(μ) ? REL_EQUIVALENT : REL_DOMINATED
end

# The coordinates of a measure on tuples or on arrays of known size
_components(m) = Any[m]
_components(m::Product) = m.factors
_components(m::Power) = m.dims isa Integer ? fill!(Vector{Any}(undef, m.dims), m.base) : Any[m]

function _are_singular(μ, ν)
    is_atomic(μ) && root_measure(ν) isa LebesgueTerm && return true
    as, bs = _components(μ), _components(ν)
    # A curve has no area
    is_curve(μ) && length(bs) >= 2 && all(b -> root_measure(b) isa LebesgueTerm, bs) && return true
    return length(as) == length(bs) >= 2 && any(((a, b),) -> _are_singular(a, b) || _are_singular(b, a), zip(as, bs))
end

"Whether `μ` is the distribution of several functions of a single number"
is_curve(_) = false
is_curve(m::SymPushforward) = m.map isa Lambda && length(m.map.vars) == 1 && m.map.body isa TupleTerm &&
    (is_atomic(m.base) || root_measure(m.base) isa LebesgueTerm)

"""
    is_dominated_by(μ, ν) -> Union{Bool,Nothing}

Whether `μ` has a density with respect to `ν`, or `nothing` if that isn't known.
"""
function is_dominated_by(μ, ν)
    relation = reference_relation(μ, ν)
    relation === REL_UNKNOWN && return nothing
    # Every measure dominates the zero measure
    return relation !== REL_SINGULAR || (_is_nonzero(μ) ? false : nothing)
end

"""
    is_mutually_singular(μ, ν) -> Union{Bool,Nothing}

Whether there is a set that has all of `μ` and nothing of `ν`, or `nothing` if that isn't known.
"""
function is_mutually_singular(μ, ν)
    relations = reference_relation(μ, ν), reference_relation(ν, μ)
    (REL_SINGULAR in relations || _is_zero(μ) || _is_zero(ν)) && return true
    shares_null_sets((relation, m)) = relation !== REL_UNKNOWN && _is_nonzero(m)
    return any(shares_null_sets, zip(relations, (μ, ν))) ? false : nothing
end
_is_zero(μ) = _is(total_mass(Logarithmic(), tosym(μ)), -Inf)
_is_nonzero(μ) = (ℓ = total_mass(Logarithmic(), tosym(μ)); ℓ isa Real && ℓ > -Inf)
