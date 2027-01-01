# From the log-density of a measure to sums over data, which `SymbolicCodegen` can stage.
#
# Each expansion has the form `if conditions; formula; else log-density end`, where the last
# part is the question that was asked. The conditions check the shape and type of the point,
# and that it is in the support. So an expansion doesn't have to know what the log-density is
# elsewhere, whether `-Inf`, `NaN` or an error: the package decides.

SymbolicCodegen.is_fallback(::Union{LogDensity,LogDensityRel}) = true
SymbolicCodegen.is_logdensity(::Union{LogDensity,LogDensityRel}) = true

"""
    expand_logdensity(term)

`term` with each [`LogDensity`](@ref) and [`LogDensityRel`](@ref) written as a formula, as far as
its measures are understood. Where the result is finite, it is the value of `term` up to rounding.
"""
expand_logdensity(t) = _expand(beta_reduce(tosym(t)))
_expand(t) = rebuild(_expand, t)
_expand(q::LogDensity) = expand_logdensity(q.measure, q.point)
_expand(q::LogDensityRel) = _relative(q.target, q.base, q)

"""
    expand_logdensity(measure, point)

The expansion of `LogDensity(measure, point)`. To support a new kind of measure, add a method.
"""
expand_logdensity(m, x) = LogDensity(m, x)
function expand_logdensity(m::LetTerm, x)
    bindings, measure = SymbolicCodegen._open_let(m)
    return LetTerm(bindings, expand_logdensity(measure, x))
end

# `value` under `conditions` and those that `value` itself depends on. They are checked in
# order, so the shape of `x` has to come first.
function _guarded(conditions, value, otherwise)
    value, inner = SymbolicCodegen.split_guards(value)
    return foldr((c, t) -> IfTerm(c, t, otherwise), Any[conditions; inner]; init = value)
end
_guarded(conditions, value, m, x) = _guarded(conditions, value, LogDensity(m, x))

###############################################################################
# Single points

function expand_logdensity(d::Dist, x)
    formula = _formula(d)
    formula === nothing && return LogDensity(d, x)
    given, point, conditions, value = formula
    raw = Dict{Variable,Any}(point => x, (v => parameters(d)[k] for (k, v) in pairs(given))...)
    floating = Dict{Variable,Any}(v => wide_term(t) for (v, t) in raw)
    return _guarded(Any[substitute(c, raw) for c in conditions], substitute(value, floating), d, x)
end
function _formula(d::Dist)
    isempty(d.args) || return nothing
    given, x = map(variable, NamedTuple{keys(parameters(d))}(keys(parameters(d)))), variable(:x)
    formula = density_formula(d.ctor, given, x)
    formula === nothing && return nothing
    conditions, value = formula
    return (given, x, conditions, fold_float_arithmetic(value))
end

expand_logdensity(m::HalfTerm, x) = _is_real_valued(m.base) ?
    _guarded(_is_nonnegative(x), expand_logdensity(m.base, x) + float(MeasureTheory.logtwo), m, x) : LogDensity(m, x)
expand_logdensity(m::LebesgueTerm, x) =
    m.domain isa MeasureBase.RealValues ? _guarded(_is_finite(x), 0.0, m, x) : LogDensity(m, x)
expand_logdensity(m::CountingTerm, x) = m.domain isa MeasureBase.IntegerValues ?
    _guarded(Any[SymCall(MeasureTheory._is_int, Any[x])], 0.0, m, x) : LogDensity(m, x)

expand_logdensity(m::Scale, x) = _weighted_density(SymCall(log, Any[m.factor]), m.factor, m, x)
expand_logdensity(m::Weight, x) = _weighted_density(SymCall(log, Any[_at(m.potential, x)]), m.potential, m, x)
expand_logdensity(m::LogWeight, x) = _weighted_density(_at(m.logpotential, x), m.logpotential, m, x)
_weighted_density(ℓ, weight, m, x) = _guarded(_is_scalar(weight), _expand(ℓ) + expand_logdensity(m.base, x), m, x)
expand_logdensity(m::RestrictTerm, x) = _guarded(Any[_at(m.predicate, x)], expand_logdensity(m.base, x), m, x)

_at(weight, x) = is_function(weight) ? beta_reduce(weight(x)) : weight
# A variable is taken to be a number, on condition that it is one
_is_scalar(weight) = Any[]
_is_scalar(weight::Union{Variable,GetIndex,GetField}) = Any[SymCall(isa, Any[weight, Real])]

###############################################################################
# Tuples

function expand_logdensity(m::Product, x)
    parts = Any[expand_logdensity(f, _element(x, k)) for (k, f) in enumerate(m.factors)]
    return _guarded(_is_tuple(x, length(m.factors)), _total(parts), m, x)
end
function expand_logdensity(m::NamedProduct, x)
    parts = Any[expand_logdensity(f, _field(x, name)) for (name, f) in zip(m.names, m.factors)]
    return _guarded(_has_names(x, m.names), _total(parts), m, x)
end
expand_logdensity(m::Joint, x) = m.kernel isa Lambda ? _expand_joint(Val(m.combinator), m, x) : LogDensity(m, x)
function _expand_joint(::Val{:tuple}, m, x)
    first_point, second_point = _element(x, 1), _element(x, 2)
    second = SymbolicCodegen.reduce_binders(m.kernel(first_point))
    return _guarded(
        _is_tuple(x, 2), expand_logdensity(m.base, first_point) + expand_logdensity(second, second_point), m, x,
    )
end
# The kernel sees just the fields drawn from the base, even if it uses
# the entire argument (for instance, its length).
function _merged_points(m, x)
    part(ns) = NamedTupleTerm(ns, Any[_field(x, n) for n in ns])
    return part(_names(m.base)), part(_names(m.kernel.body))
end
function _expand_joint(::Val{:merge}, m, x)
    names = _names(m)
    names === nothing && return LogDensity(m, x)
    first_point, second_point = _merged_points(m, x)
    second = SymbolicCodegen.reduce_binders(m.kernel(first_point))
    return _guarded(
        _has_names(x, names), expand_logdensity(m.base, first_point) + expand_logdensity(second, second_point), m, x,
    )
end

_total(parts) = isempty(parts) ? 0.0 : foldl(+, parts)
_element(x, k) = GetIndex(x, Any[k])
_element(x::Union{Tuple,TupleTerm}, k) = k <= length(_elements(x)) ? _elements(x)[k] : GetIndex(x, Any[k])
_field(x, name) = GetField(x, name)
_field(x::NamedTupleTerm, name) = name in x.names ? x.vals[findfirst(==(name), x.names)] : GetField(x, name)
_elements(x::Tuple) = x
_elements(x::TupleTerm) = x.elems

_is_tuple(x, n) = Any[SymCall(is_tuple_of, Any[x, n])]
_is_tuple(x::Union{Tuple,TupleTerm}, n) = Any[length(_elements(x)) == n]
_has_names(x, names) = Any[SymCall(has_names, Any[x, names])]
_has_names(x::NamedTupleTerm, names) = Any[x.names === names]
@inline is_tuple_of(x, n) = x isa Tuple && length(x) == n
@inline has_names(x, names) = x isa NamedTuple && keys(x) === names

###############################################################################
# Arrays

function expand_logdensity(m::Power, x)
    _has_finite_size(m) || return LogDensity(m, x)
    i, dims = variable(:i), _dims(m.dims)
    domain = length(dims) == 1 ? (1:tosym(only(dims))) : eachindex(tosym(x))
    conditions = Any[SymCall(has_size, Any[x, _is_real_valued(m.base), dims...])]
    # A power can use the family's batch method if no summary is available.
    if m.base isa Dist && m.base.ctor === Cauchy
        return _guarded(conditions, LogDensity(m, x), m, x)
    end
    density = expand_logdensity(m.base, GetIndex(x, Any[i]))
    density isa LogDensity && return LogDensity(m, x)
    return _guarded(conditions, Sum(i, domain, density), m, x)
end
function expand_logdensity(m::IndexedProduct, x)
    power = _as_power(m.index_set, m.kernel)
    power === nothing || return expand_logdensity(power, x)
    indexed = _indexed_marginal(m)
    indexed === nothing && return LogDensity(m, x)
    k, sets, marginal = indexed
    conditions = Any[SymCall(has_size_of, Any[x, _is_real_valued(marginal), sets...])]
    density = expand_logdensity(marginal, GetIndex(x, Any[k]))
    return _guarded(conditions, Sum(k, _positions(first(sets)), density), m, x)
end
function _indexed_marginal(m)
    sets = _index_sets(m)
    isempty(sets) && return nothing
    # For also accepts iterators, which may have neither axes nor getindex.
    all(d -> d isa Union{AbstractArray,SymTerm} && !(d isa TupleTerm), sets) || return nothing
    # For(f, n) accepts a count or an array. Several symbolic inputs can
    # instead be dimensions of a rectangular grid, which For handles itself.
    if length(sets) == 1 && first(sets) isa Variable
        sets = (SymCall(_index_set, Any[first(sets)]),)
    elseif length(sets) > 1 && any(d -> d isa Variable, sets)
        return nothing
    end
    k = variable(:i)
    marginal = _marginal(m.kernel, sets, k)
    (marginal === nothing || any(D -> is_finite_domain(D) === false, sets)) && return nothing
    return k, sets, marginal
end
_index_set(n::Integer) = Base.OneTo(n)
_index_set(d) = d
_marginal(_, _, _) = nothing
_marginal(f::Lambda, sets, k) = length(f.vars) == length(sets) ? beta_reduce(Apply(f, Any[_index(D, k) for D in sets])) : nothing

# The points are indexed by position. For a set such as `1:n` that is the index itself.
_positions(D) = _counts_from_one(D) ? D : SymCall(eachindex, Any[D])
_index(D, k) = _counts_from_one(D) ? k : GetIndex(D, Any[k])
_counts_from_one(D) = D isa AbstractUnitRange && first(D) == 1
_counts_from_one(D::SymCall) = D.op isa Colon && length(D.args) == 2 && D.args[1] === 1

function expand_logdensity(m::Scan, x)
    is_finite_domain(m.index_set) === false && return LogDensity(m, x)
    k, D = variable(:k), m.index_set
    step = _step(m.kernel, GetIndex(D, Any[k]), GetIndex(x, Any[k]))
    step === nothing && return LogDensity(m, x)
    real = _is_real_valued(m.init) && _is_real_valued(step)
    conditions = Any[SymCall(has_size, Any[x, real, length(tosym(D)) + 1])]
    start = expand_logdensity(m.init, GetIndex(x, Any[1]))
    steps = Sum(k, SymCall(eachindex, Any[D]), expand_logdensity(step, GetIndex(x, Any[k + 1])))
    return _guarded(conditions, start + steps, m, x)
end
_step(_, _, _) = nothing
function _step(f::Lambda, t, previous)
    # Use the same calling convention as the materialized chain. A homogeneous
    # transition never reads the index set, even when the kernel names a time.
    step = _transition(f)
    return SymbolicCodegen.reduce_binders(length(step.vars) == 1 ? step(previous) : step(t, previous))
end

"""
    has_size(x, is_real::Bool, dims...)

Whether `x` is an array with indices `1:n` for each `n ∈ dims`, and, if `is_real`, whether its
elements are real numbers.
"""
@inline has_size(_, _, _...) = false
@inline has_size(x::AbstractArray, is_real, dims...) =
    axes(x) == map(Base.OneTo, dims) && (!is_real || _all_real(x))
_all_real(::AbstractArray{<:Real}) = true
_all_real(x::AbstractArray) = all(e -> e isa Real, x)

"Whether `x` has the size of each of the index sets. See [`has_size`](@ref)."
@inline has_size_of(x, is_real, sets...) =
    all(D -> D isa AbstractArray && axes(D) == map(Base.OneTo, size(D)) && size(D) == size(first(sets)), sets) &&
    has_size(x, is_real, size(first(sets))...)

# Real-valued measures don't accept an array in another shape, or elements of another type,
# whatever their parameters are. For others, only the log-density itself can tell.
SymbolicCodegen.data_error(::typeof(has_size_of), x, is_real, sets...) =
    all(d -> d isa AbstractArray, sets) ? SymbolicCodegen.data_error(has_size, x, is_real) : nothing
SymbolicCodegen.data_error(::typeof(has_size), x, is_real, _...) = is_real ?
    ArgumentError("The size of the data, or the type of its elements, doesn't match the measure: got $(_describe(x))") :
    nothing
_describe(x) = "a $(typeof(x))"
_describe(x::AbstractArray) = "a $(typeof(x)) of size $(size(x))"

"Whether a measure is known to be on the real numbers"
_is_real_valued(_) = false
_is_real_valued(d::Dist) = _formula(d) !== nothing
_is_real_valued(m::Union{LebesgueTerm,CountingTerm}) = m.domain isa Union{MeasureBase.RealValues,MeasureBase.IntegerValues}
_is_real_valued(m::Union{HalfTerm,Scale,Weight,LogWeight,RestrictTerm}) = _is_real_valued(m.base)

###############################################################################
# Relative densities

# Composite measures can also delegate to a stable relative-density method.
# Keep them intact instead of subtracting two nearly equal log-densities.
_relative(μ, ν, q::LogDensityRel) = q
function _relative(μ::Dist, ν::Dist, q::LogDensityRel)
    # Normal uses a factored difference of squares to retain the tail ratio.
    μ.ctor === Normal && ν.ctor === Normal && return q
    root = root_measure(μ)
    root !== nothing && root == root_measure(ν) || return q
    return _guarded(Any[], expand_logdensity(μ, q.point) - expand_logdensity(ν, q.point), q)
end

###############################################################################

# A bind returns only the second draw. Its density needs an integral over
# the first draw, so the joint's density is not a fallback. Resolve such
# marginals for both paths, without reparametrizing ordinary distributions.
_needs_elimination(t) = t isa SymTerm && TI.isexpr(t) && any(_needs_elimination, TI.arguments(t))
_needs_elimination(::Union{SymBind,Marginal,Conditioned,Disintegrate,Superpose}) = true

# Make subqueries visible to the same saturation that solves a marginal.
# A raw bind cannot serve as the fallback density for an entire product,
# so keep explicit shape checks in the resolved definition.
_nested_score(_, _) = nothing
function _nested_score(m::LetTerm, x)
    _needs_elimination(m.body) || return nothing
    bindings, measure = SymbolicCodegen._open_let(m)
    return _canonical(LetTerm(bindings, LogDensity(measure, x)))
end
function _nested_score(m::Union{Scale,Weight,LogWeight}, x)
    _needs_elimination(m.base) || return nothing
    ℓ = m isa Scale ? SymCall(log, (m.factor,)) :
        m isa Weight ? SymCall(log, (_at(m.potential, x),)) : _at(m.logpotential, x)
    return ℓ + LogDensity(m.base, x)
end
function _nested_score(m::RestrictTerm, x)
    _needs_elimination(m.base) || return nothing
    return IfTerm(_at(m.predicate, x), LogDensity(m.base, x), -Inf)
end
function _nested_score(m::IfTerm, x)
    _needs_elimination(m) || return nothing
    return IfTerm(m.cond, LogDensity(m.then_branch, x), LogDensity(m.else_branch, x))
end

function _nested_score(m::Union{Product,NamedProduct}, x)
    _needs_elimination(m) || return nothing
    if m isa Product
        point = SymCall(_check_tuple, (x, length(m.factors)))
        return _total([LogDensity(f, _element(point, i)) for (i, f) in enumerate(m.factors)])
    end
    point = SymCall(_check_record, (x, m.names))
    return _total([LogDensity(f, _field(point, name)) for (name, f) in zip(m.names, m.factors)])
end

function _nested_score(m::Power, x)
    _has_finite_size(m) && _needs_elimination(m.base) || return nothing
    i = variable(:i)
    domain = SymCall(_checked_indices, (x, _dims(m.dims)...))
    return _canonical(Sum(i, domain, LogDensity(m.base, GetIndex(x, [i]))))
end
function _nested_score(m::Joint, x)
    _unary(m.kernel) && _needs_elimination(m) || return nothing
    if m.combinator === :tuple
        point = SymCall(_check_tuple, (x, 2))
        a, b = _element(point, 1), _element(point, 2)
    elseif m.combinator === :merge && _names(m) !== nothing
        a, b = _merged_points(m, SymCall(_check_record, (x, _names(m))))
    else
        return nothing
    end
    second = SymbolicCodegen.reduce_binders(m.kernel(a))
    return _canonical(LogDensity(m.base, a) + LogDensity(second, b))
end
function _nested_score(m::IndexedProduct, x)
    _needs_elimination(m) || return nothing
    indexed = _indexed_marginal(m)
    indexed === nothing && return nothing
    i, sets, marginal = indexed
    domain = SymCall(_checked_positions, (x, sets...))
    return _canonical(Sum(i, domain, LogDensity(marginal, GetIndex(x, [i]))))
end
function _nested_score(m::Scan, x)
    _needs_elimination(m) && is_finite_domain(m.index_set) !== false || return nothing
    i, D = variable(:i), m.index_set
    point = SymCall(_check_path, (x, D))
    step = _step(m.kernel, GetIndex(D, [i]), GetIndex(point, [i]))
    step === nothing && return nothing
    start = LogDensity(m.init, GetIndex(point, [1]))
    steps = Sum(i, SymCall(eachindex, (D,)), LogDensity(step, GetIndex(point, [i + 1])))
    return _canonical(start + steps)
end

function _check_tuple(x, n)
    is_tuple_of(x, n) || throw(DimensionMismatch("Expected a tuple of length $n"))
    return x
end
function _check_record(x, names)
    has_names(x, names) || throw(DimensionMismatch("Expected a named tuple with fields $names"))
    return x
end
function _checked_indices(x, dims...)
    has_size(x, false, dims...) || throw(DimensionMismatch("Expected an array of size $dims"))
    return eachindex(x)
end
function _checked_positions(x, sets...)
    has_size_of(x, false, sets...) || throw(DimensionMismatch("Expected an array matching the index sets"))
    return eachindex(first(sets))
end
function _check_path(x, D)
    has_size(x, false, length(D) + 1) || throw(DimensionMismatch("Expected one initial point and one per transition"))
    return x
end

const DENSITY_THEORIES = (:bind, :conjugacy, :pushforward_product, :mass_marginal, :indexed_product, :cone_weight, :mixture)
function _density_definition(m, x, diagnostics)
    q = LogDensity(m, x)
    _needs_elimination(m) || return q
    return optimize(q; theories = DENSITY_THEORIES, objective = DensityObjective(), diagnostics)
end

"""
    compile_measure_logdensity(measure, point, senv::StageEnv = StageEnv();
                               workload = Workload(), optimize = true, group_covariates = false) -> StagedPlan

A plan for `logdensityof(measure, point)`, where the measure and the point contain variables, and
`senv` tells when their values are known. See [`compile_staged`](@ref) for the keywords.

The result is the same up to rounding: `-Inf` outside the support, and an error for a point of
the wrong shape or type. The error comes from [`bind_stages!`](@ref) already, if it doesn't depend
on parameters.

For a marginal with a known closed form, both the definition and the optimized code
use that density. This includes the definition used when `optimize = false`.
"""
function compile_measure_logdensity(
    measure, point, senv::StageEnv = StageEnv();
    workload::Workload = Workload(), optimize::Bool = true, group_covariates::Bool = false,
)
    diagnostics = SymbolicCodegen.PlanDiagnostics(workload)
    definition = _density_definition(tosym(measure), point, diagnostics)
    return compile_staged(expand_logdensity(definition), senv; definition, workload, optimize, group_covariates, diagnostics)
end
