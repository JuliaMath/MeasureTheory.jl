# From an expression to a plan: choose the summaries, compute each at the earliest possible
# stage and in as few passes as possible, and compile what is left.

###############################################################################
# Guards

"""
    is_fallback(t) -> Bool

Whether `t` needn't be fast, in `condition ? value : t`. Such a condition becomes a guard: if it is
false, a plan evaluates its definition. A downstream module adds methods for its terms.
"""
is_fallback(t) = _is(t, -Inf)

"`(term without its guards, guards)`, where the values agree if all guards are true"
function split_guards(t)
    guards = Any[]
    return (_split_guards!(guards, t), guards)
end

_split_guards!(_, t) = t
function _split_guards!(guards, t::IfTerm)
    is_fallback(t.else_branch) || return t
    _add_guard!(guards, t.cond)
    return _split_guards!(guards, t.then_branch)
end
_split_guards!(guards, t::SymCall) =
    t.op in (+, -, *) ? rebuild(a -> _split_guards!(guards, a), t) : t
function _split_guards!(guards, t::Reduction)
    t.monoid isa SumMonoid && t.map isa Lambda || return t
    inner = Any[]
    body = _split_guards!(inner, t.map.body)
    foreach(g -> _add_guard!(guards, AllTrue(t.domain, Lambda(t.map.vars, g))), inner)
    return Reduction(t.monoid, t.domain, Lambda(t.map.vars, body))
end

# One guard for each condition, so that each can be checked as early as possible
_add_guard!(guards, g) = g === true || g in guards ? guards : push!(guards, g)
function _add_guard!(guards, g::SymCall)
    g.op === (&) || return g in guards ? guards : push!(guards, g)
    foreach(a -> _add_guard!(guards, a), g.args)
    return guards
end
function _add_guard!(guards, g::Reduction)
    conditions = Any[]
    _add_guard!(conditions, g.map.body)
    for c in conditions
        i = only(g.map.vars)
        # The domain isn't empty, so a condition that doesn't depend on `i` must hold
        c = i in freevars(c) ? something(_extreme_guard(g.domain, i, c), AllTrue(i, g.domain, c)) : c
        c in guards || push!(guards, c)
    end
    return guards
end

# `xᵢ >= a` for all `i` if and only if `minimum(x) >= a`, also for NaN
_extreme_guard(_, _, _) = nothing
_extreme_guard(domain, i, c::SymCall) = length(c.args) == 2 ? _extreme_guard(c.op, domain, i, c.args...) : nothing
_extreme_guard(_, _, _, _, _) = nothing
_extreme_guard(op::Union{typeof(>=),typeof(>)}, domain, i, a, b) = _extreme(op, Minimum, Maximum, domain, i, a, b)
_extreme_guard(op::Union{typeof(<=),typeof(<)}, domain, i, a, b) = _extreme(op, Maximum, Minimum, domain, i, a, b)
function _extreme(op, left, right, domain, i, a, b)
    i in freevars(a) && i in freevars(b) && return nothing
    return i in freevars(a) ? SymCall(op, Any[left(i, domain, a), b]) : SymCall(op, Any[a, right(i, domain, b)])
end

is_nonempty(domain) = !isempty(domain)

# The domains of all loops in `t` that don't depend on another loop
function _loop_domains!(domains, t::SymTerm)
    foreach(((_, D),) -> D in domains || push!(domains, D), loops(t))
    TI.isexpr(t) && foreach(a -> _loop_domains!(domains, a), TI.arguments(t))
    return domains
end
_loop_domains!(domains, _) = domains

###############################################################################
# Total arithmetic

"Whether the result of `op` is NaN if it depends on an argument that is NaN"
propagates_nan(op) = never_throws(op)
propagates_nan(
    ::Union{typeof(sumsq_about),typeof(l2_qr_eval_ssq),typeof(l2_qr_project),typeof(l2_qr_design),
            typeof(l2_triangle),typeof(reduce_grouped)},
) = true

"""
    totalize(term)

`term` with functions that throw for some numbers replaced by [`total`](@ref) ones. Conditions
stay as they are, since they would turn NaN into a decision.
"""
totalize(t) = t
totalize(t::Union{Lambda,TupleTerm,GetIndex,Tabulate}) = rebuild(totalize, t)
totalize(t::IfTerm) = IfTerm(t.cond, totalize(t.then_branch), totalize(t.else_branch))
totalize(t::Reduction) = t.monoid isa AllTrueMonoid ? t : rebuild(totalize, t)
totalize(t::SymCall) = propagates_nan(t.op) ? SymCall(total(t.op), Any[totalize(a) for a in t.args]) : t

###############################################################################
# Common subexpressions and loop invariants

"The values computed so far in a block of code, in order, and the term that each stands for"
struct Scope
    bindings::Vector{Pair{Variable,Any}}
    names::Dict{Any,Variable}
end
Scope() = Scope(Pair{Variable,Any}[], Dict{Any,Variable}())
inner_scope(s::Scope) = Scope(Pair{Variable,Any}[], copy(s.names))

"""
    scoped_cse_and_licm(term, runs = domain -> true)

`term` with each common subexpression computed once, and computations that don't change in a
loop moved out of it if `runs(domain)`, that is, if the loop is known to run at least once.
Nothing is moved out of a conditional branch.
"""
scoped_cse_and_licm(t, runs = _ -> true) = _as_block(Scope(), alphacanonicalize(tosym(t)), runs)

function _as_block(scope::Scope, t, runs)
    result = _name!(scope, t, runs)
    return _block(scope.bindings, result)
end
function _block(bindings, result)
    isempty(bindings) && return result
    v, last_value = last(bindings)
    result === v || return LetTerm(bindings, result)
    return length(bindings) == 1 ? last_value : LetTerm(bindings[1:(end - 1)], last_value)
end

# The name of the value of `t`, after adding what is needed to compute it to `scope`
_name!(_, t, _) = t
_name!(scope, l::Lambda, runs) = Lambda(l.vars, _as_block(inner_scope(scope), l.body, runs))
function _name!(scope, t::SymTerm, runs)
    TI.isexpr(t) || return t
    return get!(scope.names, t) do
        value = _name_arguments!(scope, t, runs)
        v = variable(:v)
        push!(scope.bindings, v => value)
        v
    end
end

_name_arguments!(scope, t, runs) = rebuild(a -> _name!(scope, a, runs), t)
_name_arguments!(scope, t::IfTerm, runs) = IfTerm(
    _name!(scope, t.cond, runs), _as_block(inner_scope(scope), t.then_branch, runs),
    _as_block(inner_scope(scope), t.else_branch, runs),
)
_name_arguments!(scope, t::LetTerm, runs) =
    _name!(scope, substitute(t.body, _inlined(t)), runs)
_name_arguments!(scope, t::Reduction, runs) =
    Reduction(t.monoid, _name!(scope, t.domain, runs), _name_loop!(scope, t.map, runs(t.domain), runs))
_name_arguments!(scope, t::SymCall, runs) = t.op === l2_qr_eval_ssq ?
    rebuild(a -> _name_loop!(scope, a, true, runs), t) : rebuild(a -> _name!(scope, a, runs), t)

_name_loop!(scope, t, _, runs) = _name!(scope, t, runs)
function _name_loop!(scope, l::Lambda, runs_once::Bool, runs)
    runs_once || return _name!(scope, l, runs)
    inner = inner_scope(scope)
    result = _name!(inner, l.body, runs)
    varying = Set(l.vars)
    inside = Pair{Variable,Any}[]
    moved = Set{Variable}()
    for (v, value) in inner.bindings
        if isdisjoint(freevars(value), varying)
            push!(scope.bindings, v => value)
            push!(moved, v)
        else
            push!(inside, v => value)
            push!(varying, v)
        end
    end
    foreach(((t, v),) -> v in moved && (scope.names[t] = v), inner.names)
    return Lambda(l.vars, _block(inside, result))
end

function _inlined(t::LetTerm)
    subs = Dict{Variable,Any}()
    foreach((v, rhs) -> subs[v] = substitute(rhs, subs), t.vars, t.rhss)
    return subs
end
inline_lets(t) = rebuild(inline_lets, t)
inline_lets(t::LetTerm) = inline_lets(substitute(t.body, _inlined(t)))

###############################################################################
# Stages

"What to compute at one stage. All `flags` must turn out true for the rest to be meaningful."
struct StageBindings
    stage::Stage
    bindings::Vector{Pair{Variable,Any}}
    flags::Vector{Variable}
    names::Dict{Any,Variable}
end
StageBindings(stage::Stage) = StageBindings(stage, Pair{Variable,Any}[], Variable[], Dict{Any,Variable}())

"""
    hoist!(stage::StageBindings, senv, term)

`term` with each largest subterm that can be computed at `stage` replaced by a variable.
"""
hoist!(_, _, t, _ = Variable[]) = t
function hoist!(s::StageBindings, senv::StageEnv, t::SymTerm, bound::Vector{Variable} = Variable[])
    TI.isexpr(t) || return t
    haskey(s.names, t) && return s.names[t]
    if _is_value(t) && all(v -> !(v in bound) && stageof(senv, v) <= s.stage, ordered_freevars(t))
        return bind!(s, senv, t)
    end
    inner = t isa Lambda ? vcat(bound, t.vars) : bound
    return rebuild(a -> hoist!(s, senv, a, inner), t)
end

# A function is not worth storing: nothing has been computed
_is_value(_) = true
_is_value(::Lambda) = false
_is_value(t::TupleTerm) = all(_is_value, t.elems)

function bind!(s::StageBindings, senv, t)
    return get!(s.names, t) do
        # Each loop gets its own variable, to be merged with others over the same domain
        value = rebuild(a -> _bind_loops!(s, senv, a), t)
        v = variable(Symbol(:s, s.stage.level, :_, length(s.bindings) + 1))
        senv.stages[v] = s.stage
        push!(s.bindings, v => value)
        v
    end
end
_bind_loops!(_, _, t) = t
_bind_loops!(_, _, l::Lambda) = l
_bind_loops!(s, senv, t::SymTerm) =
    isempty(loops(t)) ? rebuild(a -> _bind_loops!(s, senv, a), t) : bind!(s, senv, t)

"""
    fuse_loops(stage::StageBindings) -> Vector{Pair{Variable,Any}}

The bindings of `stage`, with the reductions over each domain merged into a single pass. If
some of them are flags, the pass stops as soon as one is false.
"""
function fuse_loops(s::StageBindings)
    # Bindings with the same level don't depend on each other
    level = Dict{Variable,Int}()
    for (v, t) in s.bindings
        level[v] = 1 + maximum(u -> get(level, u, 0), ordered_freevars(t); init = 0)
    end
    passes = Dict{Any,Vector{Pair{Variable,Any}}}()
    key((v, t)) = _is_loop(t) ? (level[v], t.domain) : v
    foreach(b -> push!(get!(() -> Pair{Variable,Any}[], passes, key(b)), b), s.bindings)
    out = Pair{Variable,Any}[]
    for b in sort(s.bindings; by = b -> level[first(b)])
        append!(out, _fused(pop!(passes, key(b), Pair{Variable,Any}[]), s.flags))
    end
    return out
end

_is_loop(_) = false
_is_loop(t::Reduction) = t.map isa Lambda

function _fused(bindings, flags)
    length(bindings) <= 1 && return bindings
    i = variable(:i)
    domain = last(bindings[1]).domain
    body((_, t)) = substitute(t.map.body, only(t.map.vars) => i)
    guards = filter(b -> first(b) in flags, bindings)
    values = filter(b -> !(first(b) in flags), bindings)
    condition = foldl(symand, map(body, guards); init = true) |> fold_scalar_constants
    pass = variable(:pass)
    if isempty(values)
        fused, first_value = AllTrue(i, domain, condition), nothing
        return [pass => fused; [v => pass for (v, _) in guards]]
    end
    monoids = Tuple(t.monoid for (_, t) in values)
    f = Lambda(i, TupleTerm(map(body, values)))
    fused, offset = isempty(guards) ? (Reduction(ProductMonoid(monoids), domain, f), 0) :
                    (GuardedReduction(monoids, domain, Lambda(i, condition), f), 1)
    out = Pair{Variable,Any}[pass => fused]
    foreach(((v, _),) -> push!(out, v => GetIndex(pass, Any[1])), guards)
    foreach(((k, (v, _)),) -> push!(out, v => GetIndex(pass, Any[k + offset])), enumerate(values))
    return out
end

###############################################################################
# Plans

"A function that is compiled when it is first called. `body` is the term for its value."
mutable struct LazyFunction
    const arguments::Vector{Any}
    const body::Any
    compiled::Any
end
LazyFunction(arguments, body) = LazyFunction(arguments, body, nothing)
function compiled(f::LazyFunction)
    f.compiled === nothing && (f.compiled = compile_function(f.arguments, f.body))
    return f.compiled
end

"A loop that a plan runs: at which `stage`, which `kind`, and over which `domain`"
struct LoopSchedule
    stage::Stage
    kind::Symbol
    domain::Any
end

"""
    StagedPlan

What [`compile_staged`](@ref) returns: the values to compute at each stage, and the expression
that is left to evaluate. Pass it to [`StagedRunner`](@ref) to run it.

- `definition`: the expression that the plan computes, as it was given
- `model_args_bindings`, `condition_bindings`: summaries computed at `STAGE_MODEL_ARGS` and
  `STAGE_CONDITION`
- `eval_expr`: the value in terms of the summaries and the parameters
- `schedules`: the loops that run at each stage
- `optimized`: whether there is anything but the definition
"""
struct StagedPlan
    definition::Any
    senv::StageEnv
    optimized::Bool
    model_args_checks::Vector{Any}
    model_args_bindings::Vector{Pair{Variable,Any}}
    model_args_flags::Vector{Variable}
    condition_checks::Vector{Any}
    condition_bindings::Vector{Pair{Variable,Any}}
    condition_flags::Vector{Variable}
    eval_expr::Any
    schedules::Vector{LoopSchedule}
    functions::NamedTuple{(:model_args, :condition, :eval, :definition),NTuple{4,LazyFunction}}
end

Base.show(io::IO, p::StagedPlan) = print(
    io, "StagedPlan(", length(p.model_args_bindings), " summaries of model arguments, ",
    length(p.condition_bindings), " of data, ", count(s -> s.stage == STAGE_EVAL, p.schedules),
    " loops per evaluation)",
)

"""
    compile_staged(expr, senv = StageEnv(); definition = expr, workload = Workload(),
                   optimize = true, group_covariates = false) -> StagedPlan

A plan that evaluates `expr` with as much of the work as possible done before the parameters
are known. `senv` tells when each variable is known.

The result is the value of `definition` up to rounding, which must be equal to `expr` where
`expr` is finite. It is evaluated as written if the fast path gives anything but a finite
number, if a sum over data has no terms, or if `optimize = false`.

With `group_covariates = true`, data with equal covariates are evaluated together. This is
worthwhile if there are few distinct ones.
"""
function compile_staged(
    expr, senv::StageEnv = StageEnv();
    definition = expr, workload::Workload = Workload(), optimize::Bool = true, group_covariates::Bool = false,
)
    definition = tosym(definition)
    optimize || return _definition_plan(definition, senv)
    term, guards = split_guards(fold_scalar_constants(inline_lets(beta_reduce(tosym(expr)))))
    # The stages of the variables, and of the summaries as they get names
    known = StageEnv(copy(senv.stages), senv.default_stage, senv.dims)
    is_at(stage) = t -> expr_stage(t, known) <= stage
    append!(guards, SymCall(is_nonempty, Any[D]) for D in filter(is_at(STAGE_CONDITION), _loop_domains!(Any[], term)))
    core = totalize(optimize_scalar(term, senv; workload, group_covariates))

    model_args = StageBindings(STAGE_MODEL_ARGS)
    model_args_guards, guards = _partition(is_at(STAGE_MODEL_ARGS), guards)
    model_args_checks = _bind_guards!(model_args, known, model_args_guards)
    core, guards = hoist!(model_args, known, core), Any[hoist!(model_args, known, g) for g in guards]

    condition = StageBindings(STAGE_CONDITION)
    condition_guards, guards = _partition(is_at(STAGE_CONDITION), guards)
    condition_checks = _bind_guards!(condition, known, condition_guards)
    core, guards = hoist!(condition, known, core), Any[hoist!(condition, known, g) for g in guards]

    guarded = foldr((g, t) -> IfTerm(g, t, NaN), guards; init = core)
    # The domains known before evaluation have been checked not to be empty
    eval_expr = scoped_cse_and_licm(guarded, is_at(STAGE_CONDITION))
    ma_bindings, cond_bindings = fuse_loops(model_args), fuse_loops(condition)
    schedules = _schedules(
        STAGE_MODEL_ARGS => LetTerm(ma_bindings, 0), STAGE_CONDITION => LetTerm(cond_bindings, 0), STAGE_EVAL => eval_expr,
    )
    parameters = _parameters(definition, senv)
    frozen = filter(v -> !(v in parameters), ordered_freevars(eval_expr))
    functions = (
        model_args = _stage_function(ma_bindings), condition = _stage_function(cond_bindings),
        eval = LazyFunction(Any[frozen, parameters], eval_expr), definition = _definition_function(definition, senv),
    )
    return StagedPlan(
        definition, senv, true, model_args_checks, ma_bindings, model_args.flags,
        condition_checks, cond_bindings, condition.flags, eval_expr, schedules, functions,
    )
end

function _definition_plan(definition, senv)
    none, no_flags = Pair{Variable,Any}[], Variable[]
    f = _definition_function(definition, senv)
    schedules = _schedules(STAGE_EVAL => definition)
    return StagedPlan(
        definition, senv, false, Any[], none, no_flags, Any[], none, no_flags, definition, schedules,
        (model_args = f, condition = f, eval = f, definition = f),
    )
end

# Variables whose value is given at each evaluation, and those whose value is given before
_parameters(t, senv) = filter(v -> stageof(senv, v) > STAGE_CONDITION, ordered_freevars(t))
_inputs(t, senv) = filter(v -> stageof(senv, v) <= STAGE_CONDITION, ordered_freevars(t))
_definition_function(t, senv) = LazyFunction(Any[_inputs(t, senv), _parameters(t, senv)], t)

function _stage_function(bindings)
    outputs = Variable[v for (v, _) in bindings]
    values = LetTerm(outputs, Any[scoped_cse_and_licm(t) for (_, t) in bindings], TupleTerm(outputs))
    return LazyFunction(ordered_freevars(values), values)
end

_partition(f, xs) = (filter(f, xs), filter(!f, xs))

# Guards that need a loop become flags, and can share the pass that computes the summaries.
# The others are returned, to be checked before anything else is computed.
function _bind_guards!(s::StageBindings, senv, guards)
    looping, checks = _partition(_is_loop, guards)
    foreach(g -> push!(s.flags, bind!(s, senv, rebuild(a -> hoist!(s, senv, a), g))), looping)
    return checks
end

function _schedules(stages::Pair{Stage}...)
    schedules = LoopSchedule[]
    definitions = Dict{Variable,Any}()
    foreach(((stage, t),) -> _add_schedules!(schedules, stage, t, definitions), stages)
    return schedules
end
_add_schedules!(_, _, _, _) = nothing
function _add_schedules!(schedules, stage, t::LetTerm, definitions)
    for (v, rhs) in zip(t.vars, t.rhss)
        definitions[v] = rhs
        _add_schedules!(schedules, stage, rhs, definitions)
    end
    _add_schedules!(schedules, stage, t.body, definitions)
end
_add_schedules!(_, _, ::Lambda, _) = nothing
function _add_schedules!(schedules, stage, t::SymTerm, definitions)
    kind = loop_kind(t, D -> D isa Variable ? get(definitions, D, D) : D)
    kind === nothing || push!(schedules, LoopSchedule(stage, kind, _domain(t)))
    TI.isexpr(t) && foreach(a -> _add_schedules!(schedules, stage, a, definitions), TI.arguments(t))
    return nothing
end

"The kind of loop that `t` runs, or `nothing`. `resolve` looks up the term for a variable."
loop_kind(_, _) = nothing
loop_kind(::GuardedReduction, _) = :guarded_fused
loop_kind(::Tabulate, _) = :tabulate
function loop_kind(t::Reduction, resolve)
    t.monoid isa ProductMonoid && return :fused
    D = resolve(t.domain)
    return D isa SymCall && D.op === groups ? :grouped_unique : :loop
end
loop_kind(t::SymCall, _) = t.op === reduce_grouped ? :scatter_group : nothing
_domain(t::Union{Reduction,GuardedReduction}) = t.domain
_domain(t::Tabulate) = Tuple(t.domains)
_domain(t::SymCall) = t.args[3]
