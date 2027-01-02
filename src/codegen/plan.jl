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
# There is a group if the domain that was grouped isn't empty, which is checked by itself
_is_groups(D) = D isa SymCall && D.op === groups
_is_subset(D) = D isa SymCall && D.op === selected_rows

"`t` with each domain that `is_known`, and so has been checked, as a `NonEmpty` one"
_mark_nonempty(t, is_known) = rebuild(a -> _mark_nonempty(a, is_known), t)
function _mark_nonempty(t::Reduction, is_known)
    domain = is_known(t.domain) ? SymCall(NonEmpty, Any[t.domain]) : t.domain
    return Reduction(t.monoid, domain, _mark_nonempty(t.map, is_known))
end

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
            typeof(l2_triangle),typeof(reduce_grouped),typeof(grouped_triangles)},
) = true

"""
    totalize(term)

`term` with functions that throw for some numbers replaced by [`total`](@ref) ones. Conditions
stay as they are, since they would turn NaN into a decision.
"""
totalize(t) = t
# A projection can hide a NaN at any other position of the original table or
# tuple. Leave its arguments strict so a domain error there remains visible.
totalize(t::Union{Lambda,TupleTerm,Tabulate}) = rebuild(totalize, t)
totalize(t::IfTerm) = IfTerm(t.cond, totalize(t.then_branch), totalize(t.else_branch))
totalize(t::Reduction) = t.monoid isa AllTrueMonoid ? t : rebuild(totalize, t)
totalize(t::SymCall) = propagates_nan(t.op) ? SymCall(total(t.op), Any[totalize(a) for a in t.args]) : t

###############################################################################
# Common subexpressions and loop invariants

"""
    is_value(term)

Whether it makes sense to compute `term` and store the result. It doesn't for a function, since
nothing has been computed, or for a part of a term that has no value of its own.
"""
is_value(_) = true
is_value(::Lambda) = false
is_value(t::TupleTerm) = all(is_value, t.elems)

"The values computed so far in a block of code, in order, and the term that each stands for"
struct Scope
    bindings::Vector{Pair{Variable,Any}}
    names::Dict{Any,Variable}
end
Scope() = Scope(Pair{Variable,Any}[], Dict{Any,Variable}())
inner_scope(s::Scope) = Scope(Pair{Variable,Any}[], copy(s.names))

"""
    scoped_cse_and_licm(term)

`term` with each common subexpression computed once, and computations that don't change in a
loop moved out of it if the domain is `NonEmpty`. Nothing is moved out of a conditional
branch.
"""
scoped_cse_and_licm(t) = _as_block(Scope(), alphacanonicalize(tosym(t)))
_runs(domain) = domain isa SymCall && domain.op === NonEmpty

function _as_block(scope::Scope, t)
    result = _name!(scope, t)
    return _block(scope.bindings, result)
end
function _block(bindings, result)
    isempty(bindings) && return result
    v, last_value = last(bindings)
    result === v || return LetTerm(bindings, result)
    return length(bindings) == 1 ? last_value : LetTerm(bindings[1:(end - 1)], last_value)
end

# The name of the value of `t`, after adding what is needed to compute it to `scope`
_name!(_, t) = t
_name!(scope, l::Lambda) = Lambda(l.vars, _as_block(inner_scope(scope), l.body))
function _name!(scope, t::LetTerm)
    # Substitute names, never their definitions. Expanding the definitions of
    # shared arguments here would undo the e-graph's work before CSE can run.
    names = Dict{Variable,Any}()
    for (v, rhs) in zip(t.vars, t.rhss)
        names[v] = _name!(scope, substitute(rhs, names))
    end
    return _name!(scope, substitute(t.body, names))
end
function _name!(scope, t::SymTerm)
    TI.isexpr(t) || return t
    is_value(t) || return rebuild(a -> _name!(scope, a), t)
    return get!(scope.names, t) do
        value = _name_arguments!(scope, t)
        v = variable(:v)
        push!(scope.bindings, v => value)
        v
    end
end

_name_arguments!(scope, t) = rebuild(a -> _name!(scope, a), t)
function _name_arguments!(scope, t::IfTerm)
    cond = _name!(scope, t.cond)
    # What both branches need isn't conditional
    foreach(s -> _name!(scope, s), _always_used(t.then_branch) ∩ _always_used(t.else_branch))
    branch(b) = _as_block(inner_scope(scope), b)
    return IfTerm(cond, branch(t.then_branch), branch(t.else_branch))
end

# The subterms that are computed whenever `t` is
_always_used(t) = _always_used!(Any[], t)
_always_used!(out, _) = out
_always_used!(out, ::Lambda) = out
function _always_used!(out, t::SymTerm)
    TI.isexpr(t) || return out
    push!(out, t)
    foreach(a -> _always_used!(out, a), _unconditional(t))
    return out
end
_unconditional(t) = TI.arguments(t)
_unconditional(t::IfTerm) = Any[t.cond]
_unconditional(t::LetTerm) = () # references to local names must stay inside the let

_name_arguments!(scope, t::Reduction) =
    Reduction(t.monoid, _name!(scope, t.domain), _name_loop!(scope, t.map, _runs(t.domain)))
_name_arguments!(scope, t::SymCall) = t.op === l2_qr_eval_ssq ?
    rebuild(a -> _name_loop!(scope, a, true), t) : rebuild(a -> _name!(scope, a), t)

_name_loop!(scope, t, _) = _name!(scope, t)
function _name_loop!(scope, l::Lambda, runs_once::Bool)
    runs_once || return _name!(scope, l)
    inner = inner_scope(scope)
    result = _name!(inner, l.body)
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

###############################################################################
# Stages

"The values that `hoist!` finds to compute at a stage. All `flags` must turn out true for the rest to be meaningful."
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
    if is_value(t) && all(v -> !(v in bound) && stageof(senv, v) <= s.stage, ordered_freevars(t))
        return bind!(s, senv, t)
    end
    inner = t isa Lambda ? vcat(bound, t.vars) : bound
    return rebuild(a -> hoist!(s, senv, a, inner), t)
end

function hoist!(s::StageBindings, senv::StageEnv, t::LetTerm, bound::Vector{Variable} = Variable[])
    # Schedule definitions in scope order. A prepared value gets a stage name,
    # so later loops that use it can run at the same stage, in a later pass.
    # Keep the other bindings local, even when a sibling loop is ready.
    names = Dict{Variable,Variable}()
    local_bindings = Pair{Variable,Any}[]
    for (v, rhs) in zip(t.vars, t.rhss)
        value = hoist!(s, senv, substitute(rhs, names), bound)
        if value isa Variable && !(value in bound) && stageof(senv, value) <= s.stage
            names[v] = value
        else
            delete!(names, v)
            push!(local_bindings, v => value)
            bound = vcat(bound, v)
        end
    end
    body = hoist!(s, senv, substitute(t.body, names), bound)
    return isempty(local_bindings) ? body : LetTerm(local_bindings, body)
end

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
_bind_loops!(s, senv, t::LetTerm) = hoist!(s, senv, t)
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
    @atomic compiled::Any
end
LazyFunction(arguments, body) = LazyFunction(arguments, body, nothing)
function compiled(f::LazyFunction)
    g = @atomic f.compiled
    # If two tasks do this at the same time, they get functions that do the same
    return g === nothing ? (@atomic f.compiled = compile_function(f.arguments, f.body)) : g
end

"""
    StagePlan

What to do at one stage, before the parameters are known.

- `checks`: conditions that must hold for the rest to make sense
- `bindings`: the values to compute, each with its variable
- `flags`: those of the variables that are conditions, too. They need a loop over the data, so they
  are computed in the same pass as the other values.
- `compute`: the function that computes all values
"""
struct StagePlan
    stage::Stage
    checks::Vector{Any}
    bindings::Vector{Pair{Variable,Any}}
    flags::Vector{Variable}
    compute::LazyFunction
end

"A loop that a plan runs, with the loops nested in its body."
struct LoopSchedule
    stage::Stage
    kind::Symbol
    domain::Any
    nested::Vector{LoopSchedule}
end
LoopSchedule(stage, kind, domain) = LoopSchedule(stage, kind, domain, LoopSchedule[])

"""
    StagedPlan

What [`compile_staged`](@ref) returns: the values to compute at each stage, and the expression
that is left to evaluate. Pass it to [`StagedRunner`](@ref) to run it. It doesn't change when it is
used, so any number of runners can share it.

- `definition`: the expression that the plan computes, as it was given
- `preparation`: a [`StagePlan`](@ref) for each stage before the evaluation, in order. There is none
  if the plan isn't optimized.
- `eval_expr`: the value in terms of what the preparation computes, and of the parameters
- `schedules` gives the outer passes at each stage. Each pass lists its inner loops in `nested`.
- `evaluate`, `define`: the functions for `eval_expr` and for `definition`
- `diagnostics` records the saturation and extraction decisions used by [`explain`](@ref).
"""
struct StagedPlan
    definition::Any
    senv::StageEnv
    preparation::Vector{StagePlan}
    eval_expr::Any
    schedules::Vector{LoopSchedule}
    evaluate::LazyFunction
    define::LazyFunction
    diagnostics::PlanDiagnostics
end

"Whether the plan computes anything before the parameters are known"
is_optimized(p::StagedPlan) = !isempty(p.preparation)

"The values that a plan computes before the parameters are known, each with its variable"
prepared_bindings(p::StagedPlan) = Pair{Variable,Any}[b for s in p.preparation for b in s.bindings]

"""
    parameter_names(plan::StagedPlan) -> Tuple{Vararg{Symbol}}

The names of the parameters that the value depends on, in the order in which the plan takes
them. Passing the parameters to a [`BoundStagedCallable`](@ref) in this order avoids
reordering them.
"""
parameter_names(p::StagedPlan) = Tuple(Symbol[var_name(v) for v in p.define.arguments[2]])

function Base.show(io::IO, p::StagedPlan)
    is_optimized(p) || return print(io, "StagedPlan(not optimized)")
    n = count(s -> s.stage == STAGE_EVAL, p.schedules)
    print(io, "StagedPlan(", n == 0 ? "no loops" : n == 1 ? "1 loop" : "$n loops", " per evaluation")
    _has_fallback(p.eval_expr) && print(io, ", and parts that are not understood")
    print(io, ")")
end
_has_fallback(_) = false
_has_fallback(t::SymTerm) = is_fallback(t) || TI.isexpr(t) && any(_has_fallback, TI.arguments(t))

"The stages whose values are known before the evaluation"
const PREPARATION_STAGES = (STAGE_MODEL_ARGS, STAGE_CONDITION)

"""
    compile_staged(expr, senv = StageEnv(); definition = expr, workload = Workload(),
                   optimize = true, group_covariates = false) -> StagedPlan

A plan that evaluates `expr` with as much of the work as possible done before the parameters
are known. `senv` tells when each variable is known.

The result is the value of `definition` up to rounding, which must be equal to `expr` where
`expr` is finite. Results can include tuples, arrays and moment summaries. The definition is
evaluated as written if any result or derivative is nonfinite, a sum over data has no terms,
or `optimize = false`. The same applies if a least-squares summary loses too many digits to
cancellation or would require differentiating a QR factorization.

With `group_covariates = true`, data with equal covariates are evaluated together. This is
worthwhile if there are few distinct ones.
"""
function compile_staged(
    expr, senv::StageEnv = StageEnv();
    definition = expr, workload::Workload = Workload(), optimize::Bool = true, group_covariates::Bool = false,
    diagnostics::PlanDiagnostics = PlanDiagnostics(workload),
)
    definition = tosym(definition)
    define = LazyFunction(Any[_inputs(definition, senv), _parameters(definition, senv)], definition)
    optimize ||
        return StagedPlan(definition, senv, StagePlan[], definition, _schedules(STAGE_EVAL => definition), define, define, diagnostics)
    term, guards = split_guards(scalar_broadcasts(fold_scalar_constants(_capture_literals(tosym(expr)))))
    # The default stage applies to inputs. A loop index is only known inside
    # its loop, even when all unlisted inputs are known before evaluation.
    stages = Dict(v => stageof(senv, v) for v in freevars(definition))
    known = StageEnv(stages, STAGE_EVAL, senv.dims)
    is_known(stage) = t -> expr_stage(t, known) <= stage
    prepared = is_known(last(PREPARATION_STAGES))
    core = totalize(optimize_scalar(term, known; workload, group_covariates, diagnostics))
    domains = _loop_domains!(_loop_domains!(Any[], term), core)
    # Either part of a partition may be empty even when its parent is not.
    # A branch tests this itself. Track its domain through stage bindings
    # so a prepared reduction can still use its neutral element.
    subsets = Set{Variable}()
    checked(stage) = D -> !_is_subset(D) && !(D in subsets) && is_known(stage)(D)
    append!(guards, SymCall(is_nonempty, [D]) for D in domains if prepared(D) && !_is_groups(D) && !_is_subset(D))

    preparation = StagePlan[]
    for stage in PREPARATION_STAGES
        s = StageBindings(stage)
        now, later = _partition(is_known(stage), guards)
        checks = _bind_guards!(s, known, now)
        core, guards = hoist!(s, known, core), Any[hoist!(s, known, g) for g in later]
        bindings = fuse_loops(s)
        union!(subsets, (v for (v, t) in bindings if _is_subset(t)))
        push!(preparation, StagePlan(stage, checks, bindings, s.flags, _stage_function(bindings, checked(stage))))
    end

    guarded = foldr((g, t) -> IfTerm(g, t, NaN), guards; init = core)
    eval_expr = scoped_cse_and_licm(_mark_nonempty(guarded, checked(last(PREPARATION_STAGES))))
    parameters = _parameters(definition, senv)
    frozen = filter(v -> !(v in parameters), ordered_freevars(eval_expr))
    schedules = _schedules((s.stage => LetTerm(s.bindings, 0) for s in preparation)..., STAGE_EVAL => eval_expr)
    evaluate = LazyFunction(Any[frozen, parameters], eval_expr)
    _check_variables(definition, preparation, eval_expr)
    return StagedPlan(definition, senv, preparation, eval_expr, schedules, evaluate, define, diagnostics)
end

# Everything that a plan computes must follow from the variables of the definition. A rewrite that
# loses track of a loop would leave its variable free.
function _check_variables(definition, preparation, eval_expr)
    known = freevars(definition)
    check(t) = foreach(setdiff(freevars(t), known)) do v
        throw(ArgumentError("The plan depends on `$v`, which isn't a variable of the definition. If you didn't write both, \
                             this is a mistake in the rewrites: please report it, and use `optimize = false` for this model"))
    end
    for s in preparation
        foreach(check, s.compute.arguments)
        union!(known, first.(s.bindings))
    end
    return check(eval_expr)
end

# Variables whose value is given at each evaluation, and those whose value is given before
is_parameter(senv::StageEnv, v::Variable) = stageof(senv, v) > last(PREPARATION_STAGES)
_parameters(t, senv) = filter(v -> is_parameter(senv, v), ordered_freevars(t))
_inputs(t, senv) = filter(v -> !is_parameter(senv, v), ordered_freevars(t))

function _stage_function(bindings, is_known)
    outputs = Variable[v for (v, _) in bindings]
    # Two outputs can project different fields of the same expensive summary.
    # Give them a common scope so the data are traversed just once.
    rhss = [_mark_nonempty(t, is_known) for (_, t) in bindings]
    values = scoped_cse_and_licm(LetTerm(outputs, rhss, TupleTerm(outputs)))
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
    kind = loop_kind(t, D -> _resolve(definitions, D))
    loop = kind === nothing ? nothing : LoopSchedule(stage, kind, _domain(t))
    loop === nothing || push!(schedules, loop)
    TI.isexpr(t) || return nothing
    for a in TI.arguments(t)
        if loop !== nothing && a isa Lambda
            # Inner reductions run per item. A standalone lambda is a
            # value and does not itself schedule its body.
            local_defs = copy(definitions)
            foreach(v -> delete!(local_defs, v), a.vars)
            _add_schedules!(loop.nested, stage, a.body, local_defs)
        else
            _add_schedules!(schedules, stage, a, definitions)
        end
    end
    return nothing
end

_resolve(_, D) = D
_resolve(definitions, v::Variable) = haskey(definitions, v) ? _resolve(definitions, definitions[v]) : v
_resolve(definitions, D::SymCall) = _runs(D) ? _resolve(definitions, only(D.args)) : D

"The kind of loop that `t` runs, or `nothing`. `resolve` looks up the term for a variable."
loop_kind(_, _) = nothing
loop_kind(::GuardedReduction, _) = :guarded_fused
loop_kind(::Tabulate, _) = :tabulate
function loop_kind(t::Reduction, resolve)
    t.monoid isa ProductMonoid && return :fused
    t.monoid isa LogSumExpMonoid && return :logsumexp
    D = resolve(t.domain)
    return D isa SymCall && D.op === groups ? :grouped_unique : :loop
end
function loop_kind(t::SymCall, _)
    t.op === reduce_grouped && return :scatter_group
    t.op === grouped_triangles && return :grouped_qr
    t.op === partition_rows && return :partition
    return nothing
end
_domain(t::Union{Reduction,GuardedReduction}) = t.domain
_domain(t::Tabulate) = Tuple(t.domains)
_domain(t::SymCall) = t.op === partition_rows ? t.args[1] : t.op === grouped_triangles ? t.args[2] : t.args[3]
