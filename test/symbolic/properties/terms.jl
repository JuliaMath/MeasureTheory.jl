# Laws of terms, on random expressions. They are made to be hard to rewrite: binders that shadow
# each other, domains that are empty, repeat an element, or cover part of an array, and branches
# that protect code which would throw.

using LogExpFunctions: xlogy, xlog1py

const N, M = variable(:n), variable(:m)
const X, Y = variable(:x), variable(:y)
const A, B, T = variable(:a), variable(:b), variable(:t)
const STAGES = StageEnv(model_args = [N, M, X], conditioned = [Y], eval_vars = [A, B, T])
const LOOP_VARIABLES = (variable(:i), variable(:j))     # few, so that they are bound again

"A random scalar expression, with subexpressions up to `depth`, in which the variables `bound` are indices"
struct Scalars <: Data.Possibility{Any}
    depth::Int
    bound::Tuple{Vararg{Variable}}
end
Scalars(depth) = Scalars(depth, ())

function Data.produce!(tc::Supposition.TestCase, s::Scalars)
    s.depth == 0 && return leaf(tc, s.bound)
    sub() = Data.produce!(tc, Scalars(s.depth - 1, s.bound))
    kind = draw(tc, (:leaf, :+, :+, :-, :*, :*, :square, :ratio, :log, :log1p, :branch, :loop, :loop))
    kind === :leaf && return leaf(tc, s.bound)
    kind === :+ && return sub() + sub()
    kind === :- && return sub() - sub()
    kind === :* && return sub() * sub()
    kind === :square && return sub()^2
    kind === :ratio && return sub() / (1 + sub()^2)
    # Rounding can't make the argument zero here
    kind === :log && return SymCall(log, Any[leaf(tc, s.bound) * leaf(tc, s.bound)])
    kind === :log1p && return log1p(sub()^2)
    kind === :branch && return IfTerm(symgt(leaf(tc, s.bound), leaf(tc, s.bound)), sub(), sub())
    return loop(tc, s)
end

# Values and constants are multiples of 1/2, so that sums and products of them are exact
const LITERALS = (0, 1, 2, -1, 0.5, -2.0)
function leaf(tc, bound)
    isempty(bound) && return draw(tc, (A, B, A, B, LITERALS...))
    i = draw(tc, bound)
    return draw(tc, (X[i], Y[i], T[i], X[i], Y[i], A, B, i, draw(tc, LITERALS)))
end

const DOMAINS = (1:N, 1:N, 1:N, 1:M, 2:N, eachindex(X), 1:3, 1:0, [1, 1, 2])
const REDUCTIONS = (Sum, Sum, Sum, Sum, Maximum, LogSumExp)
function loop(tc, s)
    i = draw(tc, LOOP_VARIABLES)
    body = Data.produce!(tc, Scalars(s.depth - 1, Tuple(union(s.bound, (i,)))))
    return draw(tc, REDUCTIONS)(i, draw(tc, DOMAINS), body)
end

const scalars = Scalars(3)
const with_loops = map((a, b, c) -> a + b * Sum(LOOP_VARIABLES[1], 1:N, c), Scalars(1), Scalars(2), Scalars(2, LOOP_VARIABLES[1:1]))
const with_bindings = map(Scalars(1), Scalars(1), Scalars(1)) do arg, rhs, body
    # An input from a previously opened function can have a canonical name.
    # The let reuses both parameters, one at a time.
    input = only(alphacanonicalize(Lambda(A, A)).vars)
    input + Lambda((A, B), LetTerm([B => rhs, A => body], A + B))(arg, rhs)
end

# `m <= n`, and arrays of length `n` or a bit longer
const halves = Data.SampledFrom((0.0, 0.5, 1.0, 1.5, -0.5, -1.0, 2.0, 3.0))
const environments = Data.bind(Data.Integers(0, 4)) do n
    map(Data.Integers(0, n), vectors(halves, n + 1), vectors(halves, n + 1), vectors(halves, n + 1), halves, halves) do m, x, y, t, a, b
        Dict{Variable,Any}(N => n, M => m, X => x, Y => y, T => t, A => a, B => b)
    end
end
same_value(e, f, env; kwargs...) = agree(outcome(() -> eval_scalar(e, env)), outcome(() -> eval_scalar(f, env)); kwargs...)

# A reordered loop can reach an invalid index before an invalid logarithm.
# Keep the exception type check for every other pair of outcomes.
function same_plan_value(a, b)
    return agree(a, b) || (a === BoundsError && b === DomainError) || (a === DomainError && b === BoundsError)
end

@testset "Terms" begin
    for (op, g, boundary) in ((xlogy, log, 0.0), (xlog1py, log1p, -1.0))
        i = first(LOOP_VARIABLES)
        expr = Sum(i, 1:3, op(A * X[i] * g(Y[i]), B))
        plan = compile_staged(expr, STAGES)
        check("separating $op preserves an ordinary product at the boundary", vectors(halves, 3), vectors(halves, 3), halves, halves) do x, y, a, b
            env = Dict{Variable,Any}(X => x, Y => abs.(y) .+ boundary, A => a, B => 1.5 + abs(b))
            agree(interpret(plan, env), eval_scalar(expr, env))
        end
    end

    check("a plan has the value of its definition", scalars | with_loops, environments; examples = 4 * EXAMPLES) do e, env
        all((false, true)) do group_covariates
            plan = compile_staged(e, STAGES; group_covariates)
            same_plan_value(outcome(() -> interpret(plan, env)), outcome(() -> eval_scalar(e, env)))
        end
    end
    check("so it has for a workload that stores factorizations", with_loops, environments) do e, env
        plan = compile_staged(e, STAGES; workload = Workload(expected_evaluations = 1000, prefer_qr = true))
        same_plan_value(outcome(() -> interpret(plan, env)), outcome(() -> eval_scalar(e, env)))
    end
    check("compiled code does what the interpreter does", scalars | with_loops, environments; examples = FEW) do e, env
        staged = outcome(() -> StagedRunner(compile_staged(e, STAGES))(env))
        same_plan_value(staged, outcome(() -> eval_scalar(e, env)))
    end
    check("terms chosen for a stage can be computed at that stage", scalars | with_bindings; examples = EXAMPLES) do e
        t = SC.fold_scalar_constants(e)
        t isa SC.SymTerm || return true
        g = SC.term_graph(t)
        budget = SC.SaturationParams(timeout = 4, eclasslimit = 500, enodelimit = 2000, timer = false)
        SC._saturate!(nothing, :scalar, g, SC.assemble_codegen_theory(STAGES), budget)
        ana = SC.analyze_egraph_stages(g, STAGES)
        function valid(c)
            deps = freevars(c.term)
            stage = maximum(v -> SC.stageof(STAGES, v), setdiff(deps, c.open); init = STAGE_COMPILE)
            stage <= c.stage && Set(c.open) == intersect(deps, ana.binders)
        end
        inputs = freevars(t)
        isdisjoint(inputs, ana.binders) &&
            all(cs -> all(valid, cs), values(ana.candidates)) &&
            all(c -> issubset(freevars(c.term), inputs), SC.candidates(ana, g.root))
    end
    check("common subexpressions and loop invariants don't change a value", scalars, environments; examples = 4 * EXAMPLES) do e, env
        same_value(SC.scoped_cse_and_licm(e), e, env)
    end
    check("nor do they if the loops are known to run", scalars, environments; examples = 4 * EXAMPLES) do e, env
        f = SC._mark_nonempty(e, D -> isempty(freevars(D)) ? !isempty(D) : !isempty(eval_scalar(D, env)))
        a, b = outcome(() -> eval_scalar(SC.scoped_cse_and_licm(f), env)), outcome(() -> eval_scalar(e, env))
        # Code moved out of a loop may throw a different error first
        agree(a, b) || (a isa Type && b isa Type)
    end
    check("canonical names don't change a value", scalars, environments; examples = 4 * EXAMPLES) do e, env
        c = alphacanonicalize(e)
        same_value(c, e, env) && alphacanonicalize(c) == c && freevars(c) == freevars(e)
    end
    check("terms that differ in the names of bound variables are equal", scalars; examples = 4 * EXAMPLES) do e
        renamed(t) = SC.rebuild(renamed, t)
        renamed(l::Lambda) = (vs = map(v -> variable(:other), l.vars); Lambda(vs, renamed(substitute(l.body, Dict{Variable,Any}(zip(l.vars, vs))))))
        alphaequiv(e, renamed(e))
    end
    check("substitution is evaluation in a changed environment", scalars, Scalars(1), environments; examples = 4 * EXAMPLES) do e, f, env
        value = outcome(() -> eval_scalar(f, env))
        value isa Type || agree(
            outcome(() -> eval_scalar(substitute(tosym(e), A => f), env)),
            outcome(() -> eval_scalar(e, merge(env, Dict{Variable,Any}(A => value)))),
        )
    end
end
