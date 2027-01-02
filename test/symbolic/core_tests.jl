module SymbolicCoreTests

using Test
using LinearAlgebra: dot
using LogExpFunctions: logistic, logaddexp, xlogy, xlog1py
using MeasureTheory: Normal
using MeasureTheory.SpecialFunctions: logbeta
using MeasureTheory.Symbolic
import TermInterface as TI

# Independent of substitution and the optimizer's choice of canonical names.
# A bound occurrence points back to its binder by distance (a de Bruijn index).
lexical_key(x, _) = x
function lexical_key(v::Variable, scope)
    i = findlast(isequal(v), scope)
    return isnothing(i) ? (:free, var_id(v)) : (:bound, length(scope) - i)
end
lexical_key(l::Lambda, scope) =
    (:lambda, length(l.vars), lexical_key(l.body, [scope; l.vars]))
function lexical_key(t::LetTerm, scope)
    inner = copy(scope)
    rhss = map(t.vars, t.rhss) do v, rhs
        key = lexical_key(rhs, inner)
        push!(inner, v)
        key
    end
    return (:let, rhss, lexical_key(t.body, inner))
end
lexical_key(t::SymTerm, scope) =
    (TI.operation(t), map(a -> lexical_key(a, scope), TI.arguments(t)))

@testset "Identifiers and lexical addresses" begin
    x, y = variable(:x), variable(:x)
    @test_throws ArgumentError Lambda([x, x], x)
    @test_throws ArgumentError Lambda((x, Variable(var_id(x), :different)), x)
    @test eval_scalar(Lambda((x, y), x - y)(5, 2)) == 3

    # Even a canonical name taken from another term may be free or rebound.
    reserved = only(alphacanonicalize(Lambda(x, x)).vars)
    names = (x, y, reserved)
    classes = Dict{Tuple,Lambda}()
    for args in ((x, y), (y, x), (reserved, y)), u in names, f in names, v in names
        t = Lambda(args, LetTerm([u => v, f => Lambda(u, u + v)], (f, v)))
        key = lexical_key(t, Variable[])
        canonical = alphacanonicalize(t)
        @test lexical_key(canonical, Variable[]) == key
        @test canonical == get!(classes, key, canonical)
    end
    @test length(unique(values(classes))) == length(classes)
end

@testset "Sequential bindings and scope" begin
    # The function closes over the first binding. Its argument is the free input.
    expression(x, u, f) = LetTerm([u => x + 1, f => (@λ t -> u * t)], Apply(f, x))
    x, u, f = variable.((:x, :u, :f))
    term = expression(x, u, f)
    renamed = expression(x, variable(:a), variable(:g))
    canonical = alphacanonicalize(term)
    @test alphaequiv(term, renamed)
    @test alphacanonicalize(canonical) == canonical
    @test repr(canonical) == repr(alphacanonicalize(renamed))
    @test freevars(canonical) == Set([x])
    @test eval_scalar(canonical; x = 3) == 12

    # Substitution must leave f free even in the body, where it would be captured.
    replaced = substitute(term, x => f)
    @test freevars(replaced) == Set([f])
    @test eval_scalar(replaced; f = 4) == 20
    @test !alphaequiv(replaced, term)

    # A canonical name from another expression can itself be a free variable.
    reserved = last(canonical.vars)
    nested = alphacanonicalize(expression(reserved, u, f))
    @test eval_scalar(nested, Dict(reserved => 3)) == 12

    kernel = @λ μ -> Normal(μ, 1.0)
    @test sortof(kernel) == SORT_KERNEL
    @test sortof(LetTerm([u => 1], kernel(u))) == SORT_MEASURE
    @test sortof(term.rhss[2]) == SORT_MAP
    @test sortof(term) == SORT_POINT
    @test beta_reduce((@λ (i;) -> i + 1)(x)) == x + 1
    @test beta_reduce((@λ () -> 2)()) == 2
    @test_throws ArgumentError macroexpand(@__MODULE__, :(@λ (i, i) -> i))
    @test_throws ArgumentError macroexpand(@__MODULE__, :(@λ x))
    @test_throws ArgumentError macroexpand(@__MODULE__, :(@λ (i; j) -> i + j))
end

@testset "Records, opaque maps and TermInterface" begin
    r = variable(:r)
    magnitude = OpaqueMap(abs)
    field = symfield(r, :samples)
    point = tosym((first = (field[1],), last = (magnitude = magnitude(field[end]),)))
    @test eval_scalar(point; r = (samples = [2, -7],)) == (first = (2,), last = (magnitude = 7,))
    @test repr(tosym((v = (field[1],), w = (x = r,)))) == "(v = ($r.samples[1],), w = (x = $r,))"
    @test repr(magnitude(r)) == "Apply(OpaqueMap(abs), $r)"
    @test sortof(magnitude) == SORT_MAP
    @test all(t -> sortof(t) == SORT_POINT, (field, magnitude(r), point, point.vals[1]))
    @test !TI.isexpr(r) && !TI.isexpr(magnitude)
    @test tosym((a = (1, 2),)) === (a = (1, 2),)

    s = variable(:s)
    term = LetTerm([s => point], symfield(s, :last))
    for t in (field, field[1], magnitude(r), point, point.vals[1], term)
        @test TI.iscall(t)
        op, args... = TI.children(t)
        @test op === TI.head(t)
        rebuilt = TI.maketerm(SymTerm, op, args, TI.metadata(t))
        @test Dict(t => :original)[rebuilt] == :original
    end
end

@testset "Structural equality during tracing" begin
    x = variable(:x)
    # Different literal types may dispatch to different methods, even for equal elements.
    terms = Dict(dot(x, [1, 2]) => :vector, dot(x, 1:2) => :range)
    @test length(terms) == 2
    @test !isequal(dot(x, [1, 2]), dot(x, 1:2))
    @test terms[dot(x, [1, 2])] == :vector
    @test !isequal(x, x + 0)
    @test !isequal(x + 1, x + 1.0)
    @test !isequal(x, 0) && !isequal(0, x)
    @test trace_call(t -> t + 1 == t + 1, x)
    @test_throws "depends on a symbolic value" trace_call(t -> t == 1, x)
    @test !is_tracing()
end

@testset "Scalar operations with symbolic and literal inputs" begin
    x, y = variable(:x), variable(:y)
    a, b = 0.75, 1.25
    for op in (\, ^, max, min, logaddexp, xlogy, xlog1py, logbeta)
        for term in (op(x, y), op(a, y), op(x, b))
            @test eval_scalar(term; x = a, y = b) ≈ op(a, b)
        end
    end
    @test eval_scalar(logistic(+x); x = -1000.0) == 0.0
    @test eval_scalar(xlogy(0.0, x); x = 0.0) == 0.0
    @test eval_scalar(xlog1py(x, -1.0); x = 0.0) == 0.0
end

@testset "Matrix subscripts and reductions" begin
    A = [1 2 3; 4 5 6]
    X, i, j = variable.((:X, :i, :j))
    stats = (A[i, j], X[end, j], size(X, 2), sum(X[i, j:3]), dot(A[i, :], [1, -1, 2]), dot([-1, 2], A[:, j]))
    @test eval_scalar(stats; X = A, i = 1, j = 2) == (2, 5, 3, 5, 5, 8)
    @test_throws BoundsError eval_scalar(A[i, j]; i = 1, j = 4)
end

end # module
