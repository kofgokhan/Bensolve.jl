using Test
using Bensolve
using JuMP
using JSON
using LinearAlgebra

include("examples/example_utils.jl")

_canonical(img; sign = 1) =
    sort([(v.isvertex, sign .* v.y .+ 0.0, v.x .+ 0.0) for v in values(img)])

function _same_image(img1, img2)
    length(img1) == length(img2) || return false
    return all(zip(img1, img2)) do ((v1, y1, x1), (v2, y2, x2))
        v1 == v2 && isapprox(y1, y2; atol = 1e-8) && isapprox(x1, x2; atol = 1e-8)
    end
end

function _test_against_solution(name, X, Y; vertices_only = false)
    filename = "examples/$name.vlp"
    _, m, n, q = _extract_problem_info_from_file(filename)
    P = _extract_objective_matrix_from_file(filename, q, n)
    B = _extract_constraint_matrix_from_file(filename, m, n)
    a, b = _extract_row_bounds(filename, m)
    l, u = _extract_col_bounds(filename, n)
    return _test_against_solution(name, P, B, a, b, l, u, X, Y; vertices_only)
end

function _test_against_solution(name, P, B, a, b, l, u, X, Y; vertices_only = false)
    solution = JSON.parsefile("examples/solutions/$name.json")["upper_image"]
    vertices_only && filter!(sol -> sol["isvertex"], solution)
    same(y1, y2) = isapprox(y1, y2; atol = 1e-6)
    attains(x, y) =
        same(P * x, y) &&
        all(a .- 1e-6 .<= B * x .<= b .+ 1e-6) &&
        all(l .- 1e-6 .<= x .<= u .+ 1e-6)
    @test length(Y) == length(solution)
    @test all(solution) do sol
        y_true = Float64.(sol["y"])
        any(zip(X, Y)) do (x, y)
            same(y, y_true) && (!sol["isvertex"] || attains(x, y))
        end
    end
end

function _is_edge(upper_img, lower_img, y1, y2)
    id(y) = only(v.id for v in values(upper_img) if v.isvertex && v.y ≈ y)
    i, j, q = id(y1), id(y2), length(y1)
    weights = [
        [v.y[1:q-1]; 1 - sum(v.y[1:q-1])] for
        v in values(lower_img) if v.isvertex && i in v.adj && j in v.adj
    ]
    return length(weights) >= q - 1 && rank(reduce(hcat, weights); atol = 1e-6) == q - 1
end

function _test_directions_and_neighbors(img)
    @test sort(extreme_directions(img)) ≈ [[-1, 1], [1, 0]]
    v1, v2 = sort([v for v in values(img) if v.isvertex]; by = v -> v.y)
    @test adjacent_vertices(img, v1.id) == [v2.id]
    @test adjacent_vertices(img, v2.id) == [v1.id]
    @test img[v1.id] === v1
    @test_throws KeyError adjacent_vertices(img, length(img))
end

const CONTRADICTING_BOUNDS = [
    "rows" => ([5.0], [1.0], [0.0, 0.0], [Inf, Inf]),
    "columns" => ([1.0], [Inf], [3.0, 0.0], [1.0, Inf]),
]

const BENSOLVEHEDRA = [(2, 1), (2, 2), (2, 3), (3, 1), (3, 3)]

@testset "Bensolve.jl using *.vlp files" begin
    @testset "contradicting bounds in $name" for (name, bounds) in CONTRADICTING_BOUNDS
        mktempdir() do dir
            filename = joinpath(dir, "bounds.vlp")
            _write_vlp(filename, [1.0 0.0; 0.0 1.0], [1.0 1.0], bounds..., 1)
            status, img, _ = solve(filename)
            @test status == Bensolve.VLP_INFEASIBLE
            @test isempty(img)
        end
    end

    @testset "invalid files" begin
        mktempdir() do dir
            for (name, text, message) in [
                ("empty", "", r"line 1: unexpected end of file"),
                ("sense", "p vlp foo 1 1 1 1 1\n", r"line 1: objective sense missing or invalid"),
                ("row", "p vlp min 1 1 1 1 1\na 9 1 1\n", r"line 2: .* row number out of range"),
                (
                    "duplicate",
                    "p vlp min 1 1 2 1 1\na 1 1 1\na 1 1 2\no 1 1 1\ne\n",
                    r"duplicate coefficient",
                ),
                (
                    "few",
                    "p vlp min 1 1 2 1 1\na 1 1 1\no 1 1 1\ne\n",
                    r"fewer coefficients than declared",
                ),
                (
                    "cone",
                    replace(read("examples/ex08.vlp", String), "k 2 0 1\n" => "k 2 0 -1\n"),
                    r"c does not belong to interior of ordering cone",
                ),
            ]
                filename = joinpath(dir, "$name.vlp")
                write(filename, text)
                status, img, _ = @test_logs (:error, message) solve(filename)
                @test status == Bensolve.VLP_INPUTERROR
                @test isempty(img)
            end
            missing_file = joinpath(dir, "missing.vlp")
            @test_logs (:error, r"file not found") solve(missing_file)
        end
        @test_logs solve("examples/ex01.vlp")
    end

    for i = 1:6
        filename = "examples/ex0$(i).vlp"
        status, upper_img, lower_img, solve_time = solve(filename)
        X = [v.x for v in values(upper_img)]
        Y = [v.y for v in values(upper_img)]
        sol = JSON.parsefile("examples/solutions/ex0$(i).json")
        X_true = [Float64.(sol_i["x"]) for sol_i in sol["upper_image"]]
        Y_true = [Float64.(sol_i["y"]) for sol_i in sol["upper_image"]]
        @test sort(X) == sort(X_true)
        @test sort(Y) == sort(Y_true)
    end

    @testset "extreme directions and adjacent vertices" begin
        _, img, _ = solve("examples/ex01.vlp")
        _test_directions_and_neighbors(img)
    end

    @testset "$name" for name in ["ex08", "ex10", "ex11"]
        status, img, _ = solve("examples/$name.vlp")
        @test status == Bensolve.VLP_OPTIMAL
        _test_against_solution(name, [v.x for v in values(img)], [v.y for v in values(img)])
    end

    @testset "bensolvehedron q=$q, m=$m, $sense" for (q, m) in BENSOLVEHEDRA,
        (sense, opt_dir) in [("min", 1), ("max", -1)]

        P, B, a, b, l, u = _bensolvehedron(q, m)
        status, img, _ = mktempdir() do dir
            filename = joinpath(dir, "bensolvehedron.vlp")
            _write_vlp(filename, opt_dir * P, B, a, b, l, u, opt_dir)
            return solve(filename)
        end
        @test status == Bensolve.VLP_OPTIMAL
        X, Y = [v.x for v in values(img)], [v.y for v in values(img)]
        _test_against_solution("bensolvehedron_q$(q)_m$(m)", P, B, a, b, l, u, X, opt_dir .* Y)
    end
end

@testset "Bensolve.jl using functional interface" begin
    @testset "input checks" begin
        P, B, a, b = [1.0 0.0; 0.0 1.0], [1.0 1.0], [1.0], [Inf]
        l, s, C, c = [0.0, 0.0], [Inf, Inf], [1.0 0.0; 0.0 1.0], [1.0, 1.0]

        @testset "$name" for (name, args) in [
            "P too narrow" => (P[:, 1:1], B, a, b, l, s),
            "P too wide" => ([P [1.0, 1.0]], B, a, b, l, s),
            "a too short" => (P, B, Float64[], b, l, s),
            "b too long" => (P, B, a, [Inf, Inf], l, s),
            "a and b too long" => (P, B, [1.0, 1.0], [Inf, Inf], l, s),
            "l too short" => (P, B, a, b, [0.0], s),
            "s too short" => (P, B, a, b, l, [Inf]),
            "l and s too short" => (P, B, a, b, [0.0], [Inf]),
        ]
            @test_throws DimensionMismatch molp_solve(args...)
            @test_throws DimensionMismatch vlp_solve(args..., C, c, 1, 0)
        end

        @testset "$name" for (name, args) in [
            "no objectives" => (zeros(0, 2), B, a, b, l, s),
            "NaN in P" => ([NaN 0.0; 0.0 1.0], B, a, b, l, s),
            "Inf in B" => (P, [Inf 1.0], a, b, l, s),
            "NaN in a" => (P, B, [NaN], b, l, s),
            "NaN in s" => (P, B, a, b, l, [NaN, Inf]),
            "Inf in a" => (P, B, [Inf], b, l, s),
            "-Inf in s" => (P, B, a, b, l, [-Inf, Inf]),
        ]
            @test_throws ArgumentError molp_solve(args...)
            @test_throws ArgumentError vlp_solve(args..., C, c, 1, 0)
        end

        @test_throws ArgumentError molp_solve(P, B, a, b, l, s, 0)
        @test_throws ArgumentError vlp_solve(P, B, a, b, l, s, C, c, 0, 0)
        @test_throws DimensionMismatch vlp_solve(P, B, a, b, l, s, C, [1.0], 1, 0)
        @test_throws DimensionMismatch vlp_solve(P, B, a, b, l, s, [1.0 1.0], c, 1, 0)
        @test_throws ArgumentError vlp_solve(P, B, a, b, l, s, C, [NaN, 1.0], 1, 0)
        @test_throws ArgumentError vlp_solve(P, B, a, b, l, s, [Inf 0.0; 0.0 1.0], c, 1, 0)
        @test_throws ArgumentError vlp_solve(P, B, a, b, l, s, C, c)
        @test_throws ArgumentError vlp_solve(P, B, a, b, l, s, C, c, 1, 2)
        @test_throws ArgumentError vlp_solve(P, B, a, b, l, s, C, c, 1, 7)

        @testset "contradicting bounds in $name" for (name, bounds) in CONTRADICTING_BOUNDS
            @test molp_solve(P, B, bounds...)[1] == Bensolve.VLP_INFEASIBLE
            @test vlp_solve(P, B, bounds..., C, c, 1, 0)[1] == Bensolve.VLP_INFEASIBLE
        end

        ref = _canonical(molp_solve(P, B, a, b, l, s)[2])
        for ctype in [0, 1, Bensolve.CONE, Bensolve.DUALCONE]
            _, img, _ = vlp_solve(P, B, a, b, l, s, C, c, 1, ctype)
            @test _same_image(_canonical(img), ref)
        end
        status, img, _ = molp_solve(P, zeros(0, 2), Float64[], Float64[], l, s)
        @test status == Bensolve.VLP_OPTIMAL
        @test [v.y for v in values(img) if v.isvertex] ≈ [[0.0, 0.0]]
    end

    @testset "extreme directions and adjacent vertices" begin
        P, B = [1.0 -1.0; 1.0 1.0], [2.0 1.0; 1.0 2.0]
        _, img, _ = molp_solve(P, B, [6.0, 6.0], [Inf, Inf], [0.0, 0.0], [Inf, Inf])
        _test_directions_and_neighbors(img)
    end

    for i = 1:6
        filename = "examples/ex0$(i).vlp"
        cone_gen = 2
        opt_dir, m, n, q, cone... = _extract_problem_info_from_file(filename)
        X = []
        Y = []
        if isempty(cone)
            P = _extract_objective_matrix_from_file(filename, q, n)
            B = _extract_constraint_matrix_from_file(filename, m, n)
            a, b = _extract_row_bounds(filename, m)
            l, u = _extract_col_bounds(filename, n)
            status, upper_img, lower_img, solve_time = molp_solve(P, B, a, b, l, u, opt_dir)
            X = [v.x for v in values(upper_img)]
            Y = [v.y for v in values(upper_img)]
        else
            ctype, n_gen = cone
            P = _extract_objective_matrix_from_file(filename, q, n)
            B = _extract_constraint_matrix_from_file(filename, m, n)
            a, b = _extract_row_bounds(filename, m)
            l, u = _extract_col_bounds(filename, n)
            C = _extract_generator_matrix_from_file(filename, q, n_gen)
            c = _extract_duality_vec(filename, q)
            if lowercase(ctype) == "cone"
                cone_gen = 0
            elseif lowercase(ctype) == "dualcone"
                cone_gen = 1
            end
            status, upper_img, lower_img, solve_time = vlp_solve(P, B, a, b, l, u, C, c, opt_dir, cone_gen)
            X = [v.x for v in values(upper_img)]
            Y = [v.y for v in values(upper_img)]
        end
        sol = JSON.parsefile("examples/solutions/ex0$(i).json")
        X_true = [Float64.(sol_i["x"]) for sol_i in sol["upper_image"]]
        Y_true = [Float64.(sol_i["y"]) for sol_i in sol["upper_image"]]
        @test sort(X) == sort(X_true)
        @test sort(Y) == sort(Y_true)
    end

    @testset "max by flipping signs: $name" for name in [
        "ex01", "ex02", "ex03", "ex04", "ex05", "ex08", "ex10", "ex11",
    ]
        filename = "examples/$name.vlp"
        opt_dir, m, n, q, cone... = _extract_problem_info_from_file(filename)
        @assert opt_dir == 1
        P = _extract_objective_matrix_from_file(filename, q, n)
        B = _extract_constraint_matrix_from_file(filename, m, n)
        a, b = _extract_row_bounds(filename, m)
        l, u = _extract_col_bounds(filename, n)
        if isempty(cone)
            min_status, min_img, _ = molp_solve(P, B, a, b, l, u, 1)
            max_status, max_img, _ = molp_solve(-P, B, a, b, l, u, -1)
        else
            ctype, n_gen = cone
            C = _extract_generator_matrix_from_file(filename, q, n_gen)
            c = _extract_duality_vec(filename, q)
            cone_gen = lowercase(ctype) == "cone" ? 0 : 1
            min_status, min_img, _ = vlp_solve(P, B, a, b, l, u, C, c, 1, cone_gen)
            max_status, max_img, _ = vlp_solve(-P, B, a, b, l, u, C, c, -1, cone_gen)
        end
        @test max_status == min_status
        @test _same_image(_canonical(max_img; sign = -1), _canonical(min_img))
        if name in ["ex08", "ex10", "ex11"]
            _test_against_solution(
                name,
                [v.x for v in values(min_img)],
                [v.y for v in values(min_img)],
            )
        end
    end

    @testset "bensolvehedron q=$q, m=$m, $sense" for (q, m) in BENSOLVEHEDRA,
        (sense, opt_dir) in [("min", 1), ("max", -1)]

        P, B, a, b, l, u = _bensolvehedron(q, m)
        status, img, _ = molp_solve(opt_dir * P, B, a, b, l, u, opt_dir)
        @test status == Bensolve.VLP_OPTIMAL
        X, Y = [v.x for v in values(img)], [v.y for v in values(img)]
        _test_against_solution("bensolvehedron_q$(q)_m$(m)", P, B, a, b, l, u, X, opt_dir .* Y)
    end

    @testset "max with known vertices" begin
        P = [1.0 0.0; 0.0 1.0]
        B = [1.0 1.0; 1.0 3.0]
        a, b = [-Inf, -Inf], [4.0, 6.0]
        l, u = [0.0, 0.0], [Inf, Inf]
        Y_true = [[0.0, 2.0], [3.0, 1.0], [4.0, 0.0]]
        vertices(img) = sort([v.y .+ 0.0 for v in values(img) if v.isvertex])

        @testset "molp_solve" begin
            status, img, _ = molp_solve(P, B, a, b, l, u, -1)
            @test status == Bensolve.VLP_OPTIMAL
            @test length(vertices(img)) == length(Y_true) && vertices(img) ≈ Y_true
        end

        @testset "stored zeros in $name" for (name, P0, B0) in [
            ("B", P, sparse([1, 1, 2, 2], [1, 2, 1, 2], [1.0, 0.0, 1.0, 1.0])),
            ("P", sparse([1, 2, 1, 2], [1, 1, 2, 2], [1.0, 0.0, 0.0, 1.0]), B),
        ]
            C, c = [1.0 0.0; 0.0 1.0], [1.0, 1.0]
            status, img, _ = vlp_solve(P0, B0, a, b, l, u, C, c, -1, 0)
            ref_status, ref_img, _ =
                vlp_solve(Matrix(P0), Matrix(B0), a, b, l, u, C, c, -1, 0)
            @test status == ref_status
            @test _same_image(_canonical(img), _canonical(ref_img))
        end
    end
end

@testset "Bensolve.jl using MOI interface" begin
    @testset "status before optimize!" begin
        model = Model(Bensolve.Optimizer)
        @test termination_status(model) == MOI.OPTIMIZE_NOT_CALLED
        opt = Bensolve.Optimizer()
        @test MOI.get(opt, MOI.TerminationStatus()) == MOI.OPTIMIZE_NOT_CALLED
        MOI.empty!(opt)
        @test MOI.get(opt, MOI.TerminationStatus()) == MOI.OPTIMIZE_NOT_CALLED
    end

    for i = 1:6
        filename = "examples/ex0$(i).vlp"
        opt_dir, m, n, q, cone... = _extract_problem_info_from_file(filename)
        P = _extract_objective_matrix_from_file(filename, q, n)
        B = _extract_constraint_matrix_from_file(filename, m, n)
        a, b = _extract_row_bounds(filename, m)
        l, u = _extract_col_bounds(filename, n)
        model = Model(Bensolve.Optimizer)
        @variable(model, l[i] <= x[i=1:n] <= u[i])
        @constraint(model, a .<= B * x .<= b)
        sense = opt_dir == 1 ? MOI.MIN_SENSE : MOI.MAX_SENSE
        @objective(model, sense, P * x)
        if !isempty(cone)
            ctype, n_gen = cone
            C = _extract_generator_matrix_from_file(filename, q, n_gen)
            c = _extract_duality_vec(filename, q)
            MOI.set(model, Bensolve.OrderingCone(), C)
            MOI.set(model, Bensolve.DualityVector(), c)
            MOI.set(model, Bensolve.ConeType(), if lowercase(ctype) == "cone"
                0
            elseif lowercase(ctype) == "dualcone"
                1
            else
                2
            end)
        end
        optimize!(model)
        X = [value.(x, result=i) for i = 1:result_count(model)]
        Y = [objective_value(model, result=i) for i = 1:result_count(model)]
        sol = JSON.parsefile("examples/solutions/ex0$(i).json")
        vertices = filter(sol_i -> sol_i["isvertex"], sol["upper_image"])
        directions = filter(sol_i -> !sol_i["isvertex"], sol["upper_image"])
        X_true = [Float64.(sol_i["x"]) for sol_i in vertices]
        Y_true = [Float64.(sol_i["y"]) for sol_i in vertices]
        D_true = [Float64.(sol_i["y"]) for sol_i in directions]
        @test sort(X) == sort(X_true)
        @test sort(Y) == sort(Y_true)
        @test sort(extreme_directions(model)) == sort(D_true)
    end

    @testset "$name" for name in ["ex08", "ex10", "ex11"]
        filename = "examples/$name.vlp"
        _, m, n, q, cone... = _extract_problem_info_from_file(filename)
        P = _extract_objective_matrix_from_file(filename, q, n)
        B = _extract_constraint_matrix_from_file(filename, m, n)
        a, b = _extract_row_bounds(filename, m)
        l, u = _extract_col_bounds(filename, n)
        model = Model(Bensolve.Optimizer)
        @variable(model, l[i] <= x[i = 1:n] <= u[i])
        @constraint(model, a .<= B * x .<= b)
        @objective(model, Min, P * x)
        if !isempty(cone)
            ctype, n_gen = cone
            C = _extract_generator_matrix_from_file(filename, q, n_gen)
            MOI.set(model, Bensolve.OrderingCone(), C)
            MOI.set(model, Bensolve.DualityVector(), _extract_duality_vec(filename, q))
            MOI.set(model, Bensolve.ConeType(), lowercase(ctype) == "cone" ? 0 : 1)
        end
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        X = [value.(x; result = i) for i = 1:result_count(model)]
        Y = [objective_value(model; result = i) for i = 1:result_count(model)]
        _test_against_solution(name, X, Y; vertices_only = true)
    end

    @testset "bensolvehedron q=$q, m=$m, $sense" for (q, m) in BENSOLVEHEDRA,
        (sense, opt_dir) in [("min", 1), ("max", -1)]

        P, B, a, b, l, u = _bensolvehedron(q, m)
        model = Model(Bensolve.Optimizer)
        @variable(model, x[1:size(P, 2)])
        @constraint(model, a .<= B * x .<= b)
        @objective(model, opt_dir == 1 ? MOI.MIN_SENSE : MOI.MAX_SENSE, opt_dir * P * x)
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        X = [value.(x; result = i) for i = 1:result_count(model)]
        Y = [objective_value(model; result = i) for i = 1:result_count(model)]
        _test_against_solution(
            "bensolvehedron_q$(q)_m$(m)",
            P,
            B,
            a,
            b,
            l,
            u,
            X,
            opt_dir .* Y;
            vertices_only = true,
        )
        @test length(extreme_directions(model)) == q
    end

    @testset "getters" begin
        function _model(P, B, a; free = false)
            model = Model(Bensolve.Optimizer)
            @variable(model, x[1:size(P, 2)])
            free || set_lower_bound.(x, 0)
            @constraint(model, c, B * x .>= a)
            @objective(model, Min, P * x)
            return model
        end

        P, B, a = [1.0 -1.0; 1.0 1.0], [2.0 1.0; 1.0 2.0], [6.0, 6.0]

        @testset "optimal" begin
            model = _model(P, B, a)
            @test solver_name(model) == "Bensolve"
            optimize!(model)
            @test termination_status(model) == MOI.OPTIMAL
            @test primal_status(model) == MOI.FEASIBLE_POINT
            @test dual_status(model) == MOI.NO_SOLUTION
            @test primal_status(model; result = 3) == MOI.NO_SOLUTION
            @test raw_status(model) == "VLP is solved"
            @test result_count(model) == 2
            @test solve_time(model) > 0
            Y = [MOI.get(model, MOI.DualObjectiveValue(i)) for i = 1:4]
            for y in [[0.0, 4.0], [0.5, 0.0], [0.25, 3.0]]
                @test any(isapprox(y; atol = 1e-8), Y)
            end
        end

        @testset "extreme directions and adjacent vertices" begin
            model = _model(P, B, a)
            @test_throws OptimizeNotCalled extreme_directions(model)
            optimize!(model)
            @test sort(extreme_directions(model)) ≈ [[-1, 1], [1, 0]]
            @test adjacent_vertices(model, 1) == [2]
            @test adjacent_vertices(model, 2) == [1]
            @test_throws MOI.ResultIndexBoundsError adjacent_vertices(model, 3)
            @test_throws MOI.ResultIndexBoundsError objective_value(model; result = 3)
            @test_throws MOI.ResultIndexBoundsError value(model[:x][1]; result = 3)
        end

        @testset "adjacent vertices, $sense" for (sense, s) in
                                                 [(MOI.MIN_SENSE, 1), (MOI.MAX_SENSE, -1)]
            Q, D, lhs, rhs, l, u = _bensolvehedron(3, 1)
            model = Model(Bensolve.Optimizer)
            @variable(model, x[1:size(Q, 2)])
            @constraint(model, lhs .<= D * x .<= rhs)
            @objective(model, sense, s * Q * x)
            optimize!(model)
            N = 1:result_count(model)
            Y = [objective_value(model; result = i) for i in N]
            edges = Set((i, j) for i in N for j in adjacent_vertices(model, i))
            _, img, lower_img, _ = molp_solve(s * Q, D, lhs, rhs, l, u, s)
            @test edges == Set(
                (i, j) for i in N for j in N if i != j && _is_edge(img, lower_img, Y[i], Y[j])
            )
        end

        @testset "infeasible" begin
            model = _model(P, [B; -1.0 -1.0], [a; -1.0])
            optimize!(model)
            @test termination_status(model) == MOI.INFEASIBLE
            @test primal_status(model) == MOI.NO_SOLUTION
            @test dual_status(model) == MOI.NO_SOLUTION
            @test raw_status(model) == "VLP is infeasible"
            @test result_count(model) == 0
        end

        @testset "unbounded" begin
            model = _model([-1.0 0.0; 0.0 -1.0], B, a)
            optimize!(model)
            @test termination_status(model) == MOI.DUAL_INFEASIBLE
            @test primal_status(model) == MOI.NO_SOLUTION
            @test dual_status(model) == MOI.NO_SOLUTION
            @test raw_status(model) == "VLP is totally unbounded, there is no solution"
            @test result_count(model) == 0
        end

        @testset "no vertex" begin
            model = _model([1.0 0.0; -1.0 0.0], [0.0 1.0], [0.0]; free = true)
            optimize!(model)
            @test termination_status(model) == MOI.OTHER_ERROR
            @test primal_status(model) == MOI.NO_SOLUTION
            @test raw_status(model) ==
                  "upper image of VLP has no vertex (this case is not covered by this version)"
        end

        @testset "input error" begin
            model = _model(P, B, a)
            MOI.set(model, Bensolve.OrderingCone(), [1.0 0.0; 0.0 1.0])
            MOI.set(model, Bensolve.DualityVector(), [-1.0, 1.0])
            MOI.set(model, Bensolve.ConeType(), 0)
            @test_logs (:error, r"c does not belong to interior") optimize!(model)
            @test termination_status(model) == MOI.INVALID_MODEL
            @test primal_status(model) == MOI.NO_SOLUTION
            @test raw_status(model) == "VLP has an invalid ordering cone or duality vector"
        end

        @testset "status codes" begin
            opt = Bensolve.Optimizer()
            raw = String[]
            for (status, code) in [
                Bensolve.VLP_NOSTATUS => MOI.OPTIMIZE_NOT_CALLED,
                Bensolve.VLP_INFEASIBLE => MOI.INFEASIBLE,
                Bensolve.VLP_UNBOUNDED => MOI.DUAL_INFEASIBLE,
                Bensolve.VLP_NOVERTEX => MOI.OTHER_ERROR,
                Bensolve.VLP_OPTIMAL => MOI.OPTIMAL,
                Bensolve.VLP_INPUTERROR => MOI.INVALID_MODEL,
                Bensolve.VLP_UNEXPECTED_STATUS => MOI.OTHER_ERROR,
            ]
                opt.status = status
                @test MOI.get(opt, MOI.TerminationStatus()) == code
                push!(raw, MOI.get(opt, MOI.RawStatusString()))
            end
            @test allunique(raw)
        end

        @testset "infeasible with unbounded directions" begin
            model = _model([-1.0 0.0; 0.0 -1.0], [1.0 -1.0; -1.0 1.0], [1.0, 1.0])
            optimize!(model)
            @test termination_status(model) == MOI.DUAL_INFEASIBLE
            @test primal_status(model) == MOI.NO_SOLUTION
        end

        @testset "cone attributes" begin
            opt = Bensolve.Optimizer()
            @test MOI.is_empty(opt)
            @test MOI.get(opt, Bensolve.OrderingCone()) === nothing
            @test MOI.get(opt, Bensolve.DualityVector()) === nothing
            @test MOI.get(opt, Bensolve.ConeType()) == Bensolve.DEFAULT
            C, c = [1.0 0.0; 0.0 1.0], [1.0, 1.0]
            MOI.set(opt, Bensolve.OrderingCone(), C)
            MOI.set(opt, Bensolve.DualityVector(), c)
            MOI.set(opt, Bensolve.ConeType(), Bensolve.CONE)
            @test MOI.get(opt, Bensolve.OrderingCone()) == C
            @test MOI.get(opt, Bensolve.DualityVector()) == c
            @test MOI.get(opt, Bensolve.ConeType()) == Bensolve.CONE
            @test !MOI.is_empty(opt)
            MOI.empty!(opt)
            @test MOI.is_empty(opt)
        end

        @testset "no dual solutions" begin
            model = _model(P, B, a)
            optimize!(model)
            @test !has_duals(model)
            @test_throws MOI.GetAttributeNotAllowed{MOI.ConstraintDual} dual.(model[:c])
            _, _, img, _ = molp_solve(P, B, a, [Inf, Inf], [0.0, 0.0], [Inf, Inf])
            @test all(v -> isempty(v.x), values(img))
        end

        @testset "variable indices with gaps" begin
            src = MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Float64}())
            x = MOI.add_variables(src, 3)
            MOI.delete(src, x[1])
            MOI.add_constraint.(src, x[2:3], MOI.GreaterThan.([1.0, 2.0]))
            terms = [
                MOI.VectorAffineTerm(i, MOI.ScalarAffineTerm(1.0, x[i+1])) for i = 1:2
            ]
            f = MOI.VectorAffineFunction(terms, zeros(2))
            MOI.set(src, MOI.ObjectiveSense(), MOI.MIN_SENSE)
            MOI.set(src, MOI.ObjectiveFunction{typeof(f)}(), f)
            opt = Bensolve.Optimizer()
            map, _ = MOI.optimize!(opt, src)
            i = findfirst(1:MOI.get(opt, MOI.ResultCount())) do i
                return isapprox(MOI.get(opt, MOI.ObjectiveValue(i)), [1.0, 2.0]; atol = 1e-8)
            end
            @test i !== nothing
            @test MOI.get(opt, MOI.VariablePrimal(i), map[x[2]]) ≈ 1.0
            @test MOI.get(opt, MOI.VariablePrimal(i), map[x[3]]) ≈ 2.0
        end
    end

    @testset "input checks" begin
        function _cone_model(; attributes...)
            model = Model(Bensolve.Optimizer)
            @variable(model, x[1:2] >= 0)
            @constraint(model, x[1] + x[2] >= 1)
            @objective(model, Min, [x[1], x[2]])
            for (name, value) in attributes
                MOI.set(model, getfield(Bensolve, name)(), value)
            end
            return model
        end

        C, c = [1.0 -0.5; 0.0 1.0], [1.0, 1.0]
        @testset "incomplete cone" begin
            for attributes in [
                (; OrderingCone = C),
                (; OrderingCone = C, DualityVector = c),
                (; OrderingCone = C, ConeType = 0),
                (; OrderingCone = C, DualityVector = c, ConeType = 2),
                (; OrderingCone = C, DualityVector = c, ConeType = 7),
                (; DualityVector = c),
                (; ConeType = 0),
            ]
                @test_throws ArgumentError optimize!(_cone_model(; attributes...))
            end
            model = _cone_model(; OrderingCone = C, DualityVector = [1.0], ConeType = 0)
            @test_throws DimensionMismatch optimize!(model)
        end

        @testset "cone type $i" for (i, ctype) in
                                    [0 => Bensolve.CONE, 1 => Bensolve.DUALCONE]
            models = [
                _cone_model(; OrderingCone = C, DualityVector = c, ConeType = t) for
                t in (i, ctype)
            ]
            optimize!.(models)
            @test all(m -> termination_status(m) == MOI.OPTIMAL, models)
            Y = [[objective_value(m; result = i) for i = 1:result_count(m)] for m in models]
            @test Y[1] == Y[2]
            @test sort(extreme_directions(models[1])) == sort(extreme_directions(models[2]))
            @test MOI.get(models[2], Bensolve.ConeType()) == ctype
            opt = Bensolve.Optimizer()
            MOI.set(opt, Bensolve.ConeType(), i)
            @test MOI.get(opt, Bensolve.ConeType()) == ctype
        end

        @testset "default cone type without a cone" begin
            model = _cone_model(; ConeType = Bensolve.DEFAULT)
            optimize!(model)
            @test termination_status(model) == MOI.OPTIMAL
        end

        @testset "no objective sense" begin
            model = _cone_model()
            set_objective_sense(model, MOI.FEASIBILITY_SENSE)
            @test_throws ArgumentError optimize!(model)
            model = Model(Bensolve.Optimizer)
            @variable(model, x >= 0)
            @test_throws ArgumentError optimize!(model)
        end

        @testset "contradicting bounds in $name" for (name, (a, b, l, u)) in CONTRADICTING_BOUNDS
            model = Model(Bensolve.Optimizer)
            @variable(model, l[i] <= x[i = 1:2] <= u[i])
            @constraint(model, a[1] <= x[1] + x[2] <= b[1])
            @objective(model, Min, [x[1], x[2]])
            optimize!(model)
            @test termination_status(model) == MOI.INFEASIBLE
            @test result_count(model) == 0
        end

        @testset "invalid bounds" begin
            for set in [MOI.GreaterThan(Inf), MOI.LessThan(-Inf)]
                model = _cone_model()
                @constraint(model, model[:x][1] + model[:x][2] in set)
                @test_throws ArgumentError optimize!(model)
                model = _cone_model()
                @variable(model, y in set)
                @test_throws ArgumentError optimize!(model)
            end
        end
    end

    @testset "constants and repeated terms" begin
        @testset "objective constants, $sense" for (sense, s) in
                                                   [(MOI.MIN_SENSE, 1), (MOI.MAX_SENSE, -1)]
            for cone in [false, true]
                model = Model(Bensolve.Optimizer)
                @variable(model, x[1:2] >= 0)
                @constraint(model, 2x[1] + x[2] >= 6)
                @constraint(model, x[1] + 2x[2] >= 6)
                @objective(model, sense, s * [x[1] - x[2] + 100, x[1] + x[2] - 7])
                if cone
                    MOI.set(model, Bensolve.OrderingCone(), [1.0 0.0; 0.0 1.0])
                    MOI.set(model, Bensolve.DualityVector(), [1.0, 1.0])
                    MOI.set(model, Bensolve.ConeType(), 0)
                end
                optimize!(model)
                @test termination_status(model) == MOI.OPTIMAL
                N = 1:result_count(model)
                @test sort(s .* extreme_directions(model)) ≈ [[-1, 1], [1, 0]]
                results = sort([
                    s * objective_value(model; result = i) => value.(x; result = i) for i in N
                ])
                @test length(results) == 2
                @test first.(results) ≈ [[94, -1], [100, -3]]
                @test last.(results) ≈ [[0, 6], [2, 2]]
                D = [MOI.get(model, MOI.DualObjectiveValue(i)) for i = 1:4]
                for y in [[0.0, -3s], [0.5, 46.5s], [0.25, 22.75s]]
                    @test any(isapprox(y; atol = 1e-8), D)
                end
            end
        end

        function _solve_moi(objective, constraint, set)
            src = MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Float64}())
            x = MOI.add_variables(src, 2)
            MOI.add_constraint.(src, x, MOI.GreaterThan(1.0))
            term(i, j) = MOI.VectorAffineTerm(i, MOI.ScalarAffineTerm(1.0, x[j]))
            f = MOI.VectorAffineFunction([term(i, j) for (i, j) in objective], zeros(2))
            MOI.set(src, MOI.ObjectiveSense(), MOI.MIN_SENSE)
            MOI.set(src, MOI.ObjectiveFunction{typeof(f)}(), f)
            MOI.add_constraint(src, constraint(x), set)
            opt = Bensolve.Optimizer()
            MOI.optimize!(opt, src)
            return opt
        end

        @testset "repeated objective terms" begin
            opt = _solve_moi(
                [(1, 1), (1, 1), (2, 2)],
                x -> MOI.ScalarAffineFunction(MOI.ScalarAffineTerm.(1.0, x), 0.0),
                MOI.GreaterThan(0.0),
            )
            Y = [MOI.get(opt, MOI.ObjectiveValue(i)) for i = 1:MOI.get(opt, MOI.ResultCount())]
            @test Y ≈ [[2, 1]]
            @test sort(extreme_directions(opt)) ≈ [[0, 1], [1, 0]]
        end

        @testset "constraint constants" begin
            @test_throws MOI.ScalarFunctionConstantNotZero _solve_moi(
                [(1, 1), (2, 2)],
                x -> MOI.ScalarAffineFunction(MOI.ScalarAffineTerm.(1.0, x), 5.0),
                MOI.GreaterThan(6.0),
            )
        end
    end

    @testset "max with known vertices" begin
        P = [1.0 0.0; 0.0 1.0]
        B = [1.0 1.0; 1.0 3.0]
        b = [4.0, 6.0]
        Y_true = [[0.0, 2.0], [3.0, 1.0], [4.0, 0.0]]
        model = Model(Bensolve.Optimizer)
        @variable(model, x[1:2] >= 0)
        @constraint(model, B * x .<= b)
        @objective(model, Max, P * x)
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        Y = [objective_value(model; result = i) for i = 1:result_count(model)]
        @test sort(Y) ≈ Y_true
    end
end
