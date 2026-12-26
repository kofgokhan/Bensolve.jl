using Test
using Bensolve
using JuMP
using JSON

include("examples/example_utils.jl")

_canonical(img; sign = 1) =
    sort([(v.isvertex, sign .* v.y .+ 0.0, v.x .+ 0.0) for v in values(img)])

function _same_image(img1, img2)
    length(img1) == length(img2) || return false
    return all(zip(img1, img2)) do ((v1, y1, x1), (v2, y2, x2))
        v1 == v2 && isapprox(y1, y2; atol = 1e-8) && isapprox(x1, x2; atol = 1e-8)
    end
end

function _test_against_solution(name, X, Y)
    filename = "examples/$name.vlp"
    _, m, n, q = _extract_problem_info_from_file(filename)
    P = _extract_objective_matrix_from_file(filename, q, n)
    B = _extract_constraint_matrix_from_file(filename, m, n)
    a, b = _extract_row_bounds(filename, m)
    l, u = _extract_col_bounds(filename, n)
    return _test_against_solution(name, P, B, a, b, l, u, X, Y)
end

function _test_against_solution(name, P, B, a, b, l, u, X, Y)
    solution = JSON.parsefile("examples/solutions/$name.json")["upper_image"]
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

const BENSOLVEHEDRA = [(2, 1), (2, 2), (2, 3), (3, 1), (3, 3)]

@testset "Bensolve.jl using *.vlp files" begin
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
        X_true = [Float64.(sol_i["x"]) for sol_i in sol["upper_image"]]
        Y_true = [Float64.(sol_i["y"]) for sol_i in sol["upper_image"]]
        @test sort(X) == sort(X_true)
        @test sort(Y) == sort(Y_true)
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
        _test_against_solution(name, X, Y)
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
        _test_against_solution("bensolvehedron_q$(q)_m$(m)", P, B, a, b, l, u, X, opt_dir .* Y)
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
        @test all(y -> any(isapprox(y; atol = 1e-8), Y), Y_true)
    end
end
