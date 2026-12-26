using Bensolve
using LinearAlgebra
using SparseArrays

function _extract_problem_info_from_file(filename)
    open(filename) do f
        for line in eachline(f)
            desc, _, data... = split(strip(line))
            if desc == "p"
                sense, vlp... = data
                opt_dir = lowercase(sense) == "min" ? 1 : -1
                m, n, nz, q, nzobj, cone... = something.(tryparse.(Int, vlp), vlp)
                if !isempty(cone)
                    cone_type, n_gen, nz_gen = cone
                    return opt_dir, m, n, q, cone_type, n_gen
                end
                return opt_dir, m, n, q
            end
        end
    end
end

function _extract_matrix_from_file(filename, designator, nrows, ncols)
    matrix = open(filename) do f
        I = Int[]
        J = Int[]
        V = Float64[]
        for line in eachline(f)
            desc, data... = split(line)
            if desc == designator
                i, j, v = parse.(Float64, data)
                if j > 0
                    push!(I, i)
                    push!(J, j)
                    push!(V, v)
                end
            end
        end
        sparse(I, J, V, nrows, ncols)
    end
    return matrix
end

function _bound_from_desc(typ, bound)
    if typ == "l"
        return (only(bound), Inf)
    elseif typ == "u"
        return (-Inf, only(bound))
    elseif typ == "f"
        return (-Inf, Inf)
    elseif typ == "d"
        return bound
    else
        return (only(bound), only(bound))
    end
end

function _extract_bounds(filename, designator, s)
    l = fill(-Inf, s)
    u = fill(Inf, s)
    open(filename) do f
        for line in eachline(f)
            desc, data... = split(strip(line))
            if desc == designator
                index, typ, bound... = data
                i = parse(Int, index)
                l[i], u[i] = _bound_from_desc(typ, tryparse.(Float64, bound))
            end
        end
    end
    return l, u
end

function _extract_duality_vec(filename, s)
    c = fill(1.0, s)
    open(filename) do f
        for line in eachline(f)
            desc, data... = split(strip(line))
            if desc == "k"
                i, j, v = parse.([Int, Int, Float64], data)
                if j == 0
                    c[i] = v
                end
            end
        end
    end
    return c
end

_extract_objective_matrix_from_file(filename, nrows, ncols) =
    _extract_matrix_from_file(filename, "o", nrows, ncols)
_extract_constraint_matrix_from_file(filename, nrows, ncols) =
    _extract_matrix_from_file(filename, "a", nrows, ncols)
_extract_generator_matrix_from_file(filename, nrows, ncols) =
    _extract_matrix_from_file(filename, "k", nrows, ncols)

_extract_row_bounds(filename, s) = _extract_bounds(filename, "i", s)
_extract_col_bounds(filename, s) = _extract_bounds(filename, "j", s)

function _bensolvehedron(q, m)
    k = q + 2 * m
    n = k^q
    P = [digits(j - 1; base = k, pad = q)[q-i+1] - (k - 1) / 2 for i = 1:q, j = 1:n]
    B = sparse(1.0 * I, n, n)
    return P, B, zeros(n), ones(n), fill(-Inf, n), fill(Inf, n)
end

function _vlp_bound(lb, ub)
    lb == ub && return "s $lb"
    isinf(lb) && isinf(ub) && return "f"
    isinf(lb) && return "u $ub"
    isinf(ub) && return "l $lb"
    return "d $lb $ub"
end

function _write_vlp(filename, P, B, a, b, l, u, opt_dir)
    m, n, q = size(B)..., size(P, 1)
    I_B, J_B, V_B = findnz(dropzeros(sparse(B)))
    I_P, J_P, V_P = findnz(dropzeros(sparse(P)))
    sense = opt_dir == 1 ? "min" : "max"
    open(filename, "w") do f
        println(f, "p vlp $sense $m $n $(length(V_B)) $q $(length(V_P))")
        foreach((i, j, v) -> println(f, "a $i $j $v"), I_B, J_B, V_B)
        foreach((i, j, v) -> println(f, "o $i $j $v"), I_P, J_P, V_P)
        foreach(i -> println(f, "i $i ", _vlp_bound(a[i], b[i])), 1:m)
        foreach(j -> println(f, "j $j ", _vlp_bound(l[j], u[j])), 1:n)
        println(f, "e")
    end
end
