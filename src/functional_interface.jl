function _matrix2list2d(
    I::AbstractVector{Int}, 
    J::AbstractVector{Int}, 
    V::AbstractVector{<:Real}, 
)
    idx1 = lp_idx.(I)
    idx2 = lp_idx.(J)
    data = Cdouble.(V)

    l2d = list2d(Csize_t(length(data)), pointer(idx1), pointer(idx2), pointer(data))

    return l2d, (idx1, idx2, data)
end

function _vecs2boundlist(lb::AbstractVector{<:Real}, ub::AbstractVector{<:Real})
    @assert length(lb) == length(ub)
    dim = length(lb)

    idx = lp_idx.(1:dim)
    lb_ = zeros(Cdouble, dim)
    ub_ = zeros(Cdouble, dim)
    typ_ = Cchar.(fill('d', dim))
    for i = 1:dim
        if isinf(lb[i]) && isinf(ub[i])
            typ_[i] = 'f'
        elseif isinf(lb[i])
            typ_[i] = 'u'
            ub_[i] = ub[i]
        elseif isinf(ub[i])
            typ_[i] = 'l'
            lb_[i] = lb[i]
        elseif lb[i] == ub[i]
            typ_[i] = 's'
            lb_[i] = lb[i]
            ub_[i] = ub[i]
        else
            typ_[i] = 'd'
            lb_[i] = lb[i]
            ub_[i] = ub[i]
        end
    end

    bounds = boundlist(lp_idx(dim), pointer(idx), pointer(lb_), pointer(ub_), pointer(typ_))

    return bounds, (idx, lb_, ub_, typ_)
end

function _build_A_ext(P::AbstractMatrix{<:Real}, B::AbstractMatrix{<:Real})
    m, n, q = size(B)..., size(P, 1)
    I_B, J_B, V_B = findnz(dropzeros(sparse(B)))
    I_P, J_P, V_P = findnz(dropzeros(sparse(P)))
    I = vcat(I_B, I_P .+ m, (m+1):(m+q))
    J = vcat(J_B, J_P, (n+1):(n+q))
    V = vcat(V_B, -V_P, ones(q))
    l2d, l2d_ref = _matrix2list2d(I, J, V)
    return l2d, l2d_ref, length(V_B), length(V_P)
end

function _check_size(name, actual, expected)
    actual == expected ||
        throw(DimensionMismatch("$name has size $actual, but it should be $expected"))
    return
end

function _check_bounds(name, bounds, invalid)
    any(x -> isnan(x) || x == invalid, bounds) &&
        throw(ArgumentError("$name must not contain NaN or $invalid"))
    return
end

function _check_input(P, B, a, b, l, s, opt_dir)
    m, n = size(B)
    q = size(P, 1)
    q >= 1 || throw(ArgumentError("P must have at least one row (objective)"))
    _check_size("P", size(P), (q, n))
    _check_size("a", size(a), (m,))
    _check_size("b", size(b), (m,))
    _check_size("l", size(l), (n,))
    _check_size("s", size(s), (n,))
    all(isfinite, P) || throw(ArgumentError("P must be finite"))
    all(isfinite, B) || throw(ArgumentError("B must be finite"))
    _check_bounds("a", a, Inf)
    _check_bounds("b", b, -Inf)
    _check_bounds("l", l, Inf)
    _check_bounds("s", s, -Inf)
    opt_dir in (1, -1) ||
        throw(ArgumentError("opt_dir must be 1 (min) or -1 (max), not $opt_dir"))
    return
end

function _check_cone(generator_matrix, duality_vector, ctype, q)
    Int(ctype) in (Int(CONE), Int(DUALCONE)) || throw(
        ArgumentError(
            "the cone type must be CONE (0) or DUALCONE (1) if an ordering cone is given",
        ),
    )
    _check_size("the generator matrix", size(generator_matrix), (q, size(generator_matrix, 2)))
    _check_size("the duality vector", size(duality_vector), (q,))
    all(isfinite, generator_matrix) ||
        throw(ArgumentError("the generator matrix must be finite"))
    all(isfinite, duality_vector) ||
        throw(ArgumentError("the duality vector must be finite"))
    return
end

function vlp_solve(
    P::AbstractMatrix{<:Real},
    B::AbstractMatrix{<:Real},
    a::AbstractVector{<:Real},
    b::AbstractVector{<:Real},
    l::AbstractVector{<:Real},
    s::AbstractVector{<:Real},
    generator_matrix::AbstractMatrix{<:Real},
    duality_vector::AbstractVector{<:Real},
    opt_dir::Int = 1,
    ctype::Union{Int,cone_gen_type} = DEFAULT,
)
    _check_input(P, B, a, b, l, s, opt_dir)
    _check_cone(generator_matrix, duality_vector, ctype, size(P, 1))

    # Getting the dimensions.
    m, n, q = size(B)..., size(P, 1)

    # Building A_ext for vlptype
    l2d, l2d_ref, nz, nzobj = _build_A_ext(P, B)

    # Building the rows and cols for vlptype
    rows, row_refs = _vecs2boundlist(a, b)
    cols, col_refs = _vecs2boundlist(l, s)

    n_gen = size(generator_matrix, 2)

    cone_gen = cone_gen_type(Int(ctype))

    # Owned Cdouble buffers: C reads these via raw pointers, so they must be
    # Float64 and kept alive (GC.@preserve below) for the whole solve.
    gen::Vector{Cdouble} = Cdouble.(vec(permutedims(generator_matrix)))
    c::Vector{Cdouble} = Cdouble.(duality_vector)

    # Get a default opttype
    opt = _get_default_opt()

    GC.@preserve l2d l2d_ref rows row_refs cols col_refs gen c begin
        gen_ptr = pointer(gen)
        c_ptr = pointer(c)
        # Build the problem
        vlp = vlptype(
            pointer_from_objref(l2d),
            pointer_from_objref(rows),
            pointer_from_objref(cols),
            opt_dir,
            cone_gen,
            gen_ptr,
            c_ptr,
            nz,
            nzobj,
            n,
            m,
            q,
            n_gen,
        )
        # The problem data is owned by Julia (preserved above): C must not free it.
        return _solve!(Ref(vlp), opt, ""; owns_vlp = false)
    end
end

function molp_solve(
    P::AbstractMatrix{<:Real},
    B::AbstractMatrix{<:Real},
    a::AbstractVector{<:Real},
    b::AbstractVector{<:Real},
    l::AbstractVector{<:Real},
    s::AbstractVector{<:Real},
    opt_dir::Int = 1;
)
    _check_input(P, B, a, b, l, s, opt_dir)

    # Getting the dimensions.
    m, n, q = size(B)..., size(P, 1)

    # Building A_ext for vlptype
    l2d, l2d_ref, nz, nzobj = _build_A_ext(P, B)

    # Building the rows and cols for vlptype
    rows, row_refs = _vecs2boundlist(a, b)
    cols, col_refs = _vecs2boundlist(l, s)

    # Get a default opttype
    opt = _get_default_opt()

    GC.@preserve l2d l2d_ref rows row_refs cols col_refs begin
        # Build the problem
        vlp = vlptype(
            pointer_from_objref(l2d),
            pointer_from_objref(rows),
            pointer_from_objref(cols),
            opt_dir,
            DEFAULT,
            C_NULL,
            C_NULL,
            nz,
            nzobj,
            n,
            m,
            q,
            0,
        )
        # The problem data is owned by Julia (preserved above): C must not free it.
        return _solve!(Ref(vlp), opt, ""; owns_vlp = false)
    end
end
