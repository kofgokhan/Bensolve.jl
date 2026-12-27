function _get_default_opt()
    opt = Ref(
        opttype(
            0,
            0,
            ntuple(_ -> Cchar(0), 256),
            PRE_IMG_OFF,
            FORMAT_AUTO,
            PRIMAL_SIMPLEX,
            LP_METHOD_AUTO,
            LP_METHOD_AUTO,
            DEFAULT_MESSAGE_LEVEL,
            DEFAULT_LP_MESSAGE_LEVEL,
            PRIMAL_BENSON,
            PRIMAL_BENSON,
            DEFAULT_EPS_PHASE0,
            DEFAULT_EPS_PHASE1,
            DEFAULT_EPS_BENSON_PHASE1,
            DEFAULT_EPS_BENSON_PHASE2,
        ),
    )
    set_default_opt(opt)
    return opt
end

function _get_default_vlp()
    vlp = Ref(
        vlptype(
            Ptr{list2d}(C_NULL),          # A_ext
            Ptr{boundlist}(C_NULL),       # rows
            Ptr{boundlist}(C_NULL),       # cols
            0,                            # optdir
            CONE,                         # cone_gen
            Ptr{Cdouble}(C_NULL),         # gen
            Ptr{Cdouble}(C_NULL),         # c
            Clong(0),                     # nz
            Clong(0),                     # nzobj
            lp_idx(0),                    # n
            lp_idx(0),                    # m
            lp_idx(0),                    # q
            lp_idx(0),                     # n_gen
        ),
    )
    return vlp
end

function _get_default_sol()
    return Ref(
        soltype(
            0,  # m
            0,  # n
            0,  # q
            0,  # o
            0,  # p
            0,  # r
            0,  # h
            Ptr{Cdouble}(C_NULL),  # eta
            Ptr{Cdouble}(C_NULL),  # Y
            Ptr{Cdouble}(C_NULL),  # Z
            Ptr{Cdouble}(C_NULL),  # c
            Ptr{Cdouble}(C_NULL),  # R
            Ptr{Cdouble}(C_NULL),  # H
            VLP_NOSTATUS,          # status (assuming sol_status_type is an enum or primitive)
            C_DIR_POS,             # c_dir (same assumption)
            Csize_t(0),            # pp
            Csize_t(0),            # dd
            Csize_t(0),            # pp_dir
            Csize_t(0),             # dd_dir
        ),
    )
end

_empty_image() = Dict{Int,_Solution}()

# Read one image (`_img_*.sol`); `X` holds the preimage of each element and
# `neighbors` maps a 0-based solution id to its adjacency/incidence list.
function _read_image(img_file, X, neighbors)
    image = _empty_image()
    for (i, (line, x)) in enumerate(zip(eachline(img_file), X))
        id = i - 1
        isvertex, y... = parse.(Float64, split(line))
        image[id] = _Solution(id, x, y, neighbors[id], isvertex == 1)
    end
    return image
end

# Bensolve prints its error messages to the C stdout: log them in Julia instead.
function _log_c_output(f)
    return mktemp() do path, io
        Libc.flush_cstdio()
        ret = redirect_stdout(io) do
            ret = f()
            Libc.flush_cstdio()
            return ret
        end
        close(io)
        message = strip(read(path, String))
        if ret != 0
            @error "Bensolve: $message"
        elseif !isempty(message)
            @warn "Bensolve: $message"
        end
        return ret
    end
end

function _has_contradicting_bounds(ptr::Ptr{boundlist})
    bounds = unsafe_load(ptr)
    return any(1:bounds.size) do i
        return unsafe_load(bounds.type, i) == Cchar('d') &&
               unsafe_load(bounds.lb, i) > unsafe_load(bounds.ub, i)
    end
end

function _solve!(vlp, opt, filename::AbstractString; owns_vlp::Bool)
    sol = _get_default_sol()
    lp_initialized = false
    try
        return mktempdir("."; prefix = "jl_Bensolve_") do tmp
            # Set output location
            set_opt(opt, 7, ["./bensolve", filename, "-s", "--output_filename", tmp * "/", "--message_level", "0"])
            if _log_c_output(() -> sol_init(sol, vlp, opt)) != 0
                return VLP_INPUTERROR, _empty_image(), _empty_image(), 0.0
            end
            if any(_has_contradicting_bounds, (vlp[].rows, vlp[].cols))
                return VLP_INFEASIBLE, _empty_image(), _empty_image(), 0.0
            end
            lp_init(vlp)
            lp_initialized = true
            # The return value of `alg` carries no more information than `sol[].status`.
            elapsed_time = @elapsed alg(sol, vlp, opt)
            status = sol[].status
            upper_img, lower_img = _empty_image(), _empty_image()
            if status == VLP_OPTIMAL
                adj = _load_adj_inc_info(tmp * "/_adj_p.sol")
                inc = _load_adj_inc_info(tmp * "/_inc_p.sol")
                X = [parse.(Float64, split(l)) for l in eachline(tmp * "/_pre_img_p.sol")]
                upper_img = _read_image(tmp * "/_img_p.sol", X, adj)
                # Bensolve 2.1.0 can return wrong dual solutions (`_pre_img_d.sol`).
                lower_img = _read_image(tmp * "/_img_d.sol", Iterators.repeated(Float64[]), inc)
            end
            return status, upper_img, lower_img, elapsed_time
        end
    finally
        if lp_initialized
            lp_free(Csize_t(0))
        end
        sol_free(sol)
        if owns_vlp
            vlp_free(vlp)
        end
    end
end
