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

_empty_image() = Dict{_SolutionIndex,_Solution}()

# Read one image (`_img_*.sol`) with its preimage (`_pre_img_*.sol`); `neighbors`
# maps a 0-based solution id to its adjacency/incidence list.
function _read_image(img_file, pre_img_file, neighbors)
    image = _empty_image()
    open(img_file) do f_img
        open(pre_img_file) do f_pre_img
            for (i, (line_img, line_pre_img)) in
                enumerate(zip(eachline(f_img), eachline(f_pre_img)))
                id = i - 1
                isvertex, y... = parse.(Float64, split(line_img))
                x = parse.(Float64, split(line_pre_img))
                image[_SolutionIndex(id)] = _Solution(id, x, y, neighbors[id], isvertex == 1)
            end
        end
    end
    return image
end

function _solve!(vlp, opt, filename::AbstractString; owns_vlp::Bool)
    sol = _get_default_sol()
    lp_initialized = false
    try
        return mktempdir("."; prefix = "jl_Bensolve_") do tmp
            # Set output location
            set_opt(opt, 7, ["./bensolve", filename, "-s", "--output_filename", tmp * "/", "--message_level", "0"])
            if sol_init(sol, vlp, opt) != 0
                return VLP_INPUTERROR, _empty_image(), _empty_image(), 0.0
            end
            lp_init(vlp)
            lp_initialized = true
            elapsed_time = @elapsed ret = alg(sol, vlp, opt) # need to handle when ret != 0
            if ret > 0
                num = lp_get_num(Csize_t(0))
                write_log_file(vlp, sol, opt, Cdouble(elapsed_time), num)
                display_info(opt, Cdouble(elapsed_time), num)
            end
            status = sol[].status
            upper_img, lower_img = _empty_image(), _empty_image()
            if status == VLP_OPTIMAL
                adj = _load_adj_inc_info(tmp * "/_adj_p.sol")
                inc = _load_adj_inc_info(tmp * "/_inc_p.sol")
                upper_img = _read_image(tmp * "/_img_p.sol", tmp * "/_pre_img_p.sol", adj)
                lower_img = _read_image(tmp * "/_img_d.sol", tmp * "/_pre_img_d.sol", inc)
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
