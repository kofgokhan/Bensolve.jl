# `vlp_init` accepts these files, but GLPK then aborts Julia.
function _check_coefficients(ptr::Ptr{list2d})
    A_ext = unsafe_load(ptr)
    entries = Set{Tuple{Int,Int}}()
    for k = 1:A_ext.size
        i, j = unsafe_load(A_ext.idx1, k), unsafe_load(A_ext.idx2, k)
        i == 0 && return "fewer coefficients than declared in the problem line"
        (i, j) in entries && return "duplicate coefficient"
        push!(entries, (i, j))
    end
    return
end

function solve(filename)
    vlp, opt = _get_default_vlp(), _get_default_opt()
    if _log_c_output(() -> vlp_init(filename, vlp, opt)) != 0
        # vlp_init may have allocated part of the problem before failing.
        vlp_free(vlp)
        return VLP_INPUTERROR, _empty_image(), _empty_image(), 0.0
    end
    message = _check_coefficients(vlp[].A_ext)
    if message !== nothing
        vlp_free(vlp)
        @error "Bensolve: Error while reading $filename: $message"
        return VLP_INPUTERROR, _empty_image(), _empty_image(), 0.0
    end
    # The problem data was malloc'ed by vlp_init, so _solve! frees it.
    return _solve!(vlp, opt, filename; owns_vlp = true)
end
