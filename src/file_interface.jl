function solve(filename)
    vlp, opt = _get_default_vlp(), _get_default_opt()
    if vlp_init(filename, vlp, opt) != 0
        # vlp_init may have allocated part of the problem before failing.
        vlp_free(vlp)
        return VLP_INPUTERROR, _empty_image(), _empty_image(), 0.0
    end
    # The problem data was malloc'ed by vlp_init, so _solve! frees it.
    return _solve!(vlp, opt, filename; owns_vlp = true)
end
