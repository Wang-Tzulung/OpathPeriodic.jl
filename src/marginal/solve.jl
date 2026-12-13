function _run_periodic_thermal_marginal(ham, electrons, sector, beta, P, n_paths, seed, sampled_modes)
    bf = _orbital_beta(beta)
    _lrfep_check_sampling(P, n_paths)
    sampled_modes >= 0 || throw(ArgumentError("sampled_modes must be nonnegative"))
    orbitals = ham isa PeriodicDFHamiltonian ? length(ham.h1)*size(first(ham.h1), 1) : ham.M
    orbitals <= 12 || throw(ArgumentError("marginal sampling supports up to twelve spatial orbitals"))
    h, modes, signs, cells, scalar = _periodic_marginal_fields(ham)
    modes, weights = _periodic_marginal_covariance(h, modes, signs)
    signs = sign.(weights)
    r = min(sampled_modes, length(modes))
    integrated = length(modes)-r
    for (l, s) in zip(modes, signs)
        mul!(h, l, l, -s/2, 1)
    end

    m = size(h, 1)
    rows = sector === nothing ? 2m+1 : 1
    sectors = sector === nothing ? [(a,b) for a in 0:m for b in a:m] : (sector,)
    function needs_probes((a, b))
        binomial(m,a)*binomial(m,b) <= 256 && return false
        up, down = _periodic_marginal_spin_basis(m,a), _periodic_marginal_spin_basis(m,b)
        return any(block -> length(block)>256, _periodic_momentum_blocks(ham, (), up, down))
    end
    observations = m > 6 && iszero(r) && any(needs_probes, sectors) ? 24 : n_paths
    phases, logs = zeros(ComplexF64, rows, observations), fill(-Inf, rows, observations)
    for (a, b) in sectors
        row = sector === nothing ? a+b+1 : 1
        multiplicity = sector === nothing && a != b ? 2 : 1
        if m > 6
            _periodic_block_paths!(view(phases, row, :), view(logs, row, :), ham, h, modes,
                signs, integrated, a, b, bf, scalar, multiplicity, P, seed)
            continue
        end
        background, fields, correction = _periodic_marginal_sector(h, modes, signs, integrated, a, b, bf)
        # Every number sector uses common Gaussian draws, preserving their
        # sample covariance in the grand-trace standard error.
        _periodic_marginal_paths!(view(phases, row, :), view(logs, row, :),
            background, fields, signs[integrated+1:end], scalar+correction, multiplicity, bf, P, seed)
    end
    result = _periodic_trace_result(phases, logs, sector, electrons, cells, bf,
        P, n_paths, seed, false)
    covariance_fraction = iszero(r) ? 0.0 : sum(abs, weights[integrated+1:end])/sum(abs, weights)
    return (; result...,
        integrated_modes=integrated, sampled_modes=r, sampled_covariance_fraction=covariance_fraction)
end
