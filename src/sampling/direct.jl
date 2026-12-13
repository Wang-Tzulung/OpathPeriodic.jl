function _run_periodic_thermal(ham, electrons, sector, beta, P, n_paths, seed)
    bf = _orbital_beta(beta)
    _lrfep_check_sampling(P, n_paths)
    data = _periodic_thermal_field_data(ham, electrons, bf)
    m = size(data.one_body, 1)
    eig = eigen(Hermitian(data.one_body))
    spread = last(eig.values)-first(eig.values)
    stabilized = data.real_fields || bf*spread > _LRFEP_UDV_THRESHOLD
    tau = bf/P
    half_blocks = stabilized ? _lrfep_udv_blocks(tau*spread/2) : 1
    half_exponents = exp.((-tau/(2half_blocks)) .* (eig.values .- first(eig.values)))
    half_step = eig.vectors * Diagonal(half_exponents) * eig.vectors'
    config = (; data.field!, data.real_fields, half_step, half_blocks)
    propagator = zeros(ComplexF64, m, m)
    scratch, field = similar(propagator), similar(propagator)
    draws = zeros(data.field_count)
    state = stabilized ? _lrfep_udv_init(m) : nothing
    rng = Xoshiro(seed)
    rows = sector === nothing ? 2m+1 : 1
    phases = Matrix{ComplexF64}(undef, rows, n_paths)
    logs = Matrix{Float64}(undef, rows, n_paths)
    degrees = sector === nothing ? (0:m) : sector
    for path in 1:n_paths
        offset, scalar = _periodic_thermal_path!(config, rng, propagator, scratch, field, draws, state, P, sqrt(tau))
        coeff = _periodic_af_coefficients(propagator, state, offset, bf*first(eig.values), degrees)
        if sector === nothing
            _periodic_total_sectors!(view(phases, :, path), view(logs, :, path), coeff, scalar, m)
        else
            phases[path] = coeff[1][1]*coeff[2][1]*cis(imag(scalar))
            logs[path] = coeff[1][2]+coeff[2][2]+real(scalar)
        end
    end
    return _periodic_trace_result(phases, logs, sector, electrons, data.cells, bf,
        P, n_paths, seed, stabilized; scalar=data.scalar)
end
