function _periodic_spa_marginal(ham, electrons, sector, beta, P, n_paths, seed, order, static_modes)
    bf = _orbital_beta(beta)
    _lrfep_check_sampling(P, n_paths)
    order > 0 || throw(ArgumentError("n_quad must be positive"))
    static_modes >= 0 || throw(ArgumentError("static_modes must be nonnegative"))
    h, inputs, signs, cells, scalar = _periodic_marginal_fields(ham)
    modes, weights = _periodic_marginal_covariance(h, inputs, signs; isolate_charge=true)
    m = size(h, 1)
    charge_energy = 0.0
    retained = Int[]
    for (a, l) in enumerate(modes)
        s = sign(weights[a])
        mul!(h, l, l, -s/2, 1)
        charge = real(tr(l))/m
        if norm(l-charge*I) <= 64eps()*norm(l)
            charge_energy += s*charge^2/2
        else
            push!(retained, a)
        end
    end

    r = min(static_modes, length(retained))
    rule = eigen(SymTridiagonal(zeros(order), sqrt.(Float64.(1:order-1))))
    log_weights = log.(abs2.(rule.vectors[1, :]))
    nodes = CartesianIndices(ntuple(_ -> order, r))
    tau = bf/P
    drift = eigen(Hermitian(h))
    ground = first(drift.values)
    spread = last(drift.values)-ground
    real_fields = any(a -> weights[a] < 0, retained)
    stabilized = real_fields || bf*spread > _LRFEP_UDV_THRESHOLD
    # When every generator commutes, the bridge sums vanish identically
    # and the entire time product reduces to one drift and one field step.
    generators = [h, modes[retained]...]
    commute(a,b) = norm(a*b-b*a) <= 64eps()*norm(a)*norm(b)
    collapsed = all(commute(generators[i],generators[j]) for i in eachindex(generators) for j in 1:i-1)
    steps = collapsed ? 1 : P
    drift_time = bf/steps
    half_blocks = stabilized ? _lrfep_udv_blocks(drift_time*spread/2) : 1
    half = drift.vectors * Diagonal(exp.((-drift_time/(2half_blocks)) .* (drift.values .- ground))) * drift.vectors'
    state = stabilized ? _lrfep_udv_init(m) : nothing
    degrees = sector === nothing ? (0:m) : sector
    rows = sector === nothing ? 2m+1 : 1
    phases, logs = zeros(ComplexF64, rows, n_paths), fill(-Inf, rows, n_paths)
    node_phase, node_log = zeros(ComplexF64, rows), zeros(rows)
    rng = Xoshiro(seed)
    bridge = [zeros(ComplexF64, m, m) for _ in 1:steps]
    static = zeros(ComplexF64, m, m)
    U, scratch = similar(static), similar(static)
    amplitudes = [sqrt(complex(-tau*sign(weights[a]))) for a in retained]
    root_P = sqrt(P)
    node_cdf = cumsum(abs2.(rule.vectors[1, :]))
    node_cdf ./= last(node_cdf)
    final_noise = repeat(root_P .* rule.values, 1, r)
    posterior = repeat(log_weights, 1, r)
    prefix_U = Matrix{ComplexF64}(I, m, m)
    for path in 1:n_paths
        foreach(x -> fill!(x, 0), bridge)
        for (j, a) in enumerate(retained)
            if collapsed
                j > r && axpy!(root_P*amplitudes[j]*randn(rng), modes[a], only(bridge))
                continue
            end
            noise = randn(rng, P)
            if j <= r
                selected = searchsortedfirst(node_cdf, rand(rng))
                noise .+= rule.values[selected]/root_P - sum(noise)/P
                prefix = view(noise, 1:P-1)
                _periodic_spa_completion!(view(final_noise, :, j), view(posterior, :, j),
                    rule.values, log_weights, root_P, sum(prefix))
                noise = prefix
            end
            for p in eachindex(noise)
                axpy!(amplitudes[j]*noise[p], modes[a], bridge[p])
            end
        end
        state === nothing || _lrfep_udv_reset!(state)
        copyto!(prefix_U, Diagonal(ones(m)))
        prefix_offset = 0.0
        for p in 1:steps-1
            prefix_offset += _periodic_spa_slice!(prefix_U, state, bridge[p], half,
                half_blocks, scratch, real_fields)
        end
        for node in nodes
            copyto!(static, last(bridge))
            log_w = 0.0
            for j in 1:r
                k = node[j]
                axpy!(amplitudes[j]*final_noise[k,j], modes[retained[j]], static)
                log_w += posterior[k,j]
            end
            copyto!(U, prefix_U)
            node_state = deepcopy(state)
            offset = prefix_offset + _periodic_spa_slice!(U, node_state, static, half,
                half_blocks, scratch, real_fields)
            coeff = stabilized ? _periodic_spa_coefficients(node_state, degrees, bf*ground) :
                _periodic_af_coefficients(U, nothing, offset, bf*ground, degrees)
            if sector === nothing
                _periodic_total_sectors!(node_phase, node_log, coeff, 0.0, m)
            else
                node_phase[1] = coeff[1][1]*coeff[2][1]
                node_log[1] = coeff[1][2]+coeff[2][2]
            end
            for row in 1:rows
                n = sector === nothing ? row-1 : sum(sector)
                _periodic_marginal_add!(view(phases, :, path), view(logs, :, path), row,
                    node_phase[row], node_log[row]+log_w-bf*(scalar+charge_energy*n^2))
            end
        end
    end
    result = _periodic_trace_result(phases, logs, sector, electrons, cells, bf,
        P, n_paths, seed, stabilized)
    fraction = isempty(retained) ? 0.0 : sum(j -> abs(weights[retained[j]]) *
        (j <= r ? 1-1/steps : 1), eachindex(retained))/sum(abs, weights)
    return (; result..., integrated_modes=length(modes)-length(retained)+r,
        sampled_modes=length(retained)-(steps == 1 ? r : 0), sampled_covariance_fraction=fraction)
end
