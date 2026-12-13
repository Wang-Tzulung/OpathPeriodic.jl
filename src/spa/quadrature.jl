# All number coefficients share one Hessenberg reduction of the cyclic
# product D*T*Q. Preserve the logarithmic scales before converting to floats.
function _periodic_spa_coefficients(state, degrees, beta_shift)
    Q = something(state.Q_wide, state.Q)
    log_d, T = state.log_d, state.T
    lo, hi = extrema(log_d)
    center = lo/2 + hi/2
    qlo, qhi = _lrfep_component_exponents(Q)
    tlo, thi = _lrfep_component_exponents(T)
    spread = ceil(Int, (hi-lo)/log(2.0)) + qhi-qlo + thi-tlo
    bits = max(256, maximum(_lrfep_complex_precision, T), 64+length(log_d)*(spread+53))
    return _lrfep_with_precision(bits) do
        scales = exp.(BigFloat.(log_d) .- center)
        cyclic = scales .* (T * Matrix{Complex{BigFloat}}(Q))
        coeff = _lrfep_hessenberg_coefficients(_lrfep_balance!(cyclic), BigFloat)
        [(ComplexF64(sign(coeff[n+1])), Float64(log(abs(coeff[n+1])) + n*(center-beta_shift)))
            for n in degrees]
    end
end

# Update one slice of the ordered one-body product, keeping any removed
# scalar normalization in the caller's logarithmic offset.
function _periodic_spa_slice!(U, state, field, half, half_blocks, scratch, real_fields)
    if state !== nothing
        blocks = real_fields ? _lrfep_udv_blocks(opnorm(field + field', Inf)) : 1
        _periodic_stabilized_product!(state, half, half_blocks, scratch)
        _periodic_stabilized_product!(state, exp(field/blocks), blocks, scratch)
        _periodic_stabilized_product!(state, half, half_blocks, scratch)
        return 0.0
    end
    mul!(scratch, half, U)
    mul!(U, exp(field), scratch)
    mul!(scratch, half, U)
    copyto!(U, scratch)
    return _lrfep_rescale!(U)
end

# Posterior node probabilities and final slice coordinates conditional on the
# observed sum of the first P-1 slices. Tensor quadrature factorizes by mode.
function _periodic_spa_completion!(final, posterior, nodes, log_weights, root_P, prefix_sum)
    for k in eachindex(nodes)
        final[k] = root_P*nodes[k] - prefix_sum
        posterior[k] = log_weights[k] + (nodes[k]^2 - final[k]^2)/2
    end
    peak = maximum(posterior)
    posterior .-= peak + log(sum(x -> exp(x-peak), posterior))
end
