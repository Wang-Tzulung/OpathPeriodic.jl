function _periodic_thermal_path!(config, rng, propagator, scratch, field, draws, state, P, shift_factor)
    fill!(propagator, 0)
    for i in axes(propagator, 1)
        propagator[i, i] = 1
    end
    state === nothing || _lrfep_udv_reset!(state)
    offset = 0.0
    scalar = zero(ComplexF64)
    for _ in 1:P
        randn!(rng, draws)
        scalar += config.field!(field, draws, shift_factor)
        if state === nothing
            mul!(scratch, config.half_step, propagator)
            mul!(propagator, exp(field), scratch)
            mul!(scratch, config.half_step, propagator)
            copyto!(propagator, scratch)
            offset += _lrfep_rescale!(propagator)
        else
            _periodic_stabilized_product!(state, config.half_step, config.half_blocks, scratch)
            # The Hermitian part bounds the singular-value spread per field step.
            spread = config.real_fields ? opnorm(field + field', Inf) : 0.0
            field_blocks = _lrfep_udv_blocks(spread)
            _periodic_stabilized_product!(state, exp(field / field_blocks), field_blocks, scratch)
            _periodic_stabilized_product!(state, config.half_step, config.half_blocks, scratch)
        end
    end
    return offset, scalar
end

function _periodic_stabilized_product!(state, operator, repeats, scratch)
    for _ in 1:repeats
        mul!(scratch, operator, state.Q)
        copyto!(state.Q, scratch)
        _lrfep_udv_qr!(state)
    end
    return nothing
end

function _periodic_af_coefficients(propagator, state, logarithmic_scale, beta_shift, degrees)
    if state === nothing
        coefficients = lrfep_hessenberg_elem_sym(propagator)
        return [begin
            c = coefficients[n+1]
            (sign(c), log(abs(c)) + n*(logarithmic_scale-beta_shift))
        end for n in degrees]
    end
    return [begin
        phase, logabs = _lrfep_udv_elem_sym_log(state, n)
        (phase, logabs-n*beta_shift)
    end for n in degrees]
end

function _periodic_total_sectors!(phases, logs, coefficients, field_scalar, m)
    for n in 0:2m
        spins = max(0,n-m):min(n,m)
        offset = maximum(i -> coefficients[i+1][2] + coefficients[n-i+1][2], spins)
        if isfinite(offset)
            sum_sector = sum(spins) do i
                (p, a), (q, b) = coefficients[i+1], coefficients[n-i+1]
                p*q*exp(a+b-offset)
            end
        else
            sum_sector = 0.0 + 0.0im
        end
        phases[n+1] = sign(sum_sector) * cis(imag(field_scalar))
        logs[n+1] = log(abs(sum_sector)) + offset + real(field_scalar)
    end
end
