function _periodic_marginal_field!(state, scratch, row_scales, field, amplitude)
    mul!(scratch, field.vectors', state)
    row_scales .= exp.(amplitude .* field.values)
    scratch .*= row_scales
    mul!(state, field.vectors, scratch)
    return nothing
end

function _periodic_marginal_path!(state, scratch, row_scales, rng, body, fields, amplitudes, slices)
    fill!(state, 0)
    for j in axes(state, 1)
        state[j, j] = 1
    end
    offset = 0.0
    r = length(fields)
    if r == 1
        # Stay in the field eigenbasis through every slice.
        for _ in 1:slices
            mul!(scratch, body, state)
            row_scales .= exp.((amplitudes[1]*randn(rng)) .* fields[1].values)
            @. state = scratch * row_scales
            offset += _lrfep_rescale!(state)
        end
    else
        half = amplitudes ./ sqrt(2)
        for _ in 1:slices
            mul!(scratch, body, state)
            copyto!(state, scratch)
            for j in 1:r-1
                _periodic_marginal_field!(state, scratch, row_scales, fields[j], half[j]*randn(rng))
            end
            _periodic_marginal_field!(state, scratch, row_scales, fields[r], amplitudes[r]*randn(rng))
            for j in (r-1):-1:1
                _periodic_marginal_field!(state, scratch, row_scales, fields[j], half[j]*randn(rng))
            end
            offset += _lrfep_rescale!(state)
        end
    end
    return tr(state), offset
end

function _periodic_marginal_add!(phases, logs, i, phase, log_weight)
    offset = max(logs[i], log_weight)
    isfinite(offset) || return
    z = phases[i]*exp(logs[i]-offset) + phase*exp(log_weight-offset)
    phases[i], logs[i] = sign(z), log(abs(z))+offset
    return nothing
end

function _periodic_marginal_paths!(phases, logs, background, fields, signs, scalar,
    multiplicity, beta, P, seed)
    ground = first(background.values)
    base = log(multiplicity) - beta*(scalar+ground)
    if isempty(fields)
        log_weight = base + log(sum(exp.((-beta) .* (background.values .- ground))))
        for i in eachindex(logs)
            _periodic_marginal_add!(phases, logs, i, one(ComplexF64), log_weight)
        end
        return nothing
    end

    tau = beta/P
    vectors = length(fields) == 1 ? only(fields).vectors' * background.vectors : background.vectors
    body = vectors * Diagonal(exp.((-tau) .* (background.values .- ground))) * vectors'
    amplitudes = sqrt.(complex.((-tau) .* signs))
    state, scratch = similar(body), similar(body)
    row_scales = similar(state, size(state, 1))
    rng = Xoshiro(seed)
    for i in eachindex(phases)
        z, offset = _periodic_marginal_path!(state, scratch, row_scales, rng, body, fields, amplitudes, P)
        _periodic_marginal_add!(phases, logs, i, sign(z), log(abs(z))+offset+base)
    end
    return nothing
end
