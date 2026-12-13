# Use one DIIS history across all k points. Ground-state RHF supplies the
# commutator and thermal RHF the density difference. When extrapolation
# fails, update the existing density in place by linear damping.
function _periodic_mix!(density, updated, fock, history, errors, residual, space, damping)
    push!(errors, residual)
    push!(history, fock)
    if length(errors) > space
        popfirst!(errors)
        popfirst!(history)
    end
    weights = length(errors) < 2 ? nothing : _sp_diis_weights(errors; regularize=true)
    if isnothing(weights)
        for k in eachindex(density)
            @. density[k] = (1 - damping) * density[k] + damping * updated[k]
        end
        return nothing
    end
    mixed = [zero(d) for d in density]
    for (weight, previous) in zip(weights, history), k in eachindex(density)
        axpy!(weight, previous[k], mixed[k])
    end
    return eigen.(Hermitian.(mixed))
end
