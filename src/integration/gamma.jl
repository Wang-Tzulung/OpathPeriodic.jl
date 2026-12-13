"""
    PeriodicDFHamiltonian(ham::ISDFHamiltonian)

Embed a real Opath Hamiltonian as a single Γ point. Retain the bare one-body
matrix, signed channel weights and scalar offset. This does not interpolate
bands or infer couplings between cells.
"""
function PeriodicDFHamiltonian(ham::ISDFHamiltonian)
    h, scalar = _lrfep_isdf_factor_inputs(ham)
    block = Array{ComplexF64}(undef, ham.M, ham.M, length(ham.lambdas), 1)
    for (a, mode) in enumerate(ham.L_ops)
        block[:, :, a, 1] .= _lrfep_symmetric_isdf_mode(mode, ham.M, 1e-10)
    end
    return PeriodicDFHamiltonian((1, 1, 1), [h], [block], [ham.lambdas], scalar)
end
