function _periodic_density(orbitals, nocc)
    occupied = view(orbitals.vectors, :, 1:nocc)
    return occupied * occupied'
end

function _periodic_hf(ham, nocc, max_iter, tol, damping, diis_space)
    nk = length(ham.h1)
    density = [_periodic_density(eigen(Hermitian(h)), nocc) for h in ham.h1]
    fock_history = Vector{Matrix{ComplexF64}}[]
    errors = Vector{ComplexF64}[]
    residual = Inf
    for iteration in 1:max_iter
        fock = _periodic_fock(ham, density)
        eig = [eigen(Hermitian(f)) for f in fock]
        updated = [_periodic_density(e, nocc) for e in eig]
        residual = maximum(norm(updated[k] - density[k]) for k in 1:nk)
        if residual <= tol
            energy = _periodic_rhf_energy(ham, density, fock)
            gap = nocc == 0 || nocc == size(first(fock), 1) ? Inf :
                minimum(e.values[nocc + 1] for e in eig) - maximum(e.values[nocc] for e in eig)
            return (; energy, band_gap=gap, iterations=iteration, residual,
                coefficients=[e.vectors for e in eig], orbital_energies=[e.values for e in eig])
        end
        commutator = vcat((vec(fock[k] * density[k] - density[k] * fock[k]) for k in 1:nk)...)
        mixed = _periodic_mix!(density, updated, fock, fock_history, errors,
            commutator, diis_space, damping)
        if !isnothing(mixed)
            density = [_periodic_density(e, nocc) for e in mixed]
        end
    end
    error("periodic RHF did not converge in $max_iter iterations (density residual $residual)")
end
