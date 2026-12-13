# A common chemical potential fills the entire mesh. Aluminium needs a
# fractional number per spin and k even at an odd valence electron count.
function _periodic_fermi(eigs, electrons, beta)
    nk = length(eigs)
    m = length(first(eigs).values)
    target = electrons * nk / 2
    values = [e.values for e in eigs]
    low = minimum(first, values)
    high = maximum(last, values)
    if target == 0 || target == m * nk
        occ = [fill(Float64(target != 0), m) for _ in 1:nk]
        return occ, target == 0 ? -Inf : Inf, 0.0
    end
    low -= 72 / beta
    high += 72 / beta
    mu = 0.5 * (low + high)
    for _ in 1:90
        mu = low / 2 + high / 2
        population = sum(_sp_fermi_occ(e - mu, beta) for band in values for e in band)
        abs(population - target) <= 5e-14 * nk && break
        if population < target
            low = mu
        else
            high = mu
        end
    end
    occ = [map(e -> _sp_fermi_occ(e - mu, beta), band) for band in values]
    entropy = -sum((f * log(f) + (1-f) * log1p(-f) for band in occ for f in band if 0 < f < 1);
        init=0.0) * (2 / nk)
    return occ, mu, entropy
end

function _periodic_fermi_density(eigs, occupations)
    return [e.vectors * Diagonal(f) * e.vectors' for (e, f) in zip(eigs, occupations)]
end

function _periodic_thermal_reference(ham, electrons, beta, max_iter, tol, damping, diis_space)
    eigs = eigen.(Hermitian.(ham.h1))
    occupations, _, _ = _periodic_fermi(eigs, electrons, beta)
    density = _periodic_fermi_density(eigs, occupations)
    fock_history = Vector{Matrix{ComplexF64}}[]
    errors = Vector{ComplexF64}[]
    residual = Inf
    for iteration in 1:max_iter
        fock = _periodic_fock(ham, density)
        eigs = eigen.(Hermitian.(fock))
        occupations, mu, entropy = _periodic_fermi(eigs, electrons, beta)
        updated = _periodic_fermi_density(eigs, occupations)
        residual = maximum(norm(d - u) for (d, u) in zip(density, updated))
        if residual <= tol
            energy = _periodic_rhf_energy(ham, updated, _periodic_fock(ham, updated))
            return (; energy, free_energy=energy-entropy/beta, entropy, mu, occupations,
                coefficients=[e.vectors for e in eigs], orbital_energies=[e.values for e in eigs],
                iterations=iteration, residual, mean_electrons=2sum(sum, occupations)/length(eigs))
        end
        change = vcat((vec(u - d) for (u, d) in zip(updated, density))...)
        mixed = _periodic_mix!(density, updated, fock, fock_history, errors,
            change, diis_space, damping)
        if !isnothing(mixed)
            eigs = mixed
            occupations, _, _ = _periodic_fermi(eigs, electrons, beta)
            density = _periodic_fermi_density(eigs, occupations)
        end
    end
    error("finite-temperature periodic RHF did not converge in $max_iter iterations (density residual $residual)")
end
