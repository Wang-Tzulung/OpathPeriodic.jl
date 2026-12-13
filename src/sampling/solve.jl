"""
    run_periodic_lrfep(ham, n_up, n_dn, beta; P=16, n_paths=512, seed=42,
                       sampling=:direct, sampled_modes=1, n_quad=5, static_modes=1)
    run_periodic_lrfep(ham, electrons_per_cell, beta; P=16, n_paths=512, seed=42,
                       sampling=:direct, sampled_modes=1, n_quad=5, static_modes=1)

Use a signed Gaussian auxiliary-field trace with a direct field exponential
and symmetric one-body half steps. For fixed spin, the counts refer to the
entire commensurate supercell. With one count, solve the finite-basis grand
trace at the supplied mean total electron number per cell and Legendre
transform it. The latter keeps the signs of all sampled particle-number
coefficients and reports NaN when the samples give no unique, locally
convex number saddle with positive grand partition.

The returned free energy and its delta-method standard error are per
primitive cell (per input cell for a real `ISDFHamiltonian`).
The requested count is `n_paths`. The number of statistical columns is
`observations`, including the special trace-probe case. Each path
retains its phase. Refine the slice width and use independent seeds to
check discretization and sampling errors. A small signed mean or small
effective sample size indicates that the finite-sample estimate is unstable.

With `sampling=:marginal`, combine the signed field covariance in a Hermitian
operator basis and propagate the stronger modes in the determinant sectors.
Sample up to `sampled_modes` of the weakest nonzero modes with independently
drawn Gaussian factors in a symmetric split. Through six spatial orbitals the background trace uses exact
diagonalization. Through twelve orbitals, use total crystal momentum blocks
when the sampled operators conserve momentum. Blocks through dimension 256 use
exact diagonalization, and larger blocks use 24 trace probes and 20 Lanczos
steps. With no residual fields, a stochastic trace uses 24 independent probe
observations in place of Gaussian paths. The standard error excludes Krylov truncation. Blocks above dimension
20000 require a different sector or the one-body sampler.

With `sampling=:spa_marginal`, use one-body propagators at arbitrary orbital
count. Integrate scalar charge fields analytically and integrate the static
coordinates of up to `static_modes` remaining strong fields by tensor Gaussian
quadrature of order `n_quad`. Each node retains all sampled dynamical bridges
and weak fields. Commuting generators collapse to one one-body step per node.
For noncommuting generators, sample the first P−1 slices from the quadrature
mixture and weight each final slice by its conditional node probability. This
shares the ordered prefix across nodes and takes one additional one-body
propagation and coefficient readout per node. The integrated mode count
includes scalar fields and quadrature coordinates. The sampled covariance
fraction counts the remaining slice noise, including centered bridges.
"""
function run_periodic_lrfep(ham::Union{PeriodicDFHamiltonian,ISDFHamiltonian},
    n_up::Integer, n_dn::Integer, beta::Real; P::Int=16, n_paths::Int=512, seed::Int=42,
    sampling::Symbol=:direct, sampled_modes::Int=1, n_quad::Int=5, static_modes::Int=1)
    cells, m = ham isa PeriodicDFHamiltonian ? (length(ham.h1), size(first(ham.h1), 1)) : (1, ham.M)
    sector = (Int(n_up), Int(n_dn))
    _validate_isdf_spin(cells*m, sector...)
    return _periodic_thermal_sampling(ham, sum(sector)/cells, sector,
        beta, P, n_paths, seed, sampling, sampled_modes, n_quad, static_modes)
end

function run_periodic_lrfep(ham::Union{PeriodicDFHamiltonian,ISDFHamiltonian},
    electrons_per_cell::Real, beta::Real; P::Int=16, n_paths::Int=512, seed::Int=42,
    sampling::Symbol=:direct, sampled_modes::Int=1, n_quad::Int=5, static_modes::Int=1)
    m = ham isa PeriodicDFHamiltonian ? size(first(ham.h1), 1) : ham.M
    0 < electrons_per_cell < 2m || throw(ArgumentError("mean electron number must be inside the periodic bands"))
    return _periodic_thermal_sampling(ham, Float64(electrons_per_cell), nothing,
        beta, P, n_paths, seed, sampling, sampled_modes, n_quad, static_modes)
end

function _periodic_thermal_sampling(ham, electrons, sector, beta, P, n_paths, seed,
    sampling, sampled_modes, n_quad, static_modes)
    sampling === :direct && return _run_periodic_thermal(ham, electrons, sector, beta, P, n_paths, seed)
    sampling === :marginal && return _run_periodic_thermal_marginal(
        ham, electrons, sector, beta, P, n_paths, seed, sampled_modes)
    sampling === :spa_marginal && return _periodic_spa_marginal(
        ham, electrons, sector, beta, P, n_paths, seed, n_quad, static_modes)
    throw(ArgumentError("periodic thermal sampling must be :direct, :marginal or :spa_marginal"))
end
