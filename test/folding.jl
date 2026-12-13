@testset "Periodic signed DF" begin
    nk, m = 3, 2
    onsite = [-1.2 0.13; 0.13 0.85]
    hopping = [0.14 0.09; -0.03 0.06]
    modes = [[0.58 0.19; 0.19 0.37], [0.1 -0.17; -0.17 0.24]]
    signs = [1.0, -1.0]
    E_nn = 0.37

    # The real supercell has two local metric channels on each site and
    # nonsymmetric hopping to its neighbor, plus the Hermitian reverse hop.
    translations = zeros(nk, nk)
    gamma_modes = Matrix{Float64}[]
    for k in 1:nk
        translations[k, mod1(k + 1, nk)] = 1
        local_site = zeros(nk, nk)
        local_site[k, k] = 1
        append!(gamma_modes, [kron(local_site, mode) for mode in modes])
    end
    gamma_h = kron(Matrix(I, nk, nk), onsite) +
        kron(translations, hopping) + kron(translations', hopping')
    gamma = ISDFHamiltonian(nk*m, gamma_h, repeat(signs, nk), gamma_modes,
        nk*E_nn, Int[], 0.0, length(gamma_modes))

    # The Fourier transform of the onsite factors has a block at every q.
    # Independent unitary gauges at each k exercise complex conjugations.
    phases = [exp(2pi * im * k / nk) for k in 0:nk-1]
    bloch_h = [onsite + phase*hopping + conj(phase)*hopping' for phase in phases]
    gauge = [Diagonal([exp(0.21im*k), exp(-0.33im*k)]) for k in 1:nk]
    factors = [Array{ComplexF64}(undef, m, m, length(modes), nk) for q in 1:nk]
    for q in 1:nk, k in 1:nk, (a, mode) in enumerate(modes)
        j = mod1(k + q - 1, nk)
        factors[q][:, :, a, k] = gauge[k]' * mode * gauge[j]
    end
    h1 = [gauge[k]' * bloch_h[k] * gauge[k] for k in 1:nk]
    periodic = PeriodicDFHamiltonian((nk, 1, 1), h1, factors, fill(signs, nk), E_nn)
    @test maximum(abs, imag.(h1[2])) > 1e-2
    @test periodic.kplusq == [1 2 3; 2 3 1; 3 1 2]
    @test periodic.opposite == [1, 3, 2]

    hf = lrfep_saddle_hf(gamma, nk, nk; tol_scf=1e-11)
    @test hf.converged
    bloch = solve_periodic(periodic, 1; tol_scf=1e-11)
    @test bloch.energy ≈ hf.energy / nk atol=1e-10
    thc = build_periodic_thc_factor(periodic; rank=nk*m^2)
    @test maximum(thc.eri_rel_err) < 1e-9
    @test solve_periodic(thc, 1).energy ≈ bloch.energy atol=1e-9
    @test_throws DimensionMismatch PeriodicDFHamiltonian((nk, 1, 1), h1, factors[1:2], fill(signs, nk), E_nn)
    @test_throws ArgumentError solve_periodic(periodic, m + 1)
    # Fold each Hermitian quadrature rather than rotating the real DF
    # covariance. Both representations then see the identical Gaussian path.
    N = nk*m
    fourier = [cispi(-2*k*j/nk)/sqrt(nk) for k in 0:nk-1, j in 0:nk-1]
    transform = kron(fourier, Matrix{ComplexF64}(I, m, m))
    orbitals(k) = ((k-1)*m+1):(k*m)
    for k in 1:nk
        rows = orbitals(k)
        transform[rows, :] .= gauge[k]' * transform[rows, :]
    end
    same_fields = Matrix{Float64}[]
    for q in 1:nk
        real_modes, imag_modes = Matrix{Float64}[], Matrix{Float64}[]
        for a in eachindex(signs)
            L = zeros(ComplexF64, N, N)
            for k in 1:nk
                j = periodic.kplusq[k,q]
                L[orbitals(k), orbitals(j)] .= factors[q][:,:,a,k]
            end
            folded = transform' * L * transform / sqrt(nk)
            @test folded ≈ transpose(folded) atol=2e-15
            symmetric = (folded + transpose(folded)) / 2
            push!(real_modes, real.(symmetric))
            push!(imag_modes, imag.(symmetric))
        end
        append!(same_fields, real_modes, imag_modes)
    end
    folded = ISDFHamiltonian(N, gamma_h, repeat(signs, 2nk), same_fields,
        nk*E_nn, Int[], 0.0, length(same_fields))
    quotient = run_periodic_lrfep(periodic, 3, 2, 2.0; P=3, n_paths=16, seed=18)
    unfolded = run_periodic_lrfep(folded, 3, 2, 2.0; P=3, n_paths=16, seed=18)
    @test quotient.stabilized && isfinite(quotient.free_energy)
    @test quotient.free_energy ≈ unfolded.free_energy / nk atol=4e-12
    @test quotient.free_energy_se ≈ unfolded.free_energy_se / nk atol=4e-12
    @test quotient.average_phase ≈ unfolded.average_phase atol=4e-12

    # Integrating the complete signed covariance preserves the original
    # Hamiltonian even in a complex Bloch gauge with both metric signs.
    marginal = run_periodic_lrfep(periodic, 2, 1, 8.; P=4, n_paths=8,
        sampling=:marginal, sampled_modes=0)
    reference = solve_isdf_thermal_fci(gamma, 2, 1, 8.)
    @test marginal.free_energy ≈ reference.free_energy/nk atol=2e-12
    @test marginal.integrated_modes == length(gamma_modes)
    @test marginal.free_energy_se ≈ 0 atol=1e-15

end
