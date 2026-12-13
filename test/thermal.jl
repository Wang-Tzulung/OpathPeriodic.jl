@testset "Finite-temperature periodic metal trace" begin
    B = 8.0
    eps = -0.3
    g = 0.25
    offset = 0.7
    one_band = PeriodicDFHamiltonian((1,1,1), [[eps;;]], [fill(complex(g),1,1,1,1)], [[1.0]], offset)
    full = run_periodic_lrfep(one_band, 1, 1, B; P=4, n_paths=8)
    @test full.free_energy ≈ offset + 2eps + g^2 atol=2e-13
    integrated = run_periodic_lrfep(one_band, 1, 1, B; P=4, n_paths=8, sampling=:marginal)
    @test integrated.free_energy ≈ full.free_energy atol=2e-13
    @test integrated.magnitude_ess ≈ 8
    @test integrated.average_phase ≈ 1
    @test integrated.sampled_modes == 1

    diagonal_modes = reshape([0.25, 0., 0., 0.1, 0.1, 0., 0., -0.25], 2, 2, 2, 1)
    commuting = PeriodicDFHamiltonian((1,1,1), [[eps 0.; 0. 0.2]], [diagonal_modes], [[1., -1.]], offset)
    split = run_periodic_lrfep(commuting, 2, 2, B; P=4, n_paths=8, sampling=:marginal, sampled_modes=2)
    exact = run_periodic_lrfep(commuting, 2, 2, B; P=4, n_paths=8, sampling=:marginal, sampled_modes=0)
    @test split.sampled_modes == 2
    @test split.free_energy ≈ exact.free_energy atol=2e-13
    @test split.magnitude_ess ≈ 8

    no_interaction = PeriodicDFHamiltonian((1,1,1), [[eps;;]],
        [zeros(ComplexF64,1,1,0,1)], [Float64[]], offset)
    saddle = solve_periodic_thermal(no_interaction, 1, B)
    mean_number = run_periodic_lrfep(no_interaction, 1, B; P=4, n_paths=8)
    @test mean_number.free_energy ≈ saddle.free_energy atol=2e-13
    @test mean_number.mean_electrons ≈ 1 atol=1e-12
    @test mean_number.average_phase ≈ 1
    @test mean_number.free_energy_se ≈ 0 atol=1e-15
    marginal_mean = run_periodic_lrfep(no_interaction, 1, B; P=4, n_paths=8, sampling=:marginal)
    @test marginal_mean.free_energy ≈ mean_number.free_energy atol=2e-13
    @test marginal_mean.sampled_modes == 0
    @test_throws ArgumentError run_periodic_lrfep(one_band, 1, B; sampling=:marginal, sampled_modes=-1)
    @test_throws ArgumentError run_periodic_lrfep(one_band, 1, B; sampling=:unknown)
    @test_throws ArgumentError run_periodic_lrfep(no_interaction, 2, B)
    @test_throws ArgumentError solve_periodic_thermal(no_interaction, 1, -B)

    # An insignificant noisy high-charge coefficient keeps its sign.
    signed = _periodic_signed_number_ensemble(log.([1., 1., 1., 1e-12]), [1,1,1,-1], 1, B)
    @test abs(signed.mu) < 1e-11
    @test signed.mean_number ≈ 1 atol=1e-12
    @test signed.logXi ≈ log(3.) atol=1e-10
    failed = _periodic_signed_number_ensemble(log.([1.,1.,1.,1e-12]), [1,1,1,-1], 2.9, B)
    @test isnan(failed.logXi)
end
