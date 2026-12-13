@testset "Opath signed Γ limit, projection and THC" begin
    h = [-1.0 0.07; 0.07 0.6]
    modes = [[0.3 0.08; 0.08 -0.17], [0.13 0.0; 0.0 0.12]]
    input = ISDFHamiltonian(h, [1.3, -0.7], modes; E_nn=0.15)
    gamma = PeriodicDFHamiltonian(input)
    @test gamma.mesh == (1, 1, 1)
    @test only(gamma.signs) == input.lambdas
    @test gamma.E_nn == 0.15
    root = lrfep_saddle_hf(input, 1, 1; tol_scf=1e-11)
    hf = solve_periodic(gamma, 1; tol_scf=1e-11)
    @test root.converged
    @test hf.energy ≈ root.energy atol=1e-10
    @test hf.reference.residual <= 1e-11
    @test_throws ErrorException solve_periodic(gamma, 1; max_iter=1)
    @test_throws ErrorException solve_periodic_thermal(gamma, 1.5, 3.0; max_iter=1)
    fit = build_periodic_thc_factor(gamma; rank=4)
    @test maximum(fit.eri_rel_err) < 1e-10
    @test solve_periodic(fit, 1).energy ≈ hf.energy atol=1e-10

    active = PeriodicActiveSpace([1], [2])
    @test_throws ArgumentError PeriodicActiveSpace([1, 1], [2])
    @test_throws ArgumentError solve_periodic(gamma, 1; active)
    for model in (gamma, fit)
        projected, dimension, overlap = OpathPeriodic._periodic_active_hamiltonian(
            model, hf.reference, 1, active)
        @test dimension == 4
        @test overlap > 0.9
        @test solve_periodic(projected, 1).energy ≈ hf.energy atol=1e-10
    end

    exact = solve_isdf_thermal_fci(input, 1, 1, 3.0)
    for model in (gamma, input)
        trace = run_periodic_lrfep(model, 1, 1, 3.0; P=4, n_paths=8,
            sampling=:marginal, sampled_modes=0)
        @test trace.free_energy ≈ exact.free_energy atol=2e-12
        @test trace.observations == 8
        @test trace.mean_electrons == 2
    end
end
