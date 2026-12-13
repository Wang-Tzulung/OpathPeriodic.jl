@testset "Momentum blocks and one-body marginal paths" begin
    # Changing energy units together with inverse temperature preserves the
    # thermal action, even when every matrix entry is below machine epsilon.
    probe = ComplexF64[1, 1] / sqrt(2)
    tiny_energies = [0.0, 1e-18]
    thermal, logscale = _periodic_krylov_exp(x -> tiny_energies .* x, probe, -1e18)
    @test exp(logscale) .* thermal ≈ [1, exp(-1)] ./ sqrt(2) atol=2e-15
    for m in (4, 6)
        h = Matrix(Diagonal(collect(range(-0.1, 0.1; length=m))))
        fields = [0.17*Matrix{Float64}(I,m,m), Matrix(Diagonal([(-1)^i*0.04 for i in 1:m]))]
        ham = ISDFHamiltonian(m, h, [1., -1.], fields, 0.2, Int[], 0., 2)
        ref = solve_isdf_thermal_fci(ham, 2, 1, 8.)
        spa = run_periodic_lrfep(ham, 2, 1, 8.; sampling=:spa_marginal,
            n_quad=9, static_modes=1, P=4, n_paths=4)
        @test spa.free_energy ≈ ref.free_energy atol=2e-12
        @test spa.integrated_modes == 2
        @test spa.average_phase > 0.99
        @info "SPA canonical FCI comparison" m error=spa.free_energy-ref.free_energy
    end

    # Each site projector mixes charge and a traceless field. Their equally
    # weighted covariance admits an exactly integrable charge direction.
    degenerate = ISDFHamiltonian(2,zeros(2,2),[1.,1.],
        [[0.13 0.; 0. 0.], [0. 0.; 0. 0.13]],0.,Int[],0.,2)
    charge = run_periodic_lrfep(degenerate,1,1,3.; sampling=:spa_marginal,
        static_modes=0,n_paths=8)
    @test charge.integrated_modes == 1
    @test charge.sampled_covariance_fraction ≈ 0.5
    # Two equally weighted nodes ±1, P=4 and prefix sum 1/2. The last
    # draws are -5/2 and 3/2, giving a posterior odds ratio exp(2).
    final = zeros(2)
    posterior = zeros(2)
    _periodic_spa_completion!(final, posterior, [-1.,1.],
        fill(-log(2.),2), 2., 0.5)
    @test final == [-2.5,1.5]
    @test sum(exp, posterior) ≈ 1
    @test posterior[2]-posterior[1] ≈ 2
    # Off-diagonal hopping prevents collapsing the centered dynamical bridge.
    h = [-0.04 0.06; 0.06 0.07]
    fields = [[0.12 0.; 0. -0.12], [0. 0.07; 0.07 0.]]
    # With one slice the prefix is empty, so the posterior is the prior.
    # At order two the nodes are ±1. Evaluate the ordered spin trace directly.
    single = ISDFHamiltonian(2,h,[1.],[fields[1]],0.,Int[],0.,1)
    one_slice = run_periodic_lrfep(single,1,1,2.; sampling=:spa_marginal,
        static_modes=1,n_quad=2,P=1,n_paths=4)
    half = exp(-(h-fields[1]^2/2))
    exact_node_sum = sum(real(tr(half*exp(im*sqrt(2)*g*fields[1])*half)^2)
        for g in (-1,1))/2
    @test one_slice.logZ ≈ log(exact_node_sum) atol=2e-13
    mixed = ISDFHamiltonian(2,h,[-1.,1.],fields,0.,Int[],0.,2)
    ref = solve_isdf_thermal_fci(mixed,1,1,2.)
    bridge = run_periodic_lrfep(mixed,1,1,2.; sampling=:spa_marginal,
        static_modes=2,n_quad=5,P=4,n_paths=8)
    @test abs(bridge.free_energy-ref.free_energy) < 6bridge.free_energy_se+1e-4
    @test bridge.sampled_covariance_fraction ≈ 0.75

    m = 8
    # The half-mesh transfer changes each fermion's momentum. Only its
    # square preserves total momentum; compressing before squaring loses it.
    f = [zeros(ComplexF64,1,1,0,m) for _ in 1:m]
    f[5] = fill(0.32+0im,1,1,1,m)
    ham = PeriodicDFHamiltonian((2,2,2), [[0.0;;] for _ in 1:m], f,
        [q == 5 ? [1.] : Float64[] for q in 1:m], 0.)
    result = run_periodic_lrfep(ham,1,1,3.; sampling=:marginal, sampled_modes=0, n_paths=4)
    # Opposite eigenvalues of the single-particle transfer have equal multiplicity.
    @test result.logZ ≈ log(m^2*cosh(3*0.32^2/m)) atol=2e-12
    @test isfinite(run_periodic_lrfep(ham,1,1,3.; sampling=:marginal, n_paths=4).logZ)
    # In the eigenbasis of the transfer there are four orbitals of either
    # sign. Count the two spin occupations in these eigenspaces separately.
    ftlm = run_periodic_lrfep(ham,4,4,9.; sampling=:marginal,sampled_modes=0,n_paths=4)
    exact_z = sum(binomial(4,i)^2 * binomial(4,j)^2 *
        exp(-9*0.32^2/(2m)*((2i+2j-8)^2-8)) for i in 0:4, j in 0:4)
    @test abs(ftlm.logZ-log(exact_z)) < 6*ftlm.free_energy_se*9*m + 1e-12
    @info "Interacting momentum FTLM" logZ=ftlm.logZ reference=log(exact_z) logZ_se=ftlm.free_energy_se*9*m
    for size_m in (8, 12), beta in (20., 50.)
        signs = [(-1)^i for i in 1:size_m]
        h = Matrix(Diagonal(0.14 .* signs))
        field = Matrix(Diagonal(0.19 .* signs))
        metal = ISDFHamiltonian(size_m,h,[1.],[field],0.,Int[],0.,1)
        spa = run_periodic_lrfep(metal,size_m,0,beta; sampling=:spa_marginal,
            P=3, n_paths=8)
        direct = run_periodic_lrfep(metal,size_m,0,beta; P=3,n_paths=32)
        @test isfinite(spa.free_energy)
        @test spa.average_phase > 0.9
        @test abs(direct.average_phase) < 0.9
        @info "Polarized sector phase" size_m beta spa=spa.average_phase direct=direct.average_phase
    end
    flat12 = PeriodicDFHamiltonian((3,2,2), [[0.01;;] for _ in 1:12],
        [zeros(ComplexF64,1,1,0,12) for _ in 1:12], [Float64[] for _ in 1:12], 0.)
    twelve = run_periodic_lrfep(flat12,1,1,3.; sampling=:marginal,n_paths=4)
    @test twelve.logZ ≈ 2log(12)-0.06 atol=2e-12
    # The sampled transfer breaks momentum on each path. This spin sector
    # has dimension 448, forcing stochastic propagation on the unsplit space.
    sampled = run_periodic_lrfep(ham,1,3,0.25; sampling=:marginal,P=2,n_paths=3)
    @test isfinite(sampled.logZ)
    @test sampled.average_phase > 0.9
    flat = PeriodicDFHamiltonian((8,1,1), [[0.01;;] for _ in 1:8],
        [zeros(ComplexF64,1,1,0,8) for _ in 1:8], [Float64[] for _ in 1:8], 0.)
    large = run_periodic_lrfep(flat,4,4,3.; sampling=:marginal, sampled_modes=0,n_paths=4)
    @test large.logZ ≈ 2log(binomial(8,4))-3*0.08 atol=3e-12
    grand = run_periodic_lrfep(flat,1.,3.; sampling=:spa_marginal,n_paths=4)
    @test grand.mean_electrons ≈ 1. atol=2e-12
    @test_throws ArgumentError run_periodic_lrfep(flat,1,1,3.; sampling=:spa_marginal,n_quad=0)
end

@testset "Trace probes without residual Gaussian paths" begin
    # The constant Hamiltonian makes every normalized probe exact, even
    # though the 441-state block exceeds the dense diagonalization limit.
    m = 7
    flat = PeriodicDFHamiltonian((1, 1, 1), [zeros(m,m)], [zeros(m,m,0,1)], [Float64[]], 0.3)
    trace = run_periodic_lrfep(flat, 2, 2, 2.0; sampling=:marginal, sampled_modes=0, n_paths=8)
    @test trace.observations == 24
    @test trace.n_paths == 8
    @test trace.free_energy ≈ 0.3 - log(binomial(m,2)^2) / 2 atol=1e-12
end
