@testset "Mesh arithmetic and input ownership" begin
    mesh = (2, 3, 1)
    nk = prod(mesh)
    h = fill(ComplexF64[-1 0; 0 1], nk)
    blocks = [zeros(ComplexF64, 2, 2, q % 3, nk) for q in 1:nk]
    weights = [ones(q % 3) for q in 1:nk]
    ham = PeriodicDFHamiltonian(mesh, h, blocks, weights, 0.0)
    for q in 1:nk
        @test sort(ham.kplusq[:, q]) == 1:nk
        @test ham.kplusq[q, ham.opposite[q]] == 1
        @test all(k -> ham.transfer[k, ham.kplusq[k, q]] == q, 1:nk)
    end
    @test ham.kplusq[4, 6] == 1
    h[1][1, 1] = blocks[1][1] = weights[1][1] = 3.0
    @test ham.h1[1][1, 1] == -1
    @test ham.factors[1][1] == 0
    @test ham.signs[1][1] == 1
    @test_throws ArgumentError PeriodicDFHamiltonian((0, 1, 1), h, blocks, weights, 0.0)
    @test_throws DimensionMismatch PeriodicDFHamiltonian(mesh, h, blocks, reverse(weights), 0.0)
    h[1][1, 2] = 1im
    @test_throws ArgumentError PeriodicDFHamiltonian(mesh, h, blocks, weights, 0.0)
    @test_throws DimensionMismatch build_periodic_thc_factor(ham; collocation=[])
    @test_throws ArgumentError build_periodic_thc_factor(ham; rank=0)
    @test_throws ArgumentError solve_periodic(ham, 1; damping=0.0)
    @test_throws ArgumentError solve_periodic_thermal(ham, 5.0, 3.0)
    @test_throws ArgumentError run_periodic_lrfep(ham, 0.0, 2.0)
end

@testset "Empty channels and filling limits" begin
    h = PeriodicDFHamiltonian((1,1,1), [fill(-0.5,1,1)], [zeros(1,1,0,1)], [Float64[]], 0.1)
    for n in 0:1
        hf = solve_periodic(h, n)
        ft = solve_periodic_thermal(h, 2n, 3.0)
        @test hf.energy ≈ 0.1 - n
        @test ft.free_energy ≈ hf.energy
        @test ft.reference.entropy == 0
        @test ft.reference.mu == (n == 0 ? -Inf : Inf)
    end
    @test solve_periodic_thermal(h, 1.0, 3.0).free_energy ≈ -0.4 - 2log(2)/3
end
