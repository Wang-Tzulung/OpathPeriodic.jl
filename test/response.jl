@testset "Periodic energy derivatives" begin
    X = [0.0 0.3; 0.1 -0.2; 0.2 0.4]
    A = [2.0 0.2 0.1; 0.3 3.0 0.0; 0.1 0.2 4.0]
    energy(X, A) = sum(abs2, X) + 0.7 * sum(abs2, A) + 0.3 * X[1, 2]^4 + 0.1 * A[1, 1]^4
    grad_X = 2 * X
    grad_A = 1.4 * A
    grad_X[1, 2] += 1.2 * X[1, 2]^3
    grad_A[1, 1] += 0.4 * A[1, 1]^3
    virial = grad_X * X' + grad_A * A'
    analytic_stress = (virial + virial') / (2 * abs(det(A)))
    response = periodic_response(energy, X, A)
    @test response.forces ≈ -grad_X atol=3e-12
    @test response.stress ≈ analytic_stress atol=3e-12
    fine = periodic_response(energy, X, A; displacement=0.0001, strain=0.0001,
        order=2, atom_components=[(2, 1)], strain_components=[(2, 1)])
    @test fine.forces[1, 2] ≈ response.forces[1, 2] atol=1e-8
    @test fine.stress[1, 2] == fine.stress[2, 1]
    @test fine.stress[1, 2] ≈ response.stress[1, 2] atol=1e-8
    @test ismissing(fine.stress[1, 1]) && ismissing(fine.forces[1, 1])
end
