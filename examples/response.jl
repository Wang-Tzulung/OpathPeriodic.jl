using LinearAlgebra, OpathPeriodic

X = reshape([0.3, 0.0, 0.0], 3, 1)
A = Matrix(Diagonal([2.0, 3.0, 4.0]))
energy(X, A) = sum(abs2, X) / 2 + 0.01 * det(A)
r = periodic_response(energy, X, A; order=4,
    atom_components=[(1, 1)], strain_components=[(1, 1)])
@assert abs(r.forces[1, 1] + 0.3) < 1e-11
@assert abs(r.stress[1, 1] - (0.01 + 0.09 / 24)) < 1e-11
@assert ismissing(r.stress[2, 2])
@show r.forces[1, 1] r.stress[1, 1]
