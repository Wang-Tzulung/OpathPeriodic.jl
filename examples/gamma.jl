using Opath, OpathPeriodic

h = [-1.0 0.07; 0.07 0.6]
modes = [[0.3 0.08; 0.08 -0.17], [0.13 0.0; 0.0 0.12]]
input = ISDFHamiltonian(h, [1.3, -0.7], modes; E_nn=0.15)
gamma = PeriodicDFHamiltonian(input)

root = lrfep_saddle_hf(input, 1, 1; tol_scf=1e-11)
hf = solve_periodic(gamma, 1; tol_scf=1e-11)
@assert root.converged && abs(root.energy - hf.energy) < 1e-10

beta = 3.0
exact = solve_isdf_thermal_fci(input, 1, 1, beta)
trace = run_periodic_lrfep(gamma, 1, 1, beta;
    sampling=:marginal, sampled_modes=0, P=4, n_paths=8)
@assert abs(trace.free_energy - exact.free_energy) < 2e-12
@show hf.energy root.energy trace.free_energy exact.free_energy
