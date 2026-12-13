using OpathPeriodic

# One flat band on two k points. No interaction channels.
e, beta = -0.5, 3.0
ham = PeriodicDFHamiltonian((2, 1, 1), fill(fill(e, 1, 1), 2),
    fill(zeros(1, 1, 0, 2), 2), [Float64[], Float64[]], 0.0)
thermal = solve_periodic_thermal(ham, 1.0, beta)
for sampling in (:direct, :marginal, :spa_marginal)
    fixed = run_periodic_lrfep(ham, 1, 1, beta; sampling, P=4, n_paths=8)
    mean = run_periodic_lrfep(ham, 1.0, beta; sampling, P=4, n_paths=8)
    @assert abs(fixed.free_energy - (e - log(2)/beta)) < 1e-12
    @assert abs(mean.free_energy - (e - 2log(2)/beta)) < 1e-12
    @assert abs(mean.free_energy - thermal.free_energy) < 1e-12
    @show sampling fixed.free_energy mean.free_energy mean.mu
end
