using OpathPeriodic

function chain(nk)
    h1 = [[-0.8-0.2*cospi(2k/nk) 0.07; 0.07 0.5+0.1*cospi(2k/nk)]
          for k in 0:nk-1]
    modes = [[0.3 0.08; 0.08 -0.17], [0.13 0.0; 0.0 0.12]]
    block = repeat(cat(modes...; dims=3), 1, 1, 1, nk)
    return PeriodicDFHamiltonian((nk, 1, 1), h1,
        fill(block, nk), fill([1.0, -1.0], nk), 0.15)
end

for nk in (1, 3, 4)
    ham = chain(nk)
    hf = solve_periodic(ham, 1)
    fit = build_periodic_thc_factor(ham; rank=4nk)
    ft = solve_periodic_thermal(ham, 1.5, 3.0)
    @assert maximum(fit.eri_rel_err) < 1e-9
    @assert abs(solve_periodic(fit, 1).energy - hf.energy) < 1e-9
    @assert abs(ft.reference.mean_electrons - 1.5) < 1e-10
    @show nk hf.energy hf.reference.band_gap ft.free_energy ft.reference.mu
end
