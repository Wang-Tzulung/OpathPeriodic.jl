# Numerical checks {#reference-validation-1}

Run `julia --project=. examples/mesh.jl` for the [two-band chain](../../guide/mesh/). The first two energies use one occupied band per spin. The final two columns use 1.5 electrons per cell and $\beta=3$ Ha$^{-1}$. All entries are in Ha, with extensive quantities divided by the number of cells.

| $N_k$ | $E_{\mathrm{HF}}$ | $E_g$ | $F_{\mathrm{HF}}$ | $\mu$ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | −1.788806895 | 1.404678212 | −1.714115601 | −0.645078045 |
| 3 | −1.392240798 | 0.961655484 | −1.455403757 | −0.493326674 |
| 4 | −1.392322928 | 0.814636714 | −1.455885304 | −0.494126827 |

Between three and four points, the HF energy changes by 0.082 mHa per cell while the gap changes by 0.147 Ha. Monitor each observable when refining the mesh. The finite-temperature and ground-state columns use different fillings.

## Independent comparisons {#reference-validation-2}

- At Γ, compare HF with `lrfep_saddle_hf` and the fully integrated small thermal sector with `solve_isdf_thermal_fci`.
- On three k points, rotate each Bloch basis by a complex phase and fold the fields into a real supercell. Match the same Gaussian draws, then compare per-cell free energy, standard error and phase.
- Check the [flat-band trace](../../guide/thermal/) against state counting and [response](../../guide/response/) against derivatives of a polynomial energy.

These checks test finite models. They leave basis errors, material-specific convergence and sampling costs to be measured for each application.
