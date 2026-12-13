# Two traces at the same filling {#guide-thermal-1}

For one flat band of energy $\epsilon$ on two k points, each spin has two possible orbitals. Fixing one electron of each spin on the **whole supercell** gives $Z_{1,1}=4e^{-2\beta\epsilon}$. Dividing $-\log Z_{1,1}/\beta$ by two yields $F_{\rm cell}=\epsilon-\log(2)/\beta$.

Allow particle exchange at one electron **per cell** on average. At $\mu=\epsilon$ each of the four spin orbitals has mean occupation one half, so $\Xi=2^4$. The Legendre transform gives $F_{\rm cell}=\mu-\log(\Xi)/(2\beta)=\epsilon-2\log(2)/\beta$.

<<< ../../../../../shared/periodic/thermal.jl

For thermal HF the returned `reference.energy` is $U$ and `free_energy` is $U-S/\beta$. Thermal HF includes empty and full bands. The mean-number trace requires a strictly interior filling.

## Interacting models {#guide-thermal-2}

| `sampling` | Treatment | Convergence checks |
| --- | --- | --- |
| `:direct` | Sample the field at every slice | Double `P` at fixed β and repeat with independent seeds |
| `:marginal` | Treat stronger modes in determinant space, sample up to `sampled_modes` weak ones | Compare a small sector with all modes integrated |
| `:spa_marginal` | Integrate static field coordinates by quadrature and retain dynamical fluctuations | Vary `n_quad` and `static_modes` separately from `P` |

For $r$ static coordinates the tensor rule has `n_quad` raised to the power $r$ nodes. The determinant route is limited to 12 spatial orbitals across the mesh. Above six orbitals it uses momentum blocks where possible. Blocks above dimension 256 use 24 trace probes and 20 Lanczos steps, with a maximum supported block dimension of 20,000.

## Reading the diagnostics {#guide-thermal-3}

`free_energy_se` measures sampling noise per cell. Check time slicing, quadrature and Krylov truncation separately. `observations` records how many columns enter the statistics, including the 24-probe case with no residual fields. Inspect `average_phase`, `magnitude_ess` and `nonpositive_sectors` together. Severe cancellation can make a large nominal sample unreliable. A nonpositive partition estimate or an ambiguous number saddle can return `NaN`. Keep that failure visible when comparing runs.
