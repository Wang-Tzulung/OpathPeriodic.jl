# Periodic systems {#periodic-1}

One electron per primitive cell can describe two different calculations. Take a flat band with energy $-0.5$ Ha on two k points. A supercell containing one electron of each spin has four possible determinants. At the same mean filling, a reservoir also allows empty and doubly occupied spin sectors. At $\beta=3$ Ha$^{-1}$ the two free energies per cell are −0.731049 and −0.962098 Ha. [Count the states](guide/thermal/) to reproduce the difference.

## From one point to a mesh {#periodic-2}

Start with a [two-orbital Γ calculation](getting_started/) and verify the energy against Opath.jl. For several k points, supply orthonormal one-body matrices and signed density-fitting factors for each momentum transfer. The [four-point chain](guide/mesh/) illustrates the indexing.

<MeshFigure />

## Choosing a calculation {#periodic-3}

| Input | Quantity | Entry point |
| --- | --- | --- |
| Filled bands per spin at each k | Restricted HF energy | `solve_periodic` |
| Mean electrons per cell, both spins | Thermal HF free energy | `solve_periodic_thermal` |
| Supercell spin counts or mean filling | Auxiliary-field free energy | `run_periodic_lrfep` |
| Energy as a function of positions and lattice | [Forces and stress](guide/response/) | `periodic_response` |

See the [numerical checks](reference/validation/) and [API reference](reference/api/). The examples use model Hamiltonians. Building a crystal basis and converging the thermodynamic limit require separate calculations.
