# OpathPeriodic.jl

[![CI](https://github.com/GDufenshuoo/OpathPeriodic.jl/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/GDufenshuoo/OpathPeriodic.jl/actions/workflows/ci.yml)
[![Julia 1.10+](https://img.shields.io/badge/Julia-1.10%2B-9558B2)](https://julialang.org/downloads/)
[![Documentation](https://img.shields.io/badge/docs-online-2563eb)](https://blog.zilongwang.site/Opath-docs/periodic/en/)

OpathPeriodic computes restricted Hartree–Fock energies, thermal traces, forces and stress
from signed density-fitting factors on a uniform Γ-centered mesh.
Supply crystal integrals on the complete mesh or embed an [Opath.jl](https://github.com/GDufenshuoo/Opath.jl)
model at a single Γ point.

[API reference](https://blog.zilongwang.site/Opath-docs/periodic/en/reference/api/) · [Examples](examples/) · [Contributing](CONTRIBUTING.md)

## Installation

Use Julia 1.10 or later in the 1.x series. Install the unregistered packages together so Julia can resolve their dependencies.
Run the following in a Julia REPL with your project environment active.

```julia
using Pkg
Pkg.add([
    Pkg.PackageSpec(url="https://github.com/GDufenshuoo/Opath.jl.git"),
    Pkg.PackageSpec(url="https://github.com/GDufenshuoo/OpathPeriodic.jl.git"),
])
```

## Quick start

Check the one-cell limit by comparing the periodic and molecular Hartree–Fock solvers.

```julia
using Opath, OpathPeriodic

h = [-1.0 0.07; 0.07 0.6]
modes = [[0.3 0.08; 0.08 -0.17], [0.13 0.0; 0.0 0.12]]
input = ISDFHamiltonian(h, [1.3, -0.7], modes; E_nn=0.15)
gamma = PeriodicDFHamiltonian(input)

root = lrfep_saddle_hf(input, 1, 1; tol_scf=1e-11)
hf = solve_periodic(gamma, 1; tol_scf=1e-11)
@assert root.converged && abs(root.energy - hf.energy) < 1e-10
@show root.energy hf.energy
```

The two energies agree to 10⁻¹⁰ in this example. The integer in `solve_periodic(gamma, 1)`
counts occupied bands per spin and k point. Energies and free energies are per primitive cell.

## Examples

| Example | Calculation |
| --- | --- |
| [Γ point](examples/gamma.jl) | Compare HF and the thermal trace with Opath reference results |
| [Mesh](examples/mesh.jl) | Reconstruct a two-band chain with tensor hypercontraction |
| [Thermal ensembles](examples/thermal.jl) | Compare fixed spin populations with mean filling |
| [Response](examples/response.jl) | Check numerical forces and stress against analytic derivatives |

In `run_periodic_lrfep`, two spin counts apply to the entire supercell.
A single filling gives electrons per cell including both spins. MP2, ring correlation
and composite corrections require separate extensions.

## Development

Clone the repositories you need into a common parent directory. Reuse any existing checkouts.

```sh
git clone https://github.com/GDufenshuoo/Opath.jl.git
git clone https://github.com/GDufenshuoo/OpathPeriodic.jl.git
cd OpathPeriodic.jl
julia --project=. scripts/setup.jl
julia --project=. -e 'using Pkg; Pkg.test()'
```

See [CONTRIBUTING.md](CONTRIBUTING.md) for fast tests and the documentation build.

## Citation and license

If you use OpathPeriodic.jl in your research, please [cite the software](CITATION.cff).

Copyright © 2026 Zilong Wang. Released under the [MIT License](LICENSE).
