# Two orbitals at Γ {#getting_started-1}

A mesh of size $(1,1,1)$ contains only Γ. Each real symmetric channel of an Opath.jl Hamiltonian occupies one slice of the sole transfer block. The signed weights $1.3$ and $-0.7$ multiply the interaction. Rescaling the factors by these weights as well would count them twice.

## Prepare the environment {#getting_started-2}

With the standalone Opath.jl 0.1 checkout beside OpathPeriodic.jl, run the following from the periodic package directory using Julia 1.10 or later.

```sh
julia --project=. scripts/setup.jl ../Opath.jl
julia --project=. examples/gamma.jl
```

## Compare like quantities {#getting_started-3}

<<< ../../../../shared/periodic/gamma.jl

The occupied band holds two electrons. Both HF solvers give −1.758968599741 Ha, including the 0.15 Ha scalar offset. The fixed-spin calculation at $\beta=3$ Ha$^{-1}$ has four determinants. Integrating all fields in this small sector gives −1.767907741268 Ha, the thermal FCI free energy.

The Γ conversion preserves this finite Hamiltonian. To add dispersion and transfers between cells, [construct a mesh](../guide/mesh/).
