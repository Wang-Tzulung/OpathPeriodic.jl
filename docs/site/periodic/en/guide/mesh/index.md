# Momentum transfer and density fitting {#guide-mesh-1}

For a four-point chain, Julia indices $1,2,3,4$ label momenta $0,\pi/2,\pi,3\pi/2$ in inverse lattice units. Transfer index 2 moves one step. From the fourth point that step returns to Γ.

<MeshFigure />

## Storing the interaction {#guide-mesh-2}

Use the order of `CartesianIndices(mesh)` for both k and q on a complete uniform Γ-centered mesh. For $m$ bands, each `h1[k]` is a Hermitian $m\times m$ matrix. The entry `factors[q][p,r,a,k]` connects orbital $p$ at k to orbital $r$ at `kplusq[k,q]`. The array shape is $(m,m,R_q,N_k)$, with one real metric weight per channel in `signs[q]`.

For the density operator $L_{qa}$ assembled from this block the normal-ordered interaction is

$$
V=\frac{1}{2N_k}\sum_{q,a}s_{qa}\,{:}L_{qa}L_{qa}^\dagger{:}.
$$

Supply the bare one-body term and unscaled factors. The solver applies the supercell normalization. The scalar energy is per primitive cell.

## A two-band chain {#guide-mesh-3}

<<< ../../../../../shared/periodic/mesh.jl

The deliberately large THC rank $4N_k$ tests reconstruction. To study compression, lower the rank and inspect both the per-transfer `eri_rel_err` and the shift in HF energy. You can supply one `rank × m` collocation matrix per k. The default uses reproducible complex probes.

The indirect gap compares the lowest empty level anywhere on the mesh with the highest occupied level. If it is negative, occupying the same number of bands everywhere leaves an overlap. [Thermal HF](../thermal/) uses one chemical potential across the mesh.
