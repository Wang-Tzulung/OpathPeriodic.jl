# Forces and stress {#guide-response-1}

Let the columns of $X$ and $A$ be Cartesian positions and lattice vectors in bohr. For a primitive-cell energy $E(X,A)$, displacing a single coordinate gives $F_{iI}=-\partial E/\partial X_{iI}$. To differentiate at fixed fractional coordinates, strain both $X$ and $A$. Divide the derivative by the original volume to obtain stress, positive in tension. For shear the two symmetric off-diagonal entries each receive half the engineering strain.

## A derivative with a known answer {#guide-response-2}

<<< ../../../../../shared/periodic/response.jl

The harmonic term gives $F_x=-0.3$ Ha/bohr. Both terms contribute to $\sigma_{xx}=0.01+0.3^2/24=0.01375$ Ha/bohr³. Unrequested components are `missing`.

## Choosing a step {#guide-response-3}

The second-order centered derivative needs two energy evaluations per component. Fourth order uses four, combining steps $h$ and $h/2$ as $(4D_{h/2}-D_h)/3$. Rebuild the electronic model inside the callback at every geometry. Halve the step and tighten the SCF tolerance until the derivative stabilizes. With stochastic energies, repeat the difference with independent batches to quantify the noise.
