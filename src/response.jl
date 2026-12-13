function _periodic_centered_derivative(energy, step, order)
    coarse = (energy(step) - energy(-step)) / (2 * step)
    order == 2 && return coarse
    fine = (energy(step / 2) - energy(-step / 2)) / step
    return (4 * fine - coarse) / 3
end

"""
    periodic_response(energy, positions, lattice; displacement=0.02,
                      strain=0.008, order=4, atom_components=nothing,
                      strain_components=nothing)

Compute numerical forces and stress from a periodic energy callback
`energy(positions, lattice)` returning Hartree per primitive cell.
Positions and lattice vectors are columns, in bohr. `atom_components`
contains `(atom, axis)` pairs and `strain_components` contains `(axis, axis)`
pairs. The default evaluates all components. Entries that were not requested
are `missing`.

`forces[axis, atom]` is minus the displacement derivative in Hartree/bohr.
Stress is positive in tension and has units Hartree/bohr³; strain changes
the lattice and positions together at fixed fractional coordinates.
Off-diagonal strain steps are engineering shear, giving tensor stress after
division by the unperturbed volume. `order=4` uses Richardson combination
of centered derivatives at the supplied step and half that step.
"""
function periodic_response(energy, positions::AbstractMatrix{<:Real}, lattice::AbstractMatrix{<:Real};
    displacement::Real=0.02, strain::Real=0.008, order::Int=4,
    atom_components=nothing, strain_components=nothing)
    size(positions, 1) == 3 && size(lattice) == (3, 3) ||
        throw(DimensionMismatch("positions must be 3×N and lattice must be 3×3"))
    all(isfinite, positions) && all(isfinite, lattice) ||
        throw(ArgumentError("periodic geometry must be finite"))
    order in (2, 4) || throw(ArgumentError("centered difference order must be 2 or 4"))
    X, A = Matrix{Float64}(positions), Matrix{Float64}(lattice)
    volume = _lrfep_positive(abs(det(A)), "cell volume")
    displace_step = _lrfep_positive(displacement, "displacement step")
    strain_step = _lrfep_positive(strain, "strain step")
    natoms = size(X, 2)
    atoms = atom_components === nothing ?
        [(atom, axis) for atom in 1:natoms for axis in 1:3] : unique(atom_components)
    strains = strain_components === nothing ?
        [(i, j) for j in 1:3 for i in 1:j] : unique(minmax(i, j) for (i, j) in strain_components)
    all(((atom, axis),) -> 1 <= atom <= natoms && 1 <= axis <= 3, atoms) ||
        throw(ArgumentError("displacement component is out of range"))
    all(((i, j),) -> 1 <= i <= j <= 3, strains) ||
        throw(ArgumentError("strain component is out of range"))
    forces = Matrix{Union{Float64,Missing}}(missing, 3, natoms)
    stress = Matrix{Union{Float64,Missing}}(missing, 3, 3)
    for (atom, axis) in atoms
        derivative = _periodic_centered_derivative(displace_step, order) do step
            moved = copy(X)
            moved[axis, atom] += step
            _lrfep_finite_energy(energy(moved, A), "displaced energy")
        end
        forces[axis, atom] = -derivative
    end
    for (i, j) in strains
        derivative = _periodic_centered_derivative(strain_step, order) do step
            deformation = Matrix{Float64}(I, 3, 3)
            deformation[i, j] += step / 2
            deformation[j, i] += step / 2
            _lrfep_finite_energy(energy(deformation * X, deformation * A), "strained energy")
        end
        stress[i, j] = stress[j, i] = derivative / volume
    end
    return (; forces, stress, volume, order)
end
