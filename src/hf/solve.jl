"""
    solve_periodic(ham, nocc; method=:hf, max_iter=120, tol_scf=1e-10,
                   damping=0.5, diis_space=8, gap_tol=1e-8, active=nothing)

Occupy `nocc` bands per spin at every k point. Accept DF or fitted THC.
The energy includes the scalar term per primitive cell. Inspect
`reference.band_gap` for band overlap. HF does not enforce a minimum gap.
Active-space corrections require a separate solver extension.
"""
solve_periodic(ham, nocc; method=:hf, kwargs...) = _solve_periodic(Val(method), ham, nocc; method, kwargs...)
_solve_periodic(::Val, ham, nocc; kwargs...) = throw(ArgumentError("unavailable periodic method"))
function _solve_periodic(::Val{:hf}, ham::Union{PeriodicDFHamiltonian,PeriodicTHCFactor}, nocc::Integer; method::Symbol=:hf,
    max_iter::Int=120, tol_scf::Real=1e-10, damping::Real=0.5,
    diis_space::Int=8, gap_tol::Real=1e-8, active::Union{Nothing,PeriodicActiveSpace}=nothing)
    isnothing(active) || throw(ArgumentError("active space requires a composite solver"))
    0 <= nocc <= size(first(ham.h1), 1) || throw(ArgumentError("occupied band count is out of range"))
    max_iter >= 1 || throw(ArgumentError("max_iter must be positive"))
    diis_space >= 2 || throw(ArgumentError("diis_space must be at least two"))
    0 < damping <= 1 || throw(ArgumentError("damping must lie in (0, 1]"))
    tol = _lrfep_positive(tol_scf, "tol_scf")
    _lrfep_positive(gap_tol, "gap_tol")
    reference = _periodic_hf(ham, Int(nocc), max_iter, tol, Float64(damping), diis_space)
    return (; method, energy=reference.energy, hf_energy=reference.energy, correlation_energy=0.0, reference)
end

const _PERIODIC_THERMAL_DEFAULT_METHOD = Ref{Symbol}(:hf)
_periodic_thermal_correlation(::Val{:hf}, args...) = 0.0
_periodic_thermal_correlation(::Val, args...) = throw(ArgumentError("unavailable periodic thermal method"))

"""
    solve_periodic_thermal(ham, electrons_per_cell, beta; method=:hf, kwargs...)

Solve restricted thermal HF with a common chemical potential across the mesh.
Count both spins. Return free energy per primitive cell and the converged
`reference` with internal energy, entropy, occupations and chemical potential.
Matsubara and tail counts are reserved for correlation extensions.
"""
function solve_periodic_thermal(ham::PeriodicDFHamiltonian, electrons_per_cell::Real, beta::Real;
    method::Symbol=_PERIODIC_THERMAL_DEFAULT_METHOD[], n_matsubara::Int=48, n_tail::Int=16, max_iter::Int=160,
    tol_scf::Real=1e-9, damping::Real=0.5, diis_space::Int=8)
    bf = _orbital_beta(beta)
    ne = Float64(electrons_per_cell)
    0 <= ne <= 2size(first(ham.h1), 1) || throw(ArgumentError("electron count exceeds the periodic bands"))
    n_matsubara >= 1 && n_tail >= 1 || throw(ArgumentError("require positive Matsubara and tail counts"))
    max_iter >= 1 && diis_space >= 2 || throw(ArgumentError("invalid thermal SCF iteration or DIIS limit"))
    0 < damping <= 1 || throw(ArgumentError("damping must lie in (0, 1]"))
    reference = _periodic_thermal_reference(ham, ne, bf, max_iter, _lrfep_positive(tol_scf, "tol_scf"),
        Float64(damping), diis_space)
    ring = _periodic_thermal_correlation(Val(method), ham, reference, bf, n_matsubara, n_tail)
    return (; method, beta=bf, free_energy=reference.free_energy+ring,
        hf_free_energy=reference.free_energy, ring_free_energy=ring, reference)
end
