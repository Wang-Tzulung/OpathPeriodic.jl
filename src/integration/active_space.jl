"""
    PeriodicActiveSpace(occupied_seeds, virtual_seeds)

Specify fixed orthonormal input-orbital indices to project onto the occupied
and virtual RHF subspaces at every k point. Each set must span independent
vectors after its projection at every k. The columns are symmetrically
orthonormalized within each projected subspace.
"""
struct PeriodicActiveSpace
    occupied::Vector{Int}
    virtual::Vector{Int}

    function PeriodicActiveSpace(occupied, virtual)
        occ, vir = collect(Int, occupied), collect(Int, virtual)
        for indices in (occ, vir)
            !isempty(indices) && all(>(0), indices) && allunique(indices) ||
                throw(ArgumentError("active seed sets must be nonempty with distinct positive indices"))
        end
        return new(occ, vir)
    end
end

function _periodic_project_seeds(subspace, seeds)
    selected = subspace * subspace[seeds, :]'
    metric = eigen(Hermitian(selected' * selected))
    least = first(metric.values)
    least > 1e-9 || throw(ArgumentError("projected active seeds are linearly dependent at a k point"))
    orthogonalizer = metric.vectors * Diagonal(1 ./ sqrt.(metric.values)) * metric.vectors'
    return selected * orthogonalizer, least
end

function _periodic_active_hamiltonian(ham, reference, nocc, active)
    nk = length(ham.h1)
    m = size(first(ham.h1), 1)
    na_occ, na_vir = length(active.occupied), length(active.virtual)
    na_occ <= nocc && na_vir <= m - nocc ||
        throw(ArgumentError("active occupied and virtual counts exceed the RHF subspaces"))
    maximum(active.occupied) <= m && maximum(active.virtual) <= m ||
        throw(ArgumentError("active seed index exceeds the input orbital count"))
    ma = na_occ + na_vir
    dimension = _isdf_sector_dimension(nk * ma, nk * na_occ, nk * na_occ)
    dimension <= 2500 && nk * ma <= 64 ||
        throw(ArgumentError("periodic active FCI needs at most 2500 determinants and 64 orbitals (got $dimension determinants)"))

    active_orbitals = Matrix{ComplexF64}[]
    core_density = Matrix{ComplexF64}[]
    projection_min = Inf
    for C in reference.coefficients
        occupied = view(C, :, 1:nocc)
        virtual = view(C, :, nocc+1:m)
        oa, least_occ = _periodic_project_seeds(occupied, active.occupied)
        va, least_vir = _periodic_project_seeds(virtual, active.virtual)
        push!(active_orbitals, hcat(oa, va))
        push!(core_density, occupied * occupied' - oa * oa')
        projection_min = min(projection_min, least_occ, least_vir)
    end
    core_fock = _periodic_fock(ham, core_density)
    core_energy = _periodic_rhf_energy(ham, core_density, core_fock)
    h1 = [Matrix(Hermitian(A' * fock * A)) for (A, fock) in zip(active_orbitals, core_fock)]
    projected = _periodic_project_df(ham, active_orbitals, h1, core_energy)
    return projected, Int(dimension), projection_min
end

function _periodic_project_df(ham::PeriodicTHCFactor, orbitals, h1, core_energy)
    u = [x*c for (x,c) in zip(ham.collocation,orbitals)]
    nk = length(u)
    ma = size(u[1],2)
    modes = eigen.(Hermitian.(ham.V_fit))
    signs = [modes[i].values for i in ham.q_to_rep]
    factors = [zeros(ComplexF64,ma,ma,length(s),nk) for s in signs]
    for q in 1:nk
        vectors = modes[ham.q_to_rep[q]].vectors
        for a in axes(vectors,2), k in 1:nk
            j = ham.kplusq[k,q]
            w = view(vectors,:,a)
            weights = ham.q_conj[q] ? w : conj.(w)
            factors[q][:,:,a,k] = u[k]' * Diagonal(weights) * u[j]
        end
    end
    return PeriodicDFHamiltonian(ham.mesh,h1,factors,signs,core_energy)
end

function _periodic_project_df(ham::PeriodicDFHamiltonian, active_orbitals, h1, core_energy)
    ma = size(h1[1],1)
    nk = length(h1)
    factors = [Array{ComplexF64}(undef, ma, ma, length(s), nk) for s in ham.signs]
    for (q, block) in enumerate(ham.factors), k in 1:nk
        left, right = active_orbitals[k], active_orbitals[ham.kplusq[k, q]]
        for channel in axes(block, 3)
            factors[q][:, :, channel, k] = left' * view(block, :, :, channel, k) * right
        end
    end
    return PeriodicDFHamiltonian(ham.mesh, h1, factors, ham.signs, core_energy)
end
