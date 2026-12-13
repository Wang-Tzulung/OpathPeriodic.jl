"""
    PeriodicDFHamiltonian(mesh, h1, factors, signs, E_nn)

Signed density-fitted Hamiltonian on a complete, uniformly weighted
Γ-centered reciprocal mesh. Order the k and q indices as
`CartesianIndices(mesh)`, with Γ at index one. Each `h1[k]` is a Hermitian
one-body matrix in an orthonormal orbital basis. `factors[q][p,r,a,k]` is
auxiliary channel `a` between orbital `p` at k and orbital `r` at k+q,
with momenta taken modulo the mesh. Each q block has its own channel rank
and `signs[q][a]` metric weights, shared by all k in that block.

In second quantization the interaction is `sum(s * :L * L†:) / (2Nk)`,
where `L` is the one-body density operator assembled from a q channel
and `Nk = prod(mesh)`. Supply primitive-cell DF factors (before the
`1/sqrt(Nk)` supercell scaling), a bare one-body term (before the
normal-ordering contraction), and the scalar energy `E_nn` per primitive cell.
"""
struct PeriodicDFHamiltonian
    mesh::NTuple{3,Int}
    h1::Vector{Matrix{ComplexF64}}
    factors::Vector{Array{ComplexF64,4}}
    signs::Vector{Vector{Float64}}
    E_nn::Float64
    kplusq::Matrix{Int}
    transfer::Matrix{Int}
    opposite::Vector{Int}

    function PeriodicDFHamiltonian(mesh::NTuple{3,Integer}, h1::AbstractVector,
        factors::AbstractVector, signs::AbstractVector, E_nn::Real)
        all(>(0), mesh) || throw(ArgumentError("periodic mesh dimensions must be positive"))
        dims = map(Int, mesh)
        nk = foldl(Base.checked_mul, dims)
        length(h1) == length(factors) == length(signs) == nk ||
            throw(DimensionMismatch("one one-body matrix and one factor block are required per mesh point"))
        m = size(first(h1), 1)
        m > 0 || throw(ArgumentError("periodic orbital basis must be nonempty"))
        all(h -> size(h) == (m, m), h1) ||
            throw(DimensionMismatch("all k points must use the same number of orbitals"))
        one_body = [Matrix{ComplexF64}(h) for h in h1]
        all(h -> all(isfinite, h) && isapprox(h, h'; atol=1e-12, rtol=1e-12), one_body) ||
            throw(ArgumentError("one-body k blocks must be finite and Hermitian"))
        all(q -> size(factors[q]) == (m, m, length(signs[q]), nk), 1:nk) ||
            throw(DimensionMismatch("periodic factors must have dimensions (orbitals, orbitals, channels, k points)"))
        blocks = [Array{ComplexF64,4}(block) for block in factors]
        metric = [Vector{Float64}(s) for s in signs]
        all(b -> all(isfinite, b), blocks) && all(s -> all(isfinite, s), metric) ||
            throw(ArgumentError("periodic DF factors and metric weights must be finite"))

        kplusq, transfer, opposite = _periodic_mesh_tables(dims, nk)
        return new(dims, one_body, blocks, metric, _lrfep_finite_energy(E_nn, "E_nn"),
            kplusq, transfer, opposite)
    end
end

function _periodic_mesh_tables(dims, nk)
    points = CartesianIndices(dims)
    index = LinearIndices(dims)
    kplusq = Matrix{Int}(undef, nk, nk)
    transfer = similar(kplusq)
    opposite = Vector{Int}(undef, nk)
    for q in 1:nk
        shift = Tuple(points[q]) .- 1
        negative = ntuple(a -> mod(-shift[a], dims[a]) + 1, 3)
        opposite[q] = index[negative...]
        for k in 1:nk
            point = Tuple(points[k])
            moved = ntuple(a -> mod(point[a] - 1 + shift[a], dims[a]) + 1, 3)
            j = index[moved...]
            kplusq[k, q] = j
            transfer[k, j] = q
        end
    end
    return kplusq, transfer, opposite
end
