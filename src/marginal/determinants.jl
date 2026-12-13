function _periodic_marginal_spin_basis(m, n)
    masks = _enumerate_bitmasks(m, n)
    indices = Dict(mask => i for (i, mask) in enumerate(masks))
    occupations = [_occ_list(mask, m) for mask in masks]
    return (; masks, indices, occupations)
end

function _periodic_marginal_spin_matrix(l, basis)
    d = length(basis.masks)
    matrix = zeros(ComplexF64, d, d)
    for (j, mask) in enumerate(basis.masks), i in basis.occupations[j]
        matrix[j, j] += l[i, i]
        source = UInt64(1) << (i-1)
        for a in axes(l, 1)
            dest = UInt64(1) << (a-1)
            iszero(mask & dest) || continue
            row = basis.indices[mask ⊻ source ⊻ dest]
            matrix[row, j] += _single_exc_phase(mask, i, a)*l[a, i]
        end
    end
    return matrix
end

function _periodic_marginal_lift(l, up, down)
    a, b = _periodic_marginal_spin_matrix(l, up), _periodic_marginal_spin_matrix(l, down)
    return kron(Matrix{Float64}(I, size(b)), a) + kron(b, Matrix{Float64}(I, size(a)))
end

# The shift is estimated from the partial deterministic Hamiltonian. Adding
# it back to the background and its scalar keeps the full Hamiltonian fixed.
function _periodic_marginal_sector(h, modes, signs, integrated, up, down, beta)
    m = size(h, 1)
    up_basis, down_basis = _periodic_marginal_spin_basis(m, up), _periodic_marginal_spin_basis(m, down)
    lift(l) = _periodic_marginal_lift(l, up_basis, down_basis)
    background = lift(h)
    d = size(background, 1)
    for a in 1:integrated
        l = lift(modes[a])
        mul!(background, l, l, signs[a]/2, 1)
    end

    reference = eigen(Hermitian(background))
    fields = typeof(reference)[]
    integrated == length(modes) && return reference, fields, 0.0
    thermal_weights = exp.((-beta) .* (reference.values .- first(reference.values)))
    density = reference.vectors * Diagonal(thermal_weights ./ sum(thermal_weights)) * reference.vectors'
    constant = 0.0
    for a in integrated+1:length(modes)
        l = lift(modes[a])
        center = real(dot(density, l))
        axpy!(signs[a]*center, l, background)
        constant -= signs[a]*center^2/2
        for i in 1:d
            l[i, i] -= center
        end
        push!(fields, eigen(Hermitian(l)))
    end
    return eigen(Hermitian(background)), fields, constant
end
