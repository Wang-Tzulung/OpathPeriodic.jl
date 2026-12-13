# Hermitian field operators are Re(L)=(L+L')/2 and Im(L)=(L-L')/(2i),
# with both operators normalized by sqrt(Nk). Keep the transfer adjacency
# instead of storing an Nk*m square matrix for each Gaussian channel.
function _periodic_thermal_field_data(ham::PeriodicDFHamiltonian, electrons, beta)
    nk = length(ham.h1)
    m = size(first(ham.h1), 1)
    eigs = eigen.(Hermitian.(ham.h1))
    occupations, _, _ = _periodic_fermi(eigs, electrons, beta)
    density = _periodic_fermi_density(eigs, occupations)
    blocks = copy.(ham.h1)
    scalar = nk * ham.E_nn
    centers = zeros(ComplexF64, length(ham.signs[1]))
    for (q, factors) in enumerate(ham.factors), (a, s) in enumerate(ham.signs[q])
        iszero(s) && continue
        center = if q == 1
            2sum(tr(view(factors, :, :, a, k) * density[k]) for k in 1:nk) / sqrt(nk)
        else
            zero(ComplexF64)
        end
        q == 1 && (centers[a] = center)
        scalar -= s * abs2(center) / 2
        for k in 1:nk
            j = ham.kplusq[k, q]
            L = view(factors, :, :, a, k)
            mul!(blocks[k], L, L', -s/(4nk), 1)
            mul!(blocks[j], L', L, -s/(4nk), 1)
            if !iszero(center)
                axpy!(s*conj(center)/(2sqrt(nk)), L, blocks[k])
                axpy!(s*center/(2sqrt(nk)), L', blocks[k])
            end
        end
    end
    one_body = zeros(ComplexF64, nk*m, nk*m)
    for k in 1:nk
        ix = ((k-1)*m+1):(k*m)
        one_body[ix, ix] .= blocks[k]
    end

    packed = [reshape(permutedims(f, (1, 2, 4, 3)), m*m*nk, length(s))
        for (f, s) in zip(ham.factors, ham.signs)]
    amplitudes = [sqrt.(complex.(-s)) for s in ham.signs]
    maxrank = maximum(length, ham.signs)
    coeff_forward = Vector{ComplexF64}(undef, maxrank)
    coeff_adjoint = similar(coeff_forward)
    part_forward = Array{ComplexF64}(undef, m, m, nk)
    part_adjoint = similar(part_forward)
    field_count = 2sum(length, ham.signs)

    function field!(matrix, draws, root_tau)
        fill!(matrix, 0)
        constant = zero(ComplexF64)
        cursor = 0
        for (q, (factors, amps)) in enumerate(zip(packed, amplitudes))
            rank = length(amps)
            iszero(rank) && continue
            for a in 1:rank
                x, y = draws[cursor+a], draws[cursor+rank+a]
                amp = root_tau * amps[a]
                coeff_forward[a] = amp * (x-im*y) / (2sqrt(nk))
                coeff_adjoint[a] = conj(amp * (x+im*y)) / (2sqrt(nk))
                if q == 1
                    constant -= amp * (x*real(centers[a]) + y*imag(centers[a]))
                end
            end
            mul!(vec(part_forward), factors, view(coeff_forward, 1:rank))
            mul!(vec(part_adjoint), factors, view(coeff_adjoint, 1:rank))
            for k in 1:nk
                j = ham.kplusq[k, q]
                @inbounds for r in 1:m, p in 1:m
                    row, col = (k-1)*m+p, (j-1)*m+r
                    matrix[row, col] += part_forward[p, r, k]
                    matrix[col, row] += conj(part_adjoint[p, r, k])
                end
            end
            cursor += 2rank
        end
        return constant
    end

    return (; one_body, scalar, cells=nk, field!, field_count,
        real_fields=any(s -> any(<(0), s), ham.signs))
end

function _periodic_thermal_field_data(ham::ISDFHamiltonian, electrons, beta)
    m = ham.M
    bare, scalar = _lrfep_isdf_factor_inputs(ham)
    eigs = [eigen(Symmetric(bare))]
    occupations, _, _ = _periodic_fermi(eigs, electrons, beta)
    density = only(_periodic_fermi_density(eigs, occupations))
    one_body = ComplexF64.(bare)
    field_count = length(ham.lambdas)
    amplitudes = sqrt.(complex.(-ham.lambdas))
    centers = zeros(field_count)
    factors = Matrix{ComplexF64}(undef, m*m, field_count)
    for (a, (L, s)) in enumerate(zip(ham.L_ops, ham.lambdas))
        mode = _lrfep_symmetric_isdf_mode(L, m, 1e-10)
        centers[a] = 2real(tr(mode * density))
        one_body .+= s .* (centers[a] .* mode - (mode * mode) ./ 2)
        scalar -= s * centers[a]^2 / 2
        factors[:, a] .= vec(mode)
    end
    coeff = Vector{ComplexF64}(undef, field_count)
    function field!(matrix, draws, root_tau)
        coeff .= root_tau .* amplitudes .* draws
        fill!(matrix, 0)
        iszero(field_count) || mul!(vec(matrix), factors, coeff)
        return -sum(centers .* coeff)
    end
    return (; one_body, scalar, cells=1, field!, field_count,
        real_fields=any(<(0), ham.lambdas))
end
