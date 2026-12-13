# Work in the real vector space of Hermitian one-body operators. Rotating the
# signed covariance there preserves the interaction after recomputing its
# normal-ordering correction. It also removes redundant q and -q channels.
function _periodic_marginal_fields(ham::PeriodicDFHamiltonian)
    cells = length(ham.h1)
    bands = size(first(ham.h1), 1)
    m = cells * bands
    h = zeros(ComplexF64, m, m)
    orbitals(k) = ((k-1)*bands+1):(k*bands)
    for k in 1:cells
        h[orbitals(k), orbitals(k)] .= ham.h1[k]
    end
    modes, signs = Matrix{ComplexF64}[], Float64[]
    for (q, factors) in enumerate(ham.factors), (a, s) in enumerate(ham.signs[q])
        iszero(s) && continue
        l = zeros(ComplexF64, m, m)
        for k in 1:cells
            j = ham.kplusq[k, q]
            l[orbitals(k), orbitals(j)] .= view(factors, :, :, a, k)
        end
        push!(modes, (l+l')/(2sqrt(cells)), (l-l')/(2im*sqrt(cells)))
        push!(signs, s, s)
    end
    return h, modes, signs, cells, cells*ham.E_nn
end

function _periodic_marginal_fields(ham::ISDFHamiltonian)
    m = ham.M
    h, scalar = _lrfep_isdf_factor_inputs(ham)
    modes = Matrix{ComplexF64}[
        _lrfep_symmetric_isdf_mode(l, m, 1e-10) for l in ham.L_ops]
    return ComplexF64.(h), modes, ham.lambdas, 1, scalar
end

function _periodic_marginal_covariance(h, modes, signs; isolate_charge=false)
    m = size(h, 1)
    packed = Matrix{Float64}(undef, 2m*m, length(modes))
    for (j, l) in enumerate(modes)
        packed[1:m*m, j] .= real.(vec(l))
        packed[m*m+1:end, j] .= imag.(vec(l))
    end
    isempty(modes) && return Matrix{ComplexF64}[], Float64[]
    # A thin QR keeps the covariance eigensolve in the span of the inputs.
    thin = m > 6 && size(packed, 2) < size(packed, 1)
    factor = thin ? qr(packed) : nothing
    coordinates = thin ? factor.R : packed
    cov = eigen(Symmetric((coordinates .* transpose(signs)) * transpose(coordinates)))
    vectors = thin ? factor.Q * cov.vectors : cov.vectors
    cutoff = 64eps(Float64) * maximum(abs, cov.values)
    indices = sort!(findall(x -> abs(x) > cutoff, cov.values); by=j -> abs(cov.values[j]), rev=true)
    if isolate_charge
        # LAPACK may return a mixture of charge and traceless fields for a
        # repeated signed eigenvalue. Align that eigenspace with I/sqrt(m).
        charge = zeros(2m*m)
        charge[1:m+1:m*m] .= inv(sqrt(m))
        overlaps = vectors' * charge
        pivot = argmax(abs.(overlaps))
        cluster = filter(j -> abs(cov.values[j]-cov.values[pivot]) <= cutoff, indices)
        if length(cluster) > 1
            space = view(vectors,:,cluster)
            coeff = overlaps[cluster]
            if norm(space*coeff-charge) <= 128eps()*m
                coeff ./= norm(coeff)
                coeff[1] += copysign(1.0, coeff[1])
                coeff ./= norm(coeff)
                space .-= 2 .* (space*coeff) * coeff'
            end
        end
    end
    weights = cov.values[indices]
    rotated = Matrix{ComplexF64}[]
    for j in indices
        coordinate = view(vectors, :, j)
        l = reshape(complex.(coordinate[1:m*m], coordinate[m*m+1:end]), m, m)
        push!(rotated, (l+l')*(sqrt(abs(cov.values[j]))/2))
    end
    return rotated, weights
end
