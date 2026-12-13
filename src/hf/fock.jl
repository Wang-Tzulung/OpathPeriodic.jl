function _periodic_thc_fock(ham::PeriodicTHCFactor, density)
    u = ham.collocation
    nk = length(u)
    d = [x * p * x' for (x,p) in zip(u,density)]
    charge = sum(diag(x) for x in d)
    potential = 2 .* real.(conj.(ham.V_fit[1]) * charge)
    field = [Matrix{ComplexF64}(Diagonal(potential/nk)) for k in 1:nk]
    for (index,q) in enumerate(ham.unique_q)
        v = ham.V_fit[index]
        weight = (ham.opposite[q] == q ? 0.5 : 1.0)/nk
        for k in 1:nk
            j = ham.kplusq[k,q]
            @. field[k] -= weight * conj(v) * d[j]
            @. field[j] -= weight * v * d[k]
        end
    end
    return [ham.h1[k] + u[k]' * field[k] * u[k] for k in 1:nk]
end

_periodic_fock(ham::PeriodicTHCFactor,density) = _periodic_thc_fock(ham,density)

function _periodic_fock(ham, density)
    nk = length(density)
    fock = copy.(ham.h1)
    scratch = similar(first(fock))
    skip = falses(nk)
    for (q, block) in enumerate(ham.factors)
        skip[q] && continue
        opposite = ham.opposite[q]
        paired = opposite > q && ham.signs[q] == ham.signs[opposite] &&
            all(view(block,:,:,a,k)' == view(ham.factors[opposite],:,:,a,ham.kplusq[k,q])
                for k in 1:nk for a in axes(block,3))
        paired && (skip[opposite] = true)
        for (channel, sign) in enumerate(ham.signs[q])
            weight = (paired ? 2 : 1) * sign / nk
            if q == 1
                charge = sum(dot(view(block, :, :, channel, k), density[k]) for k in 1:nk)
                for k in 1:nk
                    L = view(block, :, :, channel, k)
                    axpy!(weight * charge, L, fock[k])
                    axpy!(weight * conj(charge), L', fock[k])
                end
            end
            # Differentiate the exchange energy with respect to both k densities.
            for k in 1:nk
                j = ham.kplusq[k, q]
                L = view(block, :, :, channel, k)
                mul!(scratch, L, density[j])
                mul!(fock[k], scratch, L', -weight / 2, 1)
                mul!(scratch, L', density[k])
                mul!(fock[j], scratch, L, -weight / 2, 1)
            end
        end
    end
    return fock
end

function _periodic_rhf_energy(ham, density, fock)
    nk = length(density)
    return ham.E_nn + sum(real(dot(density[k], ham.h1[k] + fock[k])) for k in 1:nk) / nk
end
