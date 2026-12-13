function _periodic_ov_factors(ham::PeriodicTHCFactor, coefficients, nocc, nvir)
    u = [x*c for (x,c) in zip(ham.collocation,coefficients)]
    nk = length(u)
    forward = Matrix{Matrix{ComplexF64}}(undef,nk,nk)
    dual = similar(forward)
    for q in 1:nk
        v = ham.V_fit[ham.q_to_rep[q]]
        metric = ham.q_conj[q] ? v : conj.(v)
        for k in 1:nk
            j = ham.kplusq[k,q]
            forward[k,q] = hcat((conj.(u[k][:,i]) .* u[j][:,nocc+a]
                for a in 1:nvir for i in 1:nocc)...)
        end
        for k in 1:nk
            j = ham.kplusq[k,q]
            dual[k,q] = metric * hcat((conj.(u[j][:,i]) .* u[k][:,nocc+a]
                for a in 1:nvir for i in 1:nocc)...)
        end
    end
    return forward,dual
end

# Both density orders are needed for the Hermitian, normal-ordered interaction.
# Flatten occupied-virtual pairs consistently in the forward and adjoint blocks.
function _periodic_ov_factors(ham, coefficients, nocc, nvir)
    nk = length(coefficients)
    forward = Matrix{Matrix{ComplexF64}}(undef, nk, nk)
    dual = similar(forward)
    for (q, block) in enumerate(ham.factors), k in 1:nk
        j = ham.kplusq[k, q]
        co, cv = view(coefficients[k], :, 1:nocc), view(coefficients[k], :, nocc+1:size(coefficients[k], 2))
        jo, jv = view(coefficients[j], :, 1:nocc), view(coefficients[j], :, nocc+1:size(coefficients[j], 2))
        rank = length(ham.signs[q])
        ov = Matrix{ComplexF64}(undef, rank, nocc*nvir)
        vo = similar(ov)
        for (channel, sign) in enumerate(ham.signs[q])
            L = view(block, :, :, channel, k)
            ov[channel, :] .= vec(co' * L * jv)
            vo[channel, :] .= sign .* vec(conj.(transpose(cv' * L * jo)))
        end
        forward[k, q], dual[k, q] = ov, vo
    end
    return forward, dual
end

function _periodic_ov_integrals!(out, forward, dual, ki, kj, ka, kb, q, opposite)
    mul!(out, transpose(forward[ki, q]), dual[kb, q], 0.5, 0)
    mul!(out, transpose(dual[ka, opposite]), forward[kj, opposite], 0.5, 1)
    return out
end
