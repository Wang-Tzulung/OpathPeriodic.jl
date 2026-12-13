function _periodic_block_paths!(phases, logs, ham, h, modes, signs, integrated,
    a, b, beta, scalar, multiplicity, P, seed)
    m = size(h, 1)
    up, down = _periodic_marginal_spin_basis(m, a), _periodic_marginal_spin_basis(m, b)
    blocks = _periodic_momentum_blocks(ham, modes[integrated+1:end], up, down)
    maximum(length, blocks) <= 20000 ||
        throw(ArgumentError("determinant block exceeds 20000 states; use sampling=:spa_marginal"))
    hops(l) = (_periodic_spin_hops(l, up), _periodic_spin_hops(l, down))
    drift, fields = hops(h), hops.(modes)
    for (block_id, states) in enumerate(blocks)
        d = length(states)
        body = _periodic_block_lift(drift, states)
        operators = [_periodic_block_lift(op, states; square=j<=integrated) for (j,op) in enumerate(fields)]
        function background(x)
            y = _periodic_apply_lift!(zeros(ComplexF64, d), body, x, 1, false)
            for j in 1:integrated
                _periodic_apply_lift!(y, operators[j], x, signs[j]/2, true)
            end
            return y
        end
        actions = [let op=operators[j]
            x -> _periodic_apply_lift!(zeros(ComplexF64,d), op, x, 1, false)
        end for j in integrated+1:length(fields)]
        if d <= 256
            _periodic_marginal_paths!(phases, logs, _periodic_dense_action(background, d),
                [_periodic_dense_action(f, d) for f in actions], signs[integrated+1:end],
                scalar, multiplicity, beta, P, seed)
            continue
        end
        rng = Xoshiro(seed)
        probes = Xoshiro(seed ⊻ (block_id+65536*(a+16b)))
        tau = beta/P
        amps = sqrt.(complex.((-tau) .* signs[integrated+1:end]))
        order = vcat(eachindex(actions), reverse(1:length(actions)-1))
        for path in eachindex(logs)
            noise = randn(rng, length(order), P)
            # With no residual fields each of the 24 observations is one probe.
            repeats = isempty(actions) ? 1 : 24
            for _ in 1:repeats
                probe = ComplexF64.(ifelse.(rand(probes, Bool, d), 1, -1)) ./ sqrt(d)
                v, offset = probe, 0.0
                if isempty(actions)
                    v, offset = _periodic_krylov_exp(background, probe, -beta)
                else
                    for p in 1:P
                        v, shift = _periodic_krylov_exp(background, v, -tau)
                        offset += shift
                        for (i,j) in enumerate(order)
                            t = amps[j]*noise[i,p]*(j == length(actions) ? 1 : inv(sqrt(2)))
                            v, shift = _periodic_krylov_exp(actions[j], v, t)
                            offset += shift
                        end
                    end
                end
                z = dot(probe,v)
                _periodic_marginal_add!(phases, logs, path, sign(z),
                    log(abs(z))+offset+log(d*multiplicity/repeats)-beta*scalar)
            end
        end
    end
end
