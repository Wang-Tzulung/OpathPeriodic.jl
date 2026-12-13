function _periodic_momentum_blocks(ham, modes, up, down)
    nu, nd = length(up.masks), length(down.masks)
    if ham isa PeriodicDFHamiltonian
        bands = size(first(ham.h1), 1)
        k(i) = cld(i, bands)
        function conserved(l)
            tolerance = 64eps()*norm(l)
            return all(k(i) == k(j) || abs(l[i,j]) <= tolerance for i in axes(l,1) for j in axes(l,2))
        end
        if all(conserved, modes)
            momentum(occ) = foldl((q, i) -> ham.kplusq[q, k(i)], occ; init=1)
            ku, kd = momentum.(up.occupations), momentum.(down.occupations)
            blocks = [Int[] for _ in ham.h1]
            for j in 1:nd, i in 1:nu
                push!(blocks[ham.kplusq[ku[i], kd[j]]], i+(j-1)*nu)
            end
            return filter!(!isempty, blocks)
        end
    end
    return [1:nu*nd]
end

# Column lists of dΓ(l) on one spin sector. In the product basis only one
# spin changes per hop, including when the hop leaves the momentum block.
function _periodic_spin_hops(l, basis)
    columns = [Tuple{Int,ComplexF64}[] for _ in basis.masks]
    for (j, mask) in enumerate(basis.masks)
        diagonal = zero(ComplexF64)
        for i in basis.occupations[j]
            diagonal += l[i,i]
            for a in axes(l, 1)
                if !iszero(l[a,i]) && iszero(mask & (UInt64(1) << (a-1)))
                    target = mask ⊻ (UInt64(1) << (i-1)) ⊻ (UInt64(1) << (a-1))
                    push!(columns[j], (basis.indices[target], _single_exc_phase(mask,i,a)*l[a,i]))
                end
            end
        end
        iszero(diagonal) || push!(columns[j], (j, diagonal))
    end
    return columns
end

function _periodic_block_lift(hops, states; square=false)
    up, down = hops
    nu = length(up)
    # For a square, collect the entire image of L*P, across all momenta.
    rows = square ? Dict{Int,Int}() : Dict(s => i for (i,s) in enumerate(states))
    destinations = Int[]
    values = ComplexF64[]
    starts = Int[1]
    function entry!(s, value)
        row = square ? get!(() -> length(rows)+1, rows, s) : get(rows, s, 0)
        iszero(row) && return
        push!(destinations, row)
        push!(values, value)
    end
    for s in states
        i, j = mod1(s, nu), cld(s, nu)
        for (a, v) in up[i]
            entry!(a+(j-1)*nu, v)
        end
        for (b, v) in down[j]
            entry!(i+(b-1)*nu, v)
        end
        push!(starts, length(values)+1)
    end
    return (; starts, destinations, values, work=zeros(ComplexF64, length(rows)))
end

function _periodic_apply_lift!(y, op, x, scale, square)
    dest = square ? fill!(op.work, 0) : y
    @inbounds for j in eachindex(x)
        for k in op.starts[j]:op.starts[j+1]-1
            dest[op.destinations[k]] += op.values[k]*x[j]*(square ? 1 : scale)
        end
    end
    if square
        @inbounds for j in eachindex(x)
            for k in op.starts[j]:op.starts[j+1]-1
                y[j] += scale*conj(op.values[k])*dest[op.destinations[k]]
            end
        end
    end
    return y
end
