# Return a normalized exponential action and its removed logarithmic scale.
function _periodic_krylov_exp(action, x, time)
    d = length(x)
    steps = min(20, d)
    basis = zeros(ComplexF64, d, steps)
    basis[:,1] .= x/norm(x)
    diag, off = Float64[], Float64[]
    for j in 1:steps
        v = view(basis, :, j)
        w = action(v)
        action_norm = norm(w)
        push!(diag, real(dot(v,w)))
        for i in 1:j
            u = view(basis, :, i)
            axpy!(-dot(u,w), u, w)
        end
        b = norm(w)
        (j == steps || b <= 16eps()*action_norm) && break
        push!(off, b)
        basis[:,j+1] .= w/b
    end
    e = eigen(SymTridiagonal(diag, off))
    scale = maximum(real(time)*v for v in e.values)
    coeff = e.vectors * (exp.(time .* e.values .- scale) .* e.vectors[1,:])
    v = view(basis, :, eachindex(diag))*coeff
    magnitude = norm(v)
    return v/magnitude, scale+log(magnitude)+log(norm(x))
end

function _periodic_dense_action(action, d)
    unit = zeros(ComplexF64, d)
    matrix = similar(unit, d, d)
    for j in 1:d
        unit[j] = 1
        matrix[:,j] .= action(unit)
        unit[j] = 0
    end
    return eigen(Hermitian(matrix))
end
