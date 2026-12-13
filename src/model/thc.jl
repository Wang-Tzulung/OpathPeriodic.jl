"""Common Bloch orbital samples and signed Hermitian interactions indexed by transfer orbit."""
struct PeriodicTHCFactor
    mesh::NTuple{3,Int}
    h1::Vector{Matrix{ComplexF64}}
    E_nn::Float64
    kplusq::Matrix{Int}
    transfer::Matrix{Int}
    opposite::Vector{Int}
    collocation::Vector{Matrix{ComplexF64}}
    unique_q::Vector{Int}
    q_to_rep::Vector{Int}
    q_conj::Vector{Bool}
    V_fit::Vector{Matrix{ComplexF64}}
    eri_rel_err::Vector{Float64}
end

# Streaming square root of the joint Gram [S T'; T F]. Keeping the QR
# factor permits evaluation of F-H near an exact fit without cancellation.
function _periodic_joint_root(ham, u, q)
    block = ham.factors[q]
    m, _, naux, nk = size(block)
    r = size(u[1], 1)
    width = r + naux
    chunk = max(128, width)
    buf = zeros(ComplexF64, chunk, width)
    root = zeros(ComplexF64, 0, width)
    used = 0
    for k in 1:nk, b in 1:m, a in 1:m
        j = ham.kplusq[k,q]
        used += 1
        for t in 1:r
            buf[used,t] = u[k][t,a] * conj(u[j][t,b])
        end
        for t in 1:naux
            buf[used,r+t] = conj(block[a,b,t,k])
        end
        if used == chunk || (k == nk && a == m && b == m)
            root = qr!(vcat(root, view(buf,1:used,:))).R
            used = 0
        end
    end
    return view(root,:,1:r), view(root,:,r+1:width)
end

"""
    build_periodic_thc_factor(ham; collocation=nothing, rank=nothing, rtol=1e-10)

Fit common-node Bloch THC with one pass per supplied DF block.
The default uses reproducible complex probe orbitals. Each reported relative
Frobenius error measures the stored fit against that transfer's actual input.
A zero target has zero error for a zero fit and infinite error otherwise.
"""
function build_periodic_thc_factor(ham::PeriodicDFHamiltonian; collocation=nothing,
        rank::Union{Nothing,Int}=nothing, rtol::Float64=1e-10)
    nk = length(ham.h1)
    m = size(first(ham.h1),1)
    isfinite(rtol) && rtol >= 0 || throw(ArgumentError("invalid fit tolerance"))
    isnothing(collocation) || length(collocation) == nk ||
        throw(DimensionMismatch("one collocation matrix is required per k point"))
    r = something(rank, collocation === nothing ? m*m : size(first(collocation),1))
    r > 0 || throw(ArgumentError("rank must be positive"))
    rng = Xoshiro(9740198)
    u = collocation === nothing ? [randn(rng,ComplexF64,r,m) for k in 1:nk] :
        [Matrix{ComplexF64}(x) for x in collocation]
    if collocation === nothing
        # Equalize the total orbital-sample weight of each interpolation
        # node. A common row scaling preserves every transfer's pair span.
        scales = sqrt.(sum(vec(sum(abs2,x;dims=2)) for x in u))
        for x in u
            x ./= scales
        end
    end
    length(u) == nk && all(x -> size(x) == (r,m) && all(isfinite,x), u) ||
        throw(DimensionMismatch("expected one finite rank-by-band collocation matrix per k"))
    reps = [q for q in 1:nk if q <= ham.opposite[q]]
    indices = [searchsortedfirst(reps,min(q,ham.opposite[q])) for q in 1:nk]
    reversed = [q > ham.opposite[q] for q in 1:nk]
    centers = Matrix{ComplexF64}[]
    errors = zeros(nk)
    for q in 1:nk
        c,b = _periodic_joint_root(ham,u,q)
        metric = Diagonal(ham.signs[q])
        if !reversed[q]
            w = pinv(c;rtol=sqrt(rtol)) * b
            push!(centers, Matrix(Hermitian(w * metric * w')))
        end
        v = centers[indices[q]]
        reversed[q] && (v = conj.(v))
        # In the joint QR basis this is the same Frobenius residual as
        # 2tr(JHJE)+tr(JEJE), also valid for an imposed opposite-q fit.
        target = b * metric * b'
        residual = norm(target - c * v * c')
        scale = norm(target)
        errors[q] = iszero(scale) ? (iszero(residual) ? 0.0 : Inf) : residual/scale
    end
    return PeriodicTHCFactor(ham.mesh,ham.h1,ham.E_nn,ham.kplusq,ham.transfer,
        ham.opposite,u,reps,indices,reversed,centers,errors)
end
