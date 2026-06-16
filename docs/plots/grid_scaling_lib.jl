# grid_scaling_lib.jl — the INDEPENDENT numerical baselines for grid_scaling.jl (bead
# rac-gf8.10): a sparse 2ⁿ Hamiltonian lift, a Lanczos λ_min with full reorthogonalization,
# and a Julia port of the structured ε-almost-commuting grid builder `build_struct_H`
# (tests/test_round_large_m_scaling.c:238). None of these touch the rounding pipeline — they
# are the SEPARATE-code-path baselines the figure asserts against (Rule 5/6).

# ----------------------------------------------------------------------------
# sparse_lift — the uncapped sparse 2ⁿ tensor-lift of a 2-local RacHamiltonian.
# ----------------------------------------------------------------------------
# The SPARSE counterpart of the dense `hamiltonian_matrix` (ed.jl); same C ABI index map
# (qubit 0 the HIGH bit; a term on (s,r) is 4×4 in |i_s i_r>, pair index 2 i_s + i_r,
# identity on the complement). Used only at n=16 where the dense 2¹⁶×2¹⁶ matrix (64 GB)
# is infeasible but the sparse matrix (≈1.1e6 nonzeros) and Lanczos are cheap.
function sparse_lift(H)
    n = nqubits(H); d = 1 << n
    Ir = Int[]; Jc = Int[]; V = ComplexF64[]
    for t in terms(H)
        s, r = t.s, t.r; h = t.h
        ws = 1 << (n-1-s); wr = 1 << (n-1-r); mask = (~(ws | wr)) & (d-1)
        for base in 0:d-1
            (base & (~mask)) == 0 || continue            # base ranges over complement bits
            for is in 0:1, ir in 0:1
                col = base | (is << (n-1-s)) | (ir << (n-1-r))
                for js in 0:1, jr in 0:1
                    val = h[2*is+ir+1, 2*js+jr+1]
                    val == 0 && continue
                    row = base | (js << (n-1-s)) | (jr << (n-1-r))
                    push!(Ir, row+1); push!(Jc, col+1); push!(V, val)
                end
            end
        end
    end
    return sparse(Ir, Jc, V, d, d)
end

# ----------------------------------------------------------------------------
# classical_ground_energy — λ_min of a COMMUTING (computational-basis-diagonal) H.
# ----------------------------------------------------------------------------
# The rounded Ĥ of a TFIM is the classical Ising chain (diagonal in Z), so its λ_min is
# the smallest diagonal entry of the sparse 2ⁿ lift — NO eigendecomposition, NO dense 2ⁿ×2ⁿ
# matrix (infeasible at n=16: 64 GB). FAIL-LOUD: asserts the off-diagonal is ≤ atol first
# (a non-diagonal H is not classical and must go through Lanczos / dense ED).
function classical_ground_energy(H; atol::Real=1e-9)
    A = sparse_lift(H)
    d = diag(A)
    offnorm = maximum(abs, A - spdiagm(0 => d); init=0.0)
    offnorm ≤ atol || error("classical_ground_energy: H not diagonal (off-diag max |.| = $offnorm)")
    return minimum(real, d)
end

# ----------------------------------------------------------------------------
# lanczos_lambda_min — lowest eigenvalue of a sparse Hermitian by Lanczos.
# ----------------------------------------------------------------------------
# Full reorthogonalization (cheap at these dims; kills the well-known Lanczos ghost-
# eigenvalue / loss-of-orthogonality pathology). Converges when the Ritz value θ stops
# moving (|θ_j − θ_{j-1}| < tol) or the residual β collapses. The Ritz value of a
# tridiagonal Krylov projection lower-bounds nothing in general, but for the LOWEST
# eigenvalue with reorthogonalization it monotonically descends to λ_min; verified against
# the dense `ground_energy` (LinearAlgebra.eigmin) at n=9 (the (a1) cross-check).
function lanczos_lambda_min(A; maxiter::Int=400, tol::Real=1e-12, seed::Int=20240616)
    d = size(A, 1)
    # deterministic seed so the figure is reproducible across runs (no Random import churn).
    rng_state = seed
    nextr() = (rng_state = (1103515245 * rng_state + 12345) & 0x7fffffff; rng_state / 0x7fffffff - 0.5)
    v = ComplexF64[nextr() + nextr()*im for _ in 1:d]; normalize!(v)
    V = Vector{Vector{ComplexF64}}()
    alphas = Float64[]; betas = Float64[]
    vprev = zeros(ComplexF64, d); beta = 0.0; theta_old = Inf
    for j in 1:maxiter
        push!(V, copy(v))
        w = A * v
        alpha = real(dot(v, w)); push!(alphas, alpha)
        w .-= alpha .* v .+ beta .* vprev
        for u in V                                       # full reorthogonalization
            w .-= dot(u, w) .* u
        end
        beta = norm(w)
        theta = eigmin(SymTridiagonal(alphas, betas))
        if beta < 1e-14 || (j > 3 && abs(theta - theta_old) < tol)
            return theta, j
        end
        theta_old = theta
        push!(betas, beta)
        vprev = v; v = w ./ beta
    end
    return eigmin(SymTridiagonal(alphas, betas)), maxiter
end

# ----------------------------------------------------------------------------
# build_struct_grid — Julia port of build_struct_H on a w×w grid edge set.
# ----------------------------------------------------------------------------
# tests/test_round_large_m_scaling.c:238, verbatim recipe:
#   STEP 1 (commuting base): per-qubit random 2×2 unitary U_q; edge (s,r) term diagonal in
#           U_s ⊗ U_r with random eigenvalues  =>  the base commutes EXACTLY.
#   STEP 2 (perturb): h = h0 + δ·P_e, P_e a random unit-norm Hermitian.
#   STEP 3 (rescale): measure the max pairwise commutator (max_pair_commutator); shrink δ
#           by (ε/c)·0.95 until ≤ ε (≤ 40 iters). ε=0 returns the exactly-commuting base.
# Returns (H::RacHamiltonian, measured_max_pair_commutator).  Deterministic seed.
const _GX = ComplexF64[0 1; 1 0]; const _GY = ComplexF64[0 -im; im 0]; const _GZ = ComplexF64[1 0; 0 -1]

# deterministic LCG-backed reals/complex for reproducible figures.
mutable struct _Rng; s::UInt64; end
_r(g::_Rng) = (g.s = 6364136223846793005*g.s + 1442695040888963407; (Float64(g.s >> 11) / Float64(1<<53)) - 0.5)
_rc(g::_Rng) = _r(g) + _r(g)*im

# a Haar-ish random 2×2 unitary: exp(i·θ·(n·σ)) with random axis (enough for a generic basis).
function _rand_unitary2(g::_Rng)
    nx, ny, nz = _r(g), _r(g), _r(g); nn = sqrt(nx^2+ny^2+nz^2) + 1e-30
    nx/=nn; ny/=nn; nz/=nn; θ = 2π*_r(g)
    return cos(θ)*ComplexF64[1 0;0 1] + im*sin(θ)*(nx*_GX + ny*_GY + nz*_GZ)
end

# a random unit-norm 4×4 Hermitian (the perturbation P_e of build_struct_H).
function _rand_herm_unit(g::_Rng)
    P = zeros(ComplexF64, 4, 4)
    for i in 1:4
        P[i,i] = _r(g)
        for j in i+1:4
            z = _rc(g); P[i,j] = z; P[j,i] = conj(z)
        end
    end
    return P ./ opnorm(P)
end

function build_struct_grid(w::Integer, eps::Real)
    edges = grid_edges(w); n = w*w; m = length(edges)
    g = _Rng(UInt64(0x9e3779b97f4a7c15) ⊻ (UInt64(w) * 0x100000001b3))
    U = [_rand_unitary2(g) for _ in 1:n]
    h0 = Vector{Matrix{ComplexF64}}(undef, m); P = Vector{Matrix{ComplexF64}}(undef, m)
    for (e, (s, r)) in enumerate(edges)
        Dg = ComplexF64[ _r(g),_r(g),_r(g),_r(g) ]        # 4 random real eigenvalues
        Q = kron(U[s+1], U[r+1])                           # eigenbasis U_s ⊗ U_r
        h = Q * Diagonal(Dg) * Q'                          # diagonal in U_s⊗U_r => base commutes
        h0[e] = h ./ opnorm(h)
        P[e] = _rand_herm_unit(g)
    end
    mk(raw) = RacHamiltonian(n, [RacTerm(edges[e][1], edges[e][2], raw[e] ./ opnorm(raw[e]); n=n)
                                 for e in 1:m])
    if eps == 0.0
        H = mk(h0)
        return H, max_pair_commutator(H)
    end
    δ = eps / 8.0; cmax = 0.0; H = mk(h0)
    for _ in 1:40
        raw = [h0[e] .+ δ .* P[e] for e in 1:m]
        H = mk(raw)
        cmax = max_pair_commutator(H)
        cmax ≤ eps && return H, cmax
        δ *= (eps / cmax) * 0.95
    end
    return H, cmax
end
