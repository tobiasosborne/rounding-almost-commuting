# fixtures.jl — shared deterministic Hamiltonian constructors for the test suite
# (bead rac-8f7.10). Mirror of the sibling
# ../almost-idempotent-channels/julia/AlmostIdempotentChannels.jl/test/fixtures.jl:
# pure-Julia (LinearAlgebra only), deterministic (no RNG except a fixed seed),
# reused across test_cores.jl / test_round.jl / test_apps.jl. NO PYTHON.
#
# THE GROUND-TRUTH FIXTURES (CLAUDE.md Rule 6 — cross-checks over unit tests):
#   * the CONCRETE worked triangle (main.tex:748-910) — the deterministic crown
#     fixture, with the paper's EXPLICIT pivots A_1=X, A_2=|0><0|, A_3=X
#     (main.tex:861,879,894) and the EXPLICIT rounded terms hat_h_ij
#     (main.tex:905-909). The double_pinch / paper-pivot construction reproduces
#     hat_h_ij to ~1e-16 (the SECOND oracle of tools/oracle_triangle.jl, in-line);
#   * the ABSTRACT triangle's gap-or-snap parameters (main.tex:483-535, eta=sqrt(eps));
#   * the eps=0 EXACTLY-commuting triangle (every term diagonal in the shared
#     computational basis -> all pairwise commutators EXACTLY 0; the eps=0 oracle);
#   * the NON-commuting discriminator (the comham non-vacuity probe);
#   * the ADVERSARIAL boundary instance Delta(A) ~ eta (the gapped/degenerate
#     decision is finite-precision-sensitive right at Delta ~= eta, CLAUDE.md callout).
#
# All terms satisfy the thm:transforming-hamiltonian input hypotheses (main.tex:1605):
# Hermitian, ||h_I|| <= 1, 0 <= s < r < n. The kron places qubit s on the HIGH
# (left) factor, matching the librac |i_s i_r> ABI (rac_round.h:92) and Julia kron.

using LinearAlgebra

# ---- 2x2 building blocks (exact entries; the sigma^(a) basis main.tex:1078) ----
const FX  = ComplexF64[0 1; 1 0]      # X = sigma^(1)
const FY  = ComplexF64[0 -im; im 0]   # Y = sigma^(2)
const FZ  = ComplexF64[1 0; 0 -1]     # Z = sigma^(3)
const FI2 = ComplexF64[1 0; 0 1]      # I = sigma^(0)
const FP0 = ComplexF64[1 0; 0 0]      # |0><0|
const FP1 = ComplexF64[0 0; 0 1]      # |1><1|

# ============================================================================
# The CONCRETE worked triangle (main.tex:748, the deterministic crown fixture)
# ============================================================================

# Inputs (main.tex:826-830), qubit s = HIGH factor of the kron (rac_round.h:92):
#   h_{1,2} = X (x) |0><0| + (1/100) Z (x) |1><1|     on (0,1)
#   h_{1,3} = X (x) X                                 on (0,2)
#   h_{2,3} = |0><0| (x) X + (1/100) |1><1| (x) Z     on (1,2)
# The 1/100 Z-basis components are the eps-almost-commuting obstruction
# (||[h_12,h_13]|| = O(1/100), main.tex:756-758). Deterministic — no RNG.
function triangle_hamiltonian()
    h12 = kron(FX, FP0) .+ 0.01 .* kron(FZ, FP1)
    h13 = kron(FX, FX)
    h23 = kron(FP0, FX) .+ 0.01 .* kron(FP1, FZ)
    return RacHamiltonian(3, [
        RacTerm(0, 1, h12; n=3),
        RacTerm(0, 2, h13; n=3),
        RacTerm(1, 2, h23; n=3),
    ])
end

# The paper's HAND-CHOSEN pivots (main.tex:861,879,894): A_1 = X_1, A_2 = |0><0|_2,
# A_3 = X_3. These differ from the mechanical Case-2b argmax pivots that
# round_hamiltonian uses (FINDINGS §A3, api.jl:83-88), so they are the ones that
# reproduce the EXPLICIT hat_h_ij of main.tex:905-909 verbatim.
const TRIANGLE_PIVOTS = (A1=copy(FX), A2=copy(FP0), A3=copy(FX))

# The paper's EXPLICIT rounded terms (main.tex:906-908): the ground truth the
# triangle testset reproduces.
#   hat_h_{1,2} = X_1 (x) |0><0|_2,  hat_h_{1,3} = X_1 (x) X_3,  hat_h_{2,3} = |0><0|_2 (x) X_3.
triangle_hat_h12() = kron(FX, FP0)
triangle_hat_h13() = kron(FX, FX)
triangle_hat_h23() = kron(FP0, FX)

# Pinch ONE 4x4 tensor factor by a 2x2 Hermitian pivot via the PUBLIC pinch verb
# (api_qubit.jl, def:pinching-operator main.tex:1214). For a Hermitian pivot A with
# eigenprojectors E_0,E_1, the per-factor pinch lifted to 4x4 is
#   sum_a (L_a) h (L_a),  L_a = E_a (x) I  (factor 1)  or  I (x) E_a  (factor 2).
# We obtain L_a from the rank-1 eigenprojectors of A (exact 2x2 eigen); the librac
# `pinch` verb is the per-2x2-block oracle the C round path is built on. `which`:
# 1 = HIGH/first factor (qubit s), 2 = LOW/second factor (qubit r).
function pinch_factor(h::AbstractMatrix{ComplexF64}, A::AbstractMatrix{ComplexF64}, which::Int)
    @assert opnorm(A - A') < 1e-12 "pivot must be Hermitian (def:pinching-operator)"
    F = eigen(Hermitian((A + A') / 2))
    @assert abs(F.values[2] - F.values[1]) > 1e-9 "pivot gap Delta(A) must be > 0 (thm:pinch)"
    out = zeros(ComplexF64, 4, 4)
    for a in 1:2
        E = F.vectors[:, a] * F.vectors[:, a]'        # rank-1 eigenprojector E_a
        L = which == 1 ? kron(E, FI2) : kron(FI2, E)
        out .+= L * h * L
    end
    return out
end

# The multi-qubit pinch of a 2-local term (lemma:double-extra-cheese, main.tex:1809):
#   H'_{i,j} = (P_i (x) P_j)(h_{i,j}).
# Pinch factor 1 by Ri, then factor 2 by Rj (the two pinches commute).
double_pinch(h, Ri, Rj) = pinch_factor(pinch_factor(ComplexF64.(h), ComplexF64.(Ri), 1),
                                       ComplexF64.(Rj), 2)

# ============================================================================
# The eps=0 EXACTLY-commuting triangle (the cleanest ground truth, Rule 6)
# ============================================================================

# Every term diagonal in the computational basis (built only from Z, I), so ALL
# pairwise commutators are EXACTLY 0 (terms diagonal in a shared eigenbasis commute).
# Coefficients chosen so ||h|| <= 1 (the largest is 0.5+0.3 = 0.8).
function commuting_triangle()
    h01 = 0.5 .* kron(FZ, FI2) .+ 0.3 .* kron(FI2, FZ)
    h12 = 0.4 .* kron(FZ, FI2) .+ 0.2 .* kron(FI2, FZ)
    h02 = 0.25 .* kron(FZ, FI2) .+ 0.35 .* kron(FI2, FZ)
    return RacHamiltonian(3, [
        RacTerm(0, 1, h01; n=3),
        RacTerm(1, 2, h12; n=3),
        RacTerm(0, 2, h02; n=3),
    ])
end

# A NON-commuting input (X(x)X on (0,1), Z(x)Z on (0,2) — they share qubit 0 and do
# NOT commute once lifted to the 8x8 shared space). Drives the comham non-vacuity
# (residual >> 0): the e^{iHt}=prod e^{ih_i t} factorization FAILS for non-commuting H.
function noncommuting_hamiltonian()
    return RacHamiltonian(3, [
        RacTerm(0, 1, kron(FX, FX); n=3),
        RacTerm(0, 2, kron(FZ, FZ); n=3),
    ])
end

# ============================================================================
# The ADVERSARIAL boundary instance Delta(A) ~ eta (the gap-or-snap knife edge)
# ============================================================================

# A Hermitian 2x2 pivot whose spectral gap is EXACTLY `delta` (eigenvalues
# +/- delta/2): A = (delta/2) X. Right at Delta(A) ~= eta the gapped/degenerate
# decision flips which arm of "gap or snap" fires (CLAUDE.md callout); both arms
# are individually bounded, so the BOUND is robust, but the pinch denominator
# 1/Delta(A) is near-singular when delta is tiny. Used to exercise the thm:pinch
# exact equality at the edge of its operating envelope (rac_pinch.h: Delta >> 1.5e-8).
gap_pivot(delta::Real) = ComplexF64(delta / 2) .* FX

# eta_2 = eps^{1/3}, eta_1 = sqrt(eps + 16 eta_2) (<= 5 eps^{1/6}); the §E3 two-round
# snapping schedule (main.tex:1779). Returned so the boundary tests can place a gap
# RIGHT AT a threshold (Delta ~= eta_2) — the finite-precision-sensitive decision.
function snap_thresholds(eps::Real)
    eta2 = eps^(1 / 3)
    eta1 = sqrt(eps + 16 * eta2)
    return (eta2=eta2, eta1=eta1)
end

# ============================================================================
# Random almost-commuting instances for the bound-certification sweep
# ============================================================================

# A 2-local 3-qubit Hamiltonian whose terms pairwise eps-almost commute by
# CONSTRUCTION: start from the exactly-commuting triangle and add an eps-small
# X-basis perturbation to ONE term (so ||[h_I,h_J]|| = O(eps), the
# thm:transforming-hamiltonian hypothesis). Deterministic given `rng`. Returns the
# RacHamiltonian and a measured upper bound on its pairwise commutator.
function almost_commuting_triangle(rng, eps::Real)
    s = sqrt(eps)                                     # perturbation scale -> ||[.,.]|| = O(eps)
    h01 = 0.5 .* kron(FZ, FI2) .+ 0.3 .* kron(FI2, FZ) .+ s .* kron(FX, FI2)
    h12 = 0.4 .* kron(FZ, FI2) .+ 0.2 .* kron(FI2, FZ)
    h02 = 0.25 .* kron(FZ, FI2) .+ 0.35 .* kron(FI2, FZ)
    # renormalize the perturbed term so ||h|| <= 1 (the unit-norm hypothesis).
    n01 = opnorm(h01)
    n01 > 1 && (h01 ./= n01)
    return RacHamiltonian(3, [
        RacTerm(0, 1, h01; n=3),
        RacTerm(1, 2, h12; n=3),
        RacTerm(0, 2, h02; n=3),
    ])
end

# A GENERIC (NON-classical) eps-almost-commuting Hamiltonian whose rounded output has a
# term of ||hat_h_I|| > 1, exercising the RETURN-PATH norm tolerance (rac-gf8.13). This
# is the compact in-suite replica of docs/plots/grid_scaling_lib.jl:build_struct_grid,
# the construction that first hit the >1-norm output. Mechanism: each term is diagonal
# in a PRODUCT eigenbasis U_s (x) U_r of single-qubit Haar-ish unitaries (so the
# backbone is non-classical but the terms pairwise commute), normalized to UNIT norm
# ||h_I|| = 1, plus a small generic Hermitian perturbation scaled so ||[h_I,h_J]|| <= eps
# (the thm:transforming-hamiltonian hypothesis, main.tex:1607). Because the per-qubit
# pivots differ across the terms sharing a qubit, the lemma:double-extra-cheese
# (main.tex:1809) global pinch reconstruction sums to ||hat_h_I|| > 1 — NOT constrained
# by the theorem, but bounded by 1 + 216 eps^{1/6} (eq:overall-rounding-term-error,
# main.tex:1619). Deterministic given `rng`. Returns (H, cin) with cin = measured
# pairwise commutator (<= eps).
function generic_almost_commuting(rng, n::Integer, edges, eps::Real)
    # NB: the helper closures use FRESH local names (g_, M_) so their assignments do NOT
    # capture/clobber the outer `h0`/`pert` accumulators (a Julia closure-capture trap).
    _runit2(g_) = Matrix(qr(randn(g_, ComplexF64, 2, 2)).Q)          # Haar-ish 2x2 unitary
    _hunit4(g_) = (M_ = randn(g_, ComplexF64, 4, 4); M_ = (M_ + M_') / 2; M_ ./ opnorm(M_))
    U = [_runit2(rng) for _ in 1:n]
    h0 = Vector{Matrix{ComplexF64}}()
    pert = Vector{Matrix{ComplexF64}}()
    for (s, r) in edges
        Q = kron(U[s + 1], U[r + 1])                                # product eigenbasis
        h = Q * Diagonal(randn(rng, 4)) * Q'; h = (h + h') / 2      # diagonal in Q => commutes
        push!(h0, h ./ opnorm(h)); push!(pert, _hunit4(rng))
    end
    mk(raw) = RacHamiltonian(n, [RacTerm(edges[e][1], edges[e][2], raw[e] ./ opnorm(raw[e]); n=n)
                                 for e in eachindex(edges)])
    # shrink the perturbation scale delta until the realized commutator drops to <= eps
    # (so the INPUT honours ||[h_I,h_J]|| <= eps); the backbone alone has cmax ~ 0.
    delta = eps / 8; H = mk(h0); cmax = 0.0
    for _ in 1:60
        H = mk([h0[e] .+ delta .* pert[e] for e in eachindex(edges)])
        cmax = max_pair_commutator(H)
        cmax ≤ eps && return H, cmax
        delta *= (eps / cmax) * 0.9
    end
    return H, cmax
end

# The deterministic K4 instance whose rounding exercises the >1-norm return path
# (rac-gf8.13): 4 qubits, complete graph (6 terms), eps = 1e-2, seed 0x29 -> the
# rounded term on (0,1) reaches ||hat_h_{0,1}|| = 1.101 (the path the flat 216.0 hid).
const GENERIC_K4_EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
generic_norm_gt1_hamiltonian() =
    generic_almost_commuting(MersenneTwister(0x29), 4, GENERIC_K4_EDGES, 1e-2)
