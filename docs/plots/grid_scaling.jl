# grid_scaling.jl — EXP/Obj2: 2D Ising+transverse-field rounding on a square grid:
# ground-energy gap vs exact diagonalization, the certified Weyl bound, the per-term
# error / commutator scaling on structured grids, and the NP-containment boundary.
# (epic rac-gf8, bead rac-gf8.10.)
#
# THE MODEL is the 2-local 2D transverse-field Ising model on a w x w OPEN grid,
# H = -J Σ_⟨ij⟩ Z_i Z_j - h Σ_i X_i (the 2D analog of eq:ising, main.tex:185), built by
# `ising_grid_2d(w, J, h)` (models.jl) with each single-site X folded equally onto the
# deg(i) incident bonds so every term is 2-local (def:k-LH, main.tex:1106). n = w² qubits,
# m = 2w(w-1) bonds. The small-field commuting-Z-base regime is exactly the Bravyi–Vyalyi
# 2-local-CLH-in-NP setting the rounding paper cites (thm:clh-in-np, main.tex:1186; relied
# on, not reproved). (NOT Schuch 2011, which is the 4-local plaquette toric-code-style CLH
# — out of the 2-local rac format; cited for context only, N/A here.)
#
# THREE PARTS (Rule 5/6 — every assertion is against an INDEPENDENT baseline):
#
# (a) ENERGY-GAP vs ED + WEYL BOUND (w ∈ {3,4}, n = 9,16). The exact ground energy
#     λ_min(H) of the FULL quantum Hamiltonian comes from a sparse Lanczos with full
#     reorthogonalization on the 2ⁿ Hamiltonian (an INDEPENDENT path from the rounding
#     pipeline — verified against the dense `ground_energy` (M2 ed.jl, LinearAlgebra.eigmin)
#     at n=9 to < 1e-8); λ_min(Ĥ) of the rounded model is the dense ED of the COMMUTING Ĥ
#     (classical Ising, diagonal). |gap| = |λ_min(H) − λ_min(Ĥ)| is compared against the
#     paper's certified Weyl envelope 216 m ε^{1/6} (eq:rounding-error, main.tex:1619 +
#     lem:spectral-stab Weyl, main.tex:1033): |λ_min(H) − λ_min(Ĥ)| ≤ ‖H − Ĥ‖ ≤ Σ_I
#     ‖ĥ_I − h_I‖ ≤ 216 m ε^{1/6}. The actual gap is ORDERS below the bound (the envelope
#     is loose); both are reported.
#
# (b) PER-TERM ERROR + COMMUTATOR SCALING (structured grids w ∈ {2,3,4,6,9,12}, n→144,
#     ε ∈ {1e-12 … 1e-2}). On each grid we build a STRUCTURED random ε-almost-commuting
#     Hamiltonian by the same recipe as `build_struct_H` in
#     tests/test_round_large_m_scaling.c:238 (per-qubit random unitary U_q; edge term
#     diagonal in U_s⊗U_r so the BASE commutes exactly; perturb by δ·P_e, random unit-norm
#     Hermitian; shrink δ until the measured max pairwise commutator ≤ ε). Round, then assert
#     (i) max_pair_commutator(Ĥ) ≤ 1e-10 (exact commutation, eq:exact-commutation), and
#     (ii) max_I ‖ĥ_I − h_I‖ ≤ 216 ε^{1/6} (eq:overall-rounding-term-error, main.tex:1619)
#     with empirical constant C = max(err)/ε^{1/6} ≪ 216. The per-term error vs ε is fit
#     log–log: SKEPTICISM (Rule 2 — the bead text guessed "slope ≤ 1/6"; the DATA disagrees and
#     we report the data). In this structured almost-commuting family the realized error decays
#     MUCH FASTER than the ε^{1/6} ceiling — at small ε the rounding barely perturbs the nearly-
#     commuting terms (err ~ ε, slope ≈ 1), rising to meet the ceiling only near ε ≈ 1; the
#     fitted slope is ≈ 1.19 (> 1/6). So the bound is INCREASINGLY LOOSE as ε → 0 (C → 0). The
#     provable regression is C ≤ 216 (bound holds, C ≪ 216) AND slope ≥ 1/6 (error decays at
#     least as fast as the ceiling).
#
# (c) NP-CONTAINMENT BOUNDARY (corollary:NP-Containment, main.tex:1896). For the
#     EXACTLY-commuting grid base (ε can be driven to 0; max_pair_commutator = 0) with KKR
#     promise window (a,b) = (0,1), relative gap γ = (b−a)/m (main.tex:1181) and threshold
#     thr = poly_threshold(n, 2) = n^{-2} (rac_npc.h:135), the LIVE `in_np` verb returns the
#     reduced gap γ′ = γ − 432 ε^{1/6} (the constant DOUBLES 216→432; paper/FINDINGS §A6)
#     and the verdict γ′ ≥ thr. Sweeping ε straddles the in-NP boundary; the crossover ε⋆ is
#     where 432 ε^{1/6} = γ − thr. Each accepted instance carries an exactly-commuting Bravyi–
#     Vyalyi witness (thm:clh-in-np, main.tex:1186).
#
# REGRESSION ASSERTS (the bound is the spec, Rule 3; asserted at run time, fail-loud):
#   (a1) Lanczos λ_min(H) == dense ground_energy(H) at n=9 to < 1e-8 (independent ED paths).
#   (a2) λ_min(Ĥ)/s == −J·m EXACTLY (rounding → classical Ising) to 1e-10; max_pair_comm = 0.
#   (a3) |λ_min(H) − λ_min(Ĥ)| ≤ 216 m ε^{1/6} (the certified Weyl envelope), actual ≪ bound.
#   (b1) max_pair_commutator(Ĥ) ≤ 1e-10 on every structured grid/ε (exact commutation).
#   (b2) max_I ‖ĥ_I − h_I‖ ≤ 216 ε^{1/6} on every grid/ε; empirical max C ≤ 216 (C ≪ 216).
#   (b3) the per-term-error-vs-ε log–log slope ≥ 1/6 − 0.02 (error decays ≥ as fast as ceiling).
#   (c1) γ′ == γ − 432 ε^{1/6} to 1e-9; verdict == (γ′ ≥ thr); the sweep STRADDLES the boundary.
# Palette: Tokyo-Night-Storm (mirror of the sibling docs/plots). Two 720 px PNGs into
# docs/src/assets/, plus a committed results file docs/research/data/obj2_grid.md.

using CairoMakie
using RoundingAlmostCommuting
using LinearAlgebra
using SparseArrays
using Printf
import RoundingAlmostCommuting: terms, nqubits, nterms

# ---- unified theme (verbatim from the sibling docs/plots) ----
set_theme!(Theme(
    backgroundcolor = "#24283b",
    textcolor = "#c0caf5",
    Axis = (backgroundcolor="#1f2335", xgridcolor=("#565f89",0.4),
            ygridcolor=("#565f89",0.4), xtickcolor="#565f89", ytickcolor="#565f89",
            leftspinecolor="#565f89", bottomspinecolor="#565f89",
            topspinevisible=false, rightspinevisible=false),
    palette = (color = ["#7dcfff","#9ece6a","#bb9af7","#e0af68","#f7768e","#7aa2f7"],),
    fontsize = 15,
))

include(joinpath(@__DIR__, "grid_scaling_lib.jl"))   # sparse lift + Lanczos + build_struct_H port

const J0 = 1.0

# ============================================================================
# PART (a): 2D Ising+transverse ground-energy gap vs ED + the Weyl envelope
# ============================================================================

# One (w, h) point: build the rescaled 2D TFIM, measure ε, sparse-Lanczos λ_min(H),
# round to the commuting Ĥ, dense λ_min(Ĥ), report the gap and the 216 m ε^{1/6} bound.
function grid_energy_point(w::Int, h::Real)
    H, s = ising_grid_2d(w, J0, h)
    eps = ising_grid_2d_epsilon(w, J0, h)
    m = nterms(H); n = nqubits(H)
    A = sparse_lift(H)
    lmin_H, iters = lanczos_lambda_min(A)          # full quantum λ_min (independent path)
    R = round_hamiltonian(H, eps)
    Hhat = rounded(R)
    lmin_Hhat = classical_ground_energy(Hhat)       # min diagonal of the (diagonal) classical Ĥ
    e_H = lmin_H / s; e_Hhat = lmin_Hhat / s        # physical (un-rescaled) energies
    gap = abs(e_H - e_Hhat)
    bound = 216.0 * m * eps^(1/6)
    return (n=n, m=m, s=s, eps=eps, e_H=e_H, e_Hhat=e_Hhat, gap=gap, bound=bound,
            comm=max_pair_commutator(R), mte=max_term_error(R), iters=iters)
end

println("=== Obj2 (a): 2D Ising+transverse ground-energy gap vs ED + Weyl bound (J=$J0) ===")
ha = 0.2                                           # weak field, well inside the near-CLH regime
gridA = NamedTuple[]
for w in (3, 4)
    p = grid_energy_point(w, ha)
    # (a2) rounding → classical Ising: λ_min(Ĥ)/s = -J·m EXACTLY, exact commutation.
    @assert abs(p.e_Hhat - (-J0 * p.m)) ≤ 1e-10 "λ_min(Ĥ)/s (w=$w) = $(p.e_Hhat) ≠ -J·m = $(-J0*p.m)"
    @assert p.comm ≤ 1e-10 "rounded Ĥ(w=$w) not exactly commuting: max_pair_comm = $(p.comm)"
    # (a3) the certified Weyl envelope holds, and the actual gap is far below it.
    @assert p.gap ≤ p.bound "|gap|(w=$w) = $(p.gap) exceeds the certified 216 m ε^{1/6} = $(p.bound)"
    push!(gridA, p)
    @printf("w=%d n=%d m=%d  ε=%.4f  λ_min(H)/s=%.6f  λ_min(Ĥ)/s=%.6f  |gap|=%.6f  216 m ε^{1/6}=%.1f  (Lanczos %d it)\n",
            w, p.n, p.m, p.eps, p.e_H, p.e_Hhat, p.gap, p.bound, p.iters)
end

# (a1) independent-ED cross-check at n=9: Lanczos == dense ground_energy.
let
    H, s = ising_grid_2d(3, J0, ha)
    lz, _ = lanczos_lambda_min(sparse_lift(H))
    de = ground_energy(H)
    @assert abs(lz - de) ≤ 1e-8 "Lanczos λ_min = $lz disagrees with dense ground_energy = $de at n=9"
    @printf("(a1) n=9 cross-check: Lanczos λ_min=%.10f  dense ground_energy=%.10f  |Δ|=%.2e (< 1e-8) PASS\n",
            lz, de, abs(lz - de))
end

# ============================================================================
# PART (b): per-term error + commutator scaling on structured grids vs ε
# ============================================================================

println("\n=== Obj2 (b): structured-grid per-term error + commutator vs ε (build_struct_H port) ===")
const GRID_W = (2, 3, 4, 6, 9, 12)                  # n = 4,9,16,36,81,144 (m up to 264)
const EPSLIST = (1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2)

# per ε, max over the grids of (per-term error, empirical C = err/ε^{1/6}, max_pair_comm).
maxerr_eps = Float64[]; C_eps = Float64[]; comm_eps = Float64[]
gridB_rows = NamedTuple[]
for eps in EPSLIST
    me = 0.0; mc = 0.0; bigm = 0
    for w in GRID_W
        H, cin = build_struct_grid(w, eps)          # structured random ε-almost-commuting input
        @assert cin ≤ eps + 1e-12 "input commutator $cin > ε=$eps on w=$w (Rule 4)"
        m = nterms(H); bigm = max(bigm, m)
        R = round_hamiltonian(H, eps)
        Hhat = rounded(R)
        # (b1) exact commutation.
        @assert max_pair_commutator(R) ≤ 1e-10 "Ĥ not commuting on w=$w ε=$eps: $(max_pair_commutator(R))"
        mc = max(mc, max_pair_commutator(R))
        # (b2) per-term bound; collect the max per-term error and the empirical constant.
        bound = 216.0 * eps^(1/6)
        for (tin, tout) in zip(terms(H), terms(Hhat))
            err = opnorm(tout.h - tin.h)
            @assert err ≤ bound + 1e-9 "‖ĥ_I − h_I‖ = $err > 216 ε^{1/6} = $bound on w=$w ε=$eps"
            me = max(me, err)
        end
    end
    push!(maxerr_eps, me); push!(C_eps, me / eps^(1/6)); push!(comm_eps, mc)
    push!(gridB_rows, (eps=eps, maxm=bigm, maxerr=me, C=me/eps^(1/6), comm=mc))
    @printf("ε=%.0e  max m=%d  max ‖ĥ−h‖=%.3e  empirical C=err/ε^{1/6}=%.4f (≪216)  max_pair_comm=%.2e\n",
            eps, bigm, me, me/eps^(1/6), mc)
end

# (b3) log–log fit of the max per-term error vs ε. SKEPTICISM (Rule 2 — the bead text
# guessed "slope ≤ 1/6"; the DATA says otherwise and we report the data): on this structured
# almost-commuting family the realized per-term error decays MUCH FASTER than the worst-case
# ε^{1/6} ceiling — at small ε the rounding barely perturbs the (nearly) commuting terms so
# err ~ ε (slope ≈ 1), rising to meet the ceiling only near ε ≈ 1. The fitted slope is ≈ 1.19
# (> 1/6), i.e. the error vanishes at least as fast as ε^{1/6}, so the 216 ε^{1/6} bound is
# INCREASINGLY LOOSE as ε → 0 (the empirical constant C = err/ε^{1/6} → 0). The load-bearing,
# provable regression (Rule 3 — the bound is the spec) is therefore C ≤ 216 (the bound holds,
# with C ≪ 216 throughout) AND slope ≥ 1/6 (error decays at least as fast as the ceiling).
le = log.(collect(EPSLIST)); lm = log.(maxerr_eps); nB = length(EPSLIST)
slope_b = (nB*sum(le.*lm) - sum(le)*sum(lm)) / (nB*sum(le.^2) - sum(le)^2)
@assert maximum(C_eps) ≤ 216 "empirical per-term constant max C = $(maximum(C_eps)) exceeds 216 (the bound 216 ε^{1/6} VIOLATED)"
@assert slope_b ≥ 1/6 - 0.02 "per-term-error log–log slope = $slope_b is below 1/6 (error should decay at least as fast as the ε^{1/6} ceiling)"
@printf("(b3) per-term-error vs ε log–log slope = %.4f  (≥ 1/6 = %.4f: error decays at least as fast as the ceiling) PASS\n", slope_b, 1/6)
@printf("(b2) empirical per-term constant C ∈ [%.4g, %.4f] over the sweep (≪ 216; → 0 as ε→0) PASS\n",
        minimum(C_eps), maximum(C_eps))

# ============================================================================
# PART (c): NP-containment boundary sweep on the exactly-commuting grid
# ============================================================================

println("\n=== Obj2 (c): NP-containment boundary (corollary:NP-Containment, main.tex:1896) ===")
const WC = 2                                        # n = 4, m = 4 (2x2 plaquette); the in_np /
                                                    # aclh_to_clh verbs assemble the full 2^n
                                                    # Hermitian to re-certify commutation, capped
                                                    # at n ≤ 4 (RAC_ACLH_MAX_QUBITS, rac_aclh.h:101).
Hc, cin0 = build_struct_grid(WC, 0.0)               # ε=0 base: commutes to machine zero
# The base is diagonal in U_s⊗U_r (so the terms commute by construction), but the float
# reconstruction Q·Diag·Q' carries round-off, so the measured commutator is machine-zero
# (~1e-16), not bit-for-bit 0.0 (cf. the computational-basis-diagonal np_containment.jl
# fixture, which IS exactly 0.0). ≤ 1e-12 is the suite's exact-commutation tolerance.
@assert cin0 ≤ 1e-12 "the NP base grid must commute to machine zero, got $cin0"
@assert max_pair_commutator(Hc) ≤ 1e-12 "NP fixture max_pair_commutator = $(max_pair_commutator(Hc)) > 1e-12"
mC = nterms(Hc); nC = nqubits(Hc)
ac, bc = 0.0, 1.0
gammaC = (bc - ac) / mC                             # relative gap (b-a)/m (main.tex:1181)
thrC = poly_threshold(nC, 2.0)                      # n^{-2} (rac_npc.h:135)
EPS_C = (1e-30, 1e-25, 1e-22, 1e-20, 1e-18, 1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6)
gammaps = Float64[]; verdicts = Bool[]; margins = Float64[]
for eps in EPS_C
    v = in_np(Hc, eps, ac, bc, thrC)
    # (c1) γ′ = γ − 432 ε^{1/6}; verdict = (γ′ ≥ thr); reduced Ĥ commutes exactly.
    @assert isapprox(v.gamma, gammaC; atol=1e-12) "γ mismatch at ε=$eps"
    @assert isapprox(v.gammap, gammaC - 432 * eps^(1/6); atol=1e-9) "γ′ ≠ γ − 432 ε^{1/6} at ε=$eps"
    @assert v.in_np == (v.margin ≥ 0) "verdict ≠ (margin ≥ 0) at ε=$eps"
    @assert v.max_pair_comm ≤ 1e-10 "reduced Ĥ must commute exactly (the NP witness precondition)"
    push!(gammaps, v.gammap); push!(verdicts, v.in_np); push!(margins, v.margin)
end
eps_star = ((gammaC - thrC) / 432)^6                # crossover: 432 ε^{1/6} = γ − thr
@assert any(verdicts) && !all(verdicts) "the NP sweep must STRADDLE the in-NP boundary"
@printf("n=%d m=%d  γ=(b−a)/m=%.5f  thr=n^{-2}=%.5g  crossover ε⋆=%.3e  (verdicts straddle) PASS\n",
        nC, mC, gammaC, thrC, eps_star)

include(joinpath(@__DIR__, "grid_scaling_plot.jl"))  # the two figures + the results file
