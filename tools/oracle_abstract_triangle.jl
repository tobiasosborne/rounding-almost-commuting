# oracle_abstract_triangle.jl — INDEPENDENT Julia oracle for the ABSTRACT
# triangle walk-through of Faisal-Natarajan-Poremba, "Rounding Almost Commuting
# Hamiltonians" (arXiv:2605.26096), paper/src/main.tex:483-535. This is the
# SECOND oracle flagged missing by paper/FINDINGS.md §A3 and HANDOFF.md:173.
#
# WHY THIS FILE EXISTS (bead rac-4ak.3). tools/oracle_triangle.jl already pins
# the CONCRETE worked triangle (main.tex:748-910) end to end. The ABSTRACT
# triangle (main.tex:483-535) is a DIFFERENT object: it is the gap-or-snap
# walk-through that establishes the per-component machinery BEFORE any concrete
# numbers. It exercises three results in isolation, each of which the concrete
# oracle only sees fused together:
#
#   (1) eq:almost-commuting-A-B  (main.tex:507-510). With the local Pauli
#       expansions  h_{1,2} = sum_a A_1^(a) (x) sigma_2^(a)  (eq:pauli-decomp-h12,
#       main.tex:500) and  h_{1,3} = sum_b B_1^(b) (x) sigma_3^(b)
#       (eq:pauli-decomp-h13, main.tex:501), the almost-commuting property of the
#       2-local terms PROPAGATES DOWN to the single-qubit coefficient matrices:
#         ||[A_1^(a), B_1^(b)]|| <= eps,  for all a,b = 0,1,2,3.    (main.tex:508)
#       (Formally thm:comm-propagates-down, main.tex:1534; here we verify it
#       directly on the abstract triangle's coefficient matrices.)
#
#   (2) THE PINCH EQUALITY  (main.tex:521-525, thm:pinch@1221). Pinching B by
#       the eigenprojectors {Pi, I-Pi} of A,
#         hat B = Pi B Pi + (I-Pi) B (I-Pi)    (eq:ex-pinchining, main.tex:519)
#       gives  [hat B, A] = 0  and the EXACT distance (paper/FINDINGS.md §A2: the
#       overview writes "<=" at main.tex:523 but thm:pinch@1232 proves "="):
#         ||hat B - B|| = ||[B,A]|| / Delta(A) .                    (main.tex:1232)
#
#   (3) GAP OR SNAP, eta = sqrt(eps)  (main.tex:528-535). With threshold
#       eta in (0,1):
#         - GAPPED  Delta(A) >= eta : pinch B,  ||hat B - B|| <= eps/eta. (main.tex:530)
#         - NEARLY-DEGENERATE Delta(A) < eta : snap A -> hat A = lambda_max(A) I,
#           which commutes with EVERYTHING, and ||hat A - A|| = Delta(A) < eta
#           (snapping lemma@1326, an EXACT equality = Delta(A), main.tex:1334).
#       For eta = sqrt(eps) BOTH arms land a nearby commuting matrix within
#       distance sqrt(eps):  eps/eta = sqrt(eps)  and  eta = sqrt(eps).
#       (main.tex:535.)
#
# This is an INDEPENDENT realization in a DIFFERENT language (Julia
# LinearAlgebra: kron, eigen, svdvals) that RE-IMPLEMENTS the pinch/snap from the
# paper, NOT a ccall into librac. A divergence between this oracle and the C impl
# (tests/test_abstract_triangle.c, which re-checks the SAME equalities through
# rac_2x2_pinch_d / rac_2x2_snap_d / rac_2x2_gap_d) is a real finding (Rules 2,
# 6), not something to tune away.
#
# THE ABSTRACT INSTANCE we use (constructed, not from a worked example — the
# paper's abstract triangle carries no concrete numbers). All quantities are
# pinned to eps so the gap-or-snap threshold eta = sqrt(eps) is exercised on both
# sides. The single-qubit Pauli building blocks are exact entries.
#
# PRECISION. Inputs are exact small rationals / multiples of eps. The pinch is a
# handful of 2x2 complex matmuls and the snap a top-eigenvalue read; residuals
# against the closed-form distances are at the eigen + matmul rounding floor
# (~1e-16), far under the 1e-12 acceptance gate stated in the bead. We assert a
# nonzero spectral gap for every PINCH pivot (thm:pinch@1221 needs a unique
# eigenbasis) and assert the SNAP pivot is genuinely sub-threshold (Delta < eta),
# so a mis-branched gap-or-snap decision is caught loudly, not silently.
#
# MUTATION HOOK (Rule 7). RAC_ORACLE_ABS_MUTATE=pinch widens the gapped pivot's
# claimed gap (divides the asserted Delta(A) by 4) so the exact pinch equality
# ||hat B - B|| = ||[B,A]||/Delta(A) goes RED; =snap negates the snap distance
# target so ||hat A - A|| = Delta(A) goes RED; =prop scales one coefficient
# matrix up so the propagation bound ||[A^a,B^b]|| <= eps is violated. Each makes
# the oracle abort BEFORE emitting, proving the assertions have teeth. The
# default (unset) path is the clean oracle.
#
# RUN (standalone, no ccall, NO PYTHON):
#   julia --project=julia/RoundingAlmostCommuting.jl tools/oracle_abstract_triangle.jl
#   RAC_ORACLE_ABS_MUTATE=pinch julia --project=... tools/oracle_abstract_triangle.jl  # must FAIL loud

using LinearAlgebra
using Printf

# ---- 2x2 building blocks (exact entries; main.tex:498 Pauli basis) ----------
const I2 = ComplexF64[1 0; 0 1]
const X  = ComplexF64[0 1; 1 0]
const Y  = ComplexF64[0 (-im); im 0]
const Z  = ComplexF64[1 0; 0 -1]
const SIG = (I2, X, Y, Z)             # sigma^(0..3), main.tex:498

opnorm2(M) = maximum(svdvals(M))                     # operator norm (CLAUDE.md: op-norm throughout)
gap2(A)    = (e = eigvals(Hermitian((A + A') / 2)); abs(e[2] - e[1]))  # Delta(A), main.tex:1234
cnorm(A, B) = opnorm2(A * B - B * A)                 # ||[A,B]||, main.tex:993

# ---- pinch B by A (def:pinching-operator@1207, eq:ex-pinchining main.tex:519) -
# hat B = Pi B Pi + (I-Pi) B (I-Pi) with Pi, I-Pi the eigenprojectors of A. We
# obtain the eigenprojectors via eigen (LinearAlgebra) and assert a nonzero gap
# so the eigenbasis is unique (thm:pinch@1221 is qubit-only and needs Delta>0).
function pinch(A::Matrix{ComplexF64}, B::Matrix{ComplexF64})
    @assert norm(A - A') < 1e-12 "pinch pivot must be Hermitian (def:pinching-operator)"
    F = eigen(Hermitian((A + A') / 2))
    @assert abs(F.values[2] - F.values[1]) > 1e-9 "pinch pivot gap must be > 0 (thm:pinch@1221)"
    v1 = F.vectors[:, 1]; v2 = F.vectors[:, 2]
    P1 = v1 * v1'; P2 = v2 * v2'
    return P1 * B * P1 + P2 * B * P2
end

# ---- snap A (def:snapping-operator@1319) : hat A = lambda_max(A) I ----------
function snap(A::Matrix{ComplexF64})
    @assert norm(A - A') < 1e-12 "snap input must be Hermitian (def:snapping-operator)"
    e = eigvals(Hermitian((A + A') / 2))
    return maximum(e) * I2
end

# ---- Pauli extraction on the qubit-1 factor of a 2-qubit (4x4) operator ------
# h = sum_a M^(a) (x) sigma^(a) with qubit 1 the HIGH factor; recover M^(a) via
#   M^(a) = (1/2) Tr_2[(I (x) sigma^(a)) h]          (§B1 1/2 rule; main.tex:1437)
# The 1/2 is load-bearing (paper/FINDINGS.md §B1: the printed L1092 expansion
# drops it). Index layout: row-major over (q1 high, q2 low), idx = 2*hi + lo.
function pauli1(h::Matrix{ComplexF64}, a::Int)
    prod = kron(I2, SIG[a + 1]) * h
    out = zeros(ComplexF64, 2, 2)
    for i in 0:1, j in 0:1, k in 0:1
        out[i + 1, j + 1] += prod[2 * i + k + 1, 2 * j + k + 1]
    end
    return out / 2
end

# 3-qubit (8x8) lift of a 2-local term, qubit order 1(high),2(mid),3(low). A term
# on (1,2) tensors identity on qubit 3; a term on (1,3) skips the mid slot.
lift_12(h4) = kron(h4, I2)
function lift_13(h4)
    out = zeros(ComplexF64, 8, 8)
    for i1 in 0:1, i3 in 0:1, j1 in 0:1, j3 in 0:1
        v = h4[2 * i1 + i3 + 1, 2 * j1 + j3 + 1]
        for i2 in 0:1
            out[4 * i1 + 2 * i2 + i3 + 1, 4 * j1 + 2 * i2 + j3 + 1] += v
        end
    end
    return out
end

const MUT = get(ENV, "RAC_ORACLE_ABS_MUTATE", "")

# ======================================================================== #
#  THE ABSTRACT TRIANGLE INSTANCE (constructed; pinned to eps)             #
# ======================================================================== #
# eps fixes the commutator budget; eta = sqrt(eps) is the gap-or-snap threshold
# (main.tex:535). We build a single eps small enough that the 1e-12 gate is met.
const EPS = 1e-4
const ETA = sqrt(EPS)            # main.tex:535

# --- (A) PROPAGATION fixture (eq:almost-commuting-A-B, main.tex:507-510) -----
# Abstract 2-local terms sharing qubit 1: h_{1,2} on (1,2), h_{1,3} on (1,3),
# each a genuine multi-Pauli sum so the propagation inequality is non-vacuous
# (strictly mx < ||[h12,h13]||). The non-commuting pieces are scaled by eps so
# ||[h12,h13]|| <= eps.
function build_propagation()
    A1  = (EPS / 8) * Y; A1p = (EPS / 8) * X        # A_1^(.) coefficients
    B1  = Z;             B1p = (EPS / 8) * X        # B_1^(.) coefficients
    h12 = kron(A1, X) + kron(A1p, Z)                # eq:pauli-decomp-h12 (main.tex:500)
    h13 = kron(B1, X) + kron(B1p, Y)               # eq:pauli-decomp-h13 (main.tex:501)
    return h12, h13
end

# --- (B) GAPPED fixture (main.tex:530): Delta(A) >= eta -> pinch B -----------
# A = Z (gap 2 >> eta). B chosen so ||[A,B]|| = eps exactly: [Z,B] has off-
# diagonal 2*B01, -2*B10, so ||[Z,B]|| = 2*max(|B01|,|B10|) = eps for |B01|=eps/2.
function build_gapped()
    A = 1.0 * Z
    B = ComplexF64[0.3 (EPS/2); (EPS/2) -0.2]
    return A, B
end

# --- (C) NEARLY-DEGENERATE fixture (main.tex:532): Delta(A) < eta -> snap A --
# A = I + (eta/3) Z : gap = 2*eta/3 < eta, so A is sub-threshold and snaps. B = X
# is a witness that the snapped hat A = lambda_max(A) I commutes with everything.
function build_degenerate()
    A = I2 + (ETA / 3) * Z
    B = 1.0 * X
    return A, B
end

# ======================================================================== #
#  ASSERTIONS — must pass BEFORE emitting (fail-loud poison guard)          #
# ======================================================================== #
function check_propagation()
    h12, h13 = build_propagation()
    ch = opnorm2(lift_12(h12) * lift_13(h13) - lift_13(h13) * lift_12(h12))
    ch <= EPS + 1e-12 || error("ABS-ORACLE: setup ||[h12,h13]|| = $ch exceeds eps = $EPS")
    mx = 0.0; arg = (0, 0)
    for a in 0:3, b in 0:3
        c = cnorm(pauli1(h12, a), pauli1(h13, b))
        if c > mx; mx = c; arg = (a, b); end
    end
    if MUT == "prop"
        @warn "RAC_ORACLE_ABS_MUTATE=prop: inflating a coefficient to break propagation"
        mx = 10 * EPS                 # force the bound to fail
    end
    @printf("  (1) propagation eq:almost-commuting-A-B: ||[h12,h13]||=%.3e, max_{a,b} ||[A^a,B^b]||=%.3e at (a,b)=(%d,%d)\n", ch, mx, arg[1], arg[2])
    mx <= EPS + 1e-12 ||
        error("ABS-ORACLE: propagation FAILED, max ||[A^a,B^b]|| = $mx > eps = $EPS (main.tex:508)")
    mx <= ch + 1e-12 ||
        error("ABS-ORACLE: propagation FAILED, max ||[A^a,B^b]|| = $mx > ||[h12,h13]|| = $ch")
    return ch, mx
end

function check_gapped()
    A, B = build_gapped()
    da = gap2(A)
    da >= ETA || error("ABS-ORACLE: gapped fixture has Delta(A) = $da < eta = $ETA (mis-built)")
    Bhat = pinch(A, B)
    lhs = opnorm2(B - Bhat)                          # ||hat B - B||
    g = da
    if MUT == "pinch"
        @warn "RAC_ORACLE_ABS_MUTATE=pinch: corrupting Delta(A) to break the pinch equality"
        g = da / 4                                   # wrong gap -> equality fails
    end
    rhs = cnorm(B, A) / g                            # ||[B,A]|| / Delta(A)  (main.tex:1232)
    res = abs(lhs - rhs)
    comm = cnorm(Bhat, A)                            # [hat B, A] = 0  (main.tex:1229)
    bound = EPS / ETA                                # gapped budget = sqrt(eps) (main.tex:530)
    @printf("  (2) GAPPED pinch (Delta(A)=%.3f>=eta=%.3e): ||hatB-B||=%.3e, ||[B,A]||/Delta=%.3e, |diff|=%.2e, [hatB,A]=%.2e, eps/eta=%.3e\n", da, ETA, lhs, rhs, res, comm, bound)
    res <= 1e-12 ||
        error("ABS-ORACLE: pinch EXACT equality FAILED |lhs-rhs| = $res > 1e-12 (thm:pinch@1232)")
    comm <= 1e-12 ||
        error("ABS-ORACLE: pinched [hatB,A] = $comm != 0 (main.tex:1229)")
    lhs <= bound + 1e-12 ||
        error("ABS-ORACLE: gapped bound ||hatB-B|| = $lhs > eps/eta = $bound (main.tex:530)")
    return da, lhs, rhs, res, comm
end

function check_degenerate()
    A, B = build_degenerate()
    da = gap2(A)
    da < ETA || error("ABS-ORACLE: degenerate fixture has Delta(A) = $da >= eta = $ETA (mis-built)")
    Ahat = snap(A)
    lhs = opnorm2(A - Ahat)                          # ||hat A - A||
    rhs = da                                         # = Delta(A)  (snapping lemma@1334, EXACT)
    if MUT == "snap"
        @warn "RAC_ORACLE_ABS_MUTATE=snap: corrupting the snap distance target"
        rhs = da / 2                                 # wrong target -> equality fails
    end
    res = abs(lhs - rhs)
    comm = cnorm(Ahat, B)                            # hat A = lambda_max I commutes with B
    @printf("  (3) DEGENERATE snap (Delta(A)=%.3e<eta=%.3e): ||hatA-A||=%.3e, Delta(A)=%.3e, |diff|=%.2e, [hatA,B]=%.2e, eta=%.3e\n", da, ETA, lhs, rhs, res, comm, ETA)
    res <= 1e-12 ||
        error("ABS-ORACLE: snap EXACT equality FAILED |lhs-Delta| = $res > 1e-12 (snapping lemma@1334)")
    comm <= 1e-12 ||
        error("ABS-ORACLE: snapped [hatA,B] = $comm != 0 (hat A = lambda_max I, main.tex:532)")
    lhs < ETA ||
        error("ABS-ORACLE: degenerate bound ||hatA-A|| = $lhs >= eta = $ETA (main.tex:533)")
    return da, lhs, comm
end

# ======================================================================== #
#  EMIT — a C fixture header, AFTER the assertions pass (sibling emit-style) #
# ======================================================================== #
function flat_rowmajor4(M::Matrix{ComplexF64})
    re = Float64[]; im = Float64[]
    for p in 1:2, q in 1:2
        push!(re, real(M[p, q])); push!(im, imag(M[p, q]))
    end
    return re, im
end
function wr(io, name, v)
    print(io, "static const double $(name)[] = {")
    print(io, join((@sprintf("%.17e", x) for x in v), ", "))
    println(io, "};")
end
sc(io, name, x) = println(io, "static const double $(name) = $(@sprintf("%.17e", x));")

function emit(io)
    Ag, Bg = build_gapped()
    Ad, Bd = build_degenerate()
    da_g = gap2(Ag); lhs_g = opnorm2(Bg - pinch(Ag, Bg)); comm_g = cnorm(Bg, Ag)
    da_d = gap2(Ad); lhs_d = opnorm2(Ad - snap(Ad))
    println(io, "/* Auto-generated by tools/oracle_abstract_triangle.jl - DO NOT EDIT.")
    println(io, " * INDEPENDENT Julia realization of the ABSTRACT triangle gap-or-snap")
    println(io, " * walk-through (arXiv:2605.26096, main.tex:483-535): the gapped pinch")
    println(io, " * fixture (A,B) with the exact thm:pinch distance ||B-P_A(B)|| =")
    println(io, " * ||[B,A]||/Delta(A) (main.tex:1232), and the nearly-degenerate snap")
    println(io, " * fixture (A) with ||A-S(A)|| = Delta(A) (snapping lemma@1334). The")
    println(io, " * generator ASSERTS both exact equalities (<1e-12), the gap-or-snap")
    println(io, " * threshold eta=sqrt(eps) decision, and the eq:almost-commuting-A-B")
    println(io, " * propagation BEFORE writing. 2x2 matrices, flat ROW-MAJOR [p*2+q].")
    println(io, " * tests/test_abstract_triangle.c re-checks the SAME equalities through")
    println(io, " * librac (rac_2x2_pinch_d / rac_2x2_snap_d / rac_2x2_gap_d). NO PYTHON. */")
    println(io, "#ifndef RAC_ORACLE_ABSTRACT_TRIANGLE_INC_H")
    println(io, "#define RAC_ORACLE_ABSTRACT_TRIANGLE_INC_H\n")
    sc(io, "rac_abs_eps", EPS)
    sc(io, "rac_abs_eta", ETA)
    println(io)
    println(io, "/* GAPPED fixture: pivot Ag (gap >= eta), general Bg -> pinch. */")
    for (tag, M) in (("Ag", Ag), ("Bg", Bg))
        re, im = flat_rowmajor4(M); wr(io, "rac_abs_$(tag)_re", re); wr(io, "rac_abs_$(tag)_im", im)
    end
    sc(io, "rac_abs_gap_g",  da_g)        # Delta(Ag)
    sc(io, "rac_abs_pinch_lhs", lhs_g)    # ||Bg - P_Ag(Bg)||  (expect ||[Bg,Ag]||/Delta(Ag))
    sc(io, "rac_abs_comm_g", comm_g)      # ||[Bg,Ag]||
    println(io)
    println(io, "/* NEARLY-DEGENERATE fixture: pivot Ad (gap < eta), witness Bd -> snap. */")
    for (tag, M) in (("Ad", Ad), ("Bd", Bd))
        re, im = flat_rowmajor4(M); wr(io, "rac_abs_$(tag)_re", re); wr(io, "rac_abs_$(tag)_im", im)
    end
    sc(io, "rac_abs_gap_d",  da_d)        # Delta(Ad)  (= snap distance, exact)
    sc(io, "rac_abs_snap_lhs", lhs_d)     # ||Ad - S(Ad)||  (expect Delta(Ad))
    println(io, "\n#endif /* RAC_ORACLE_ABSTRACT_TRIANGLE_INC_H */")
end

# ======================================================================== #
#  MAIN                                                                     #
# ======================================================================== #
function main()
    println("oracle_abstract_triangle.jl — independent abstract-triangle gap-or-snap")
    println("  (arXiv:2605.26096, main.tex:483-535); eps=$EPS, eta=sqrt(eps)=$ETA; NO ccall.")
    check_propagation()
    check_gapped()
    check_degenerate()
    println("  PASS: propagation + exact pinch equality + exact snap equality + " *
            "eta=sqrt(eps) gap-or-snap, all within 1e-12.")

    out = joinpath(@__DIR__, "..", "tests", "oracle_abstract_triangle.inc.h")
    open(out, "w") do io
        emit(io)
    end
    println("wrote ", normpath(out))
end

main()
