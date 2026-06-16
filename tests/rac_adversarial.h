/* rac_adversarial.h — reusable ADVERSARIAL INSTANCE GENERATORS for the rounding-
 * almost-commuting suite (bead rac-a6m.1). An "evil-input corpus": DETERMINISTIC
 * closed-form 2x2 / 4x4 Hermitian generators, each producing a matrix (or a small
 * tuple of matrices) that provably exhibits a named adversarial property as a
 * function of a KNOB. Test/bench infrastructure (lives under tests/, not src/);
 * mirrors the sibling ../almost-idempotent-channels/tests/aic_adversarial.{h,c}.
 *
 * WHY THIS EXISTS (CLAUDE.md Rules 4/6). The happy path is the least useful test.
 * Every rounding routine must be punished by an instance engineered to sit on the
 * boundary of one of its hypotheses: the gapped/degenerate decision Delta >< eta
 * (rac_round_pivot.c, FINDINGS §E2), the near-singular pinch denominator 1/Delta(A)
 * (rac_pinch.c, FINDINGS §C7), the saturated commutator ||[A,B]||=eps
 * (main.tex:993), the zero-straddling norm that triggers arb_sqrt nan (FINDINGS
 * §C8), the eta_1 1-local snapping boundary (main.tex:1788). This module is the
 * curated catalogue of those instances, lifted out of ad-hoc per-test builders so
 * they are reusable AND so each generator's adversarial property is asserted ONCE,
 * centrally, by a self-test (the corpus's own teeth, tests/test_adversarial.c). A
 * generator whose output does NOT vary with its knob, or does NOT achieve the
 * claimed property, is the failure mode to avoid — the recurring "test that can't
 * fail", here at the corpus level. The self-tests assert knob -> property at >= 2
 * knob values (MILD vs LETHAL) so the corpus cannot silently go toothless.
 *
 * DETERMINISM. Every generator is a fixed closed-form construction (no RNG).
 * Repeated calls with the same knob produce bit-identical matrices, so any
 * test/bench built on them is reproducible. Contrast the legacy per-test frand()/
 * rand_herm() helpers this corpus replaces (those stay only where a test genuinely
 * wants a statistical sweep; the boundary instances move HERE).
 *
 * STORAGE LAYOUT (matches include/rac/rac_pauli.h). A 2x2 operator is a length-4
 * row-major `double _Complex` buffer [A00, A01, A10, A11]. A 2-qubit (4x4) operator
 * is a length-16 row-major buffer over the ordered basis |i_s i_r>. Hermitian
 * throughout (the norm is the OPERATOR norm; CLAUDE.md). The caller owns every
 * buffer (a fixed-size C array); the generators only WRITE into them, never
 * allocate.
 *
 * CATALOGUE (5 generators; each cites a main.tex line + a paper/FINDINGS.md §):
 *   (a) rac_adv_gap_at(A, eta, delta)      pivot Delta >< eta straddle
 *                                          main.tex:987 / FINDINGS §E2, §A6
 *   (b) rac_adv_small_gap(A, g)            ill-conditioned pinch 1/Delta(A)
 *                                          main.tex:1232 / FINDINGS §C7
 *   (c) rac_adv_maxcomm(A, B, eps)         saturated ||[A,B]|| = eps
 *                                          main.tex:993 / FINDINGS §C9
 *   (d) rac_adv_near_commuting(A, B, r)    zero-straddling ||[A,B]|| ~ r
 *                                          main.tex:996 / FINDINGS §C8
 *   (e) rac_adv_almost_1local(h, eta)      near-1-local 4x4 snap term at eta_1
 *                                          main.tex:1788 / FINDINGS §E5
 *
 * API SHAPE. Each generator takes caller-managed fixed-size `double _Complex`
 * output buffer(s) (4 for a 2x2, 16 for a 4x4) plus its knob(s). No prec argument:
 * these are double-path instances (the prec=53 anchor); the arb path consumes them
 * via rac_2x2_d_to_acb_mat when a certified ball is wanted. No global state.
 */
#ifndef RAC_ADVERSARIAL_H
#define RAC_ADVERSARIAL_H

#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* (a) rac_adv_gap_at — NEAR-THRESHOLD gap pivot (main.tex:987 "A is eta-gapped if
 * Delta(N) >= eta"; the gapped/degenerate decision Delta >< eta in
 * rac_round_select_pivots, rac_round_pivot.c:63/106/113; FINDINGS §E2 the pivot
 * ratio, §A6 the gap convention). Produces a 2x2 real-diagonal Hermitian
 *   A = diag(-(eta+delta)/2, (eta+delta)/2),
 * so Delta(A) = eta + delta EXACTLY (the gap of a diagonal Hermitian is |a-d|).
 * KNOBS eta > 0 (the threshold) and delta (signed offset): delta > 0 puts A just
 * ABOVE the threshold (the "gapped" arm fires, R_i = A); delta < 0 puts it just
 * BELOW (the "snap/identity" arm fires); delta == 0 sits EXACTLY on the boundary
 * (the finite-precision-sensitive case CLAUDE.md flags). `A` must be length 4.
 * Adversarial property: Delta(A) - eta = delta (within rounding), so a wrong-branch
 * bug at the Delta >< eta comparison shows up as the SIGN of delta flipping which
 * pivot arm the rounding takes. A non-diagonal variant (a rotated A with the same
 * gap) is intentionally NOT used here: the gap is a unitary invariant, so the
 * diagonal form is the cleanest oracle for the COMPARISON; rotation is exercised by
 * (b) where it drives the conditioning. */
void rac_adv_gap_at(double _Complex A[4], double eta, double delta);

/* (b) rac_adv_small_gap — ILL-CONDITIONED pinch pivot (main.tex:1232,
 * thm:pinch ||B - P_A(B)|| = ||[B,A]|| / Delta(A) is an EXACT equality; the
 * 1/Delta(A) denominator is the conditioning hazard, FINDINGS §C7). Produces a 2x2
 * Hermitian pivot with spectral gap Delta(A) = g but a NON-trivial eigenbasis and
 * an O(1) diagonal SHIFT — the two anti-vacuity channels FINDINGS §C7 names:
 *   A = s I + (g/2) ( cos(2t) Z + sin(2t) X ),   s = 1/2, t = pi/8,
 * i.e. A = [[ s + (g/2)cos2t,  (g/2)sin2t ],
 *           [ (g/2)sin2t,      s - (g/2)cos2t ]],   Delta(A) = g EXACTLY.
 * The O(1) shift s makes [B,A] cancel O(1) terms to an O(g) result (the RHS
 * "shift" channel), and the off-diagonal makes A ROTATED (the LHS "rotation"
 * channel); a diagonal shift-free pivot would pinch exactly and make a
 * near-threshold pinch test VACUOUS (FINDINGS §C7). KNOB g in (0, 1]: g ~ O(1) is
 * MILD (well-conditioned), g down to ~sqrt(DBL_EPSILON) ~ 1.5e-8 is LETHAL (the
 * pinch equality holds to only ~DBL_EPSILON/g ~ half machine precision; the
 * operating envelope FINDINGS §C7 fixes). `A` must be length 4. Adversarial
 * property: Delta(A) = g EXACTLY (so 1/Delta(A) = 1/g, the named ill-conditioning),
 * AND A is both rotated and shifted (off-diagonal != 0, trace = 2s = 1 != 0). */
void rac_adv_small_gap(double _Complex A[4], double g);

/* (c) rac_adv_maxcomm — MAXIMALLY-NON-COMMUTING 2x2 pair (main.tex:993
 * "A, B eps-almost commute if ||[A,B]|| <= eps"; the saturating witness that makes
 * the hypothesis ||[h_I,h_J]|| <= eps TIGHT, FINDINGS §C9 the qubit slack). For
 * 2x2 the commutator of two unit-norm Hermitians is maximized by the anticommuting
 * Paulis: [X, Y] = 2 i Z so ||[X, Y]|| = 2 (main.tex:989-991). Scaling X by eps/2
 * gives ||[ (eps/2) X, Y ]|| = eps EXACTLY:
 *   A = (eps/2) X = [[0, eps/2], [eps/2, 0]],   B = Y = [[0, -i], [i, 0]].
 * KNOB eps in [0, 2] (the commutator budget; eps <= 2 keeps ||A|| = eps/2 <= 1 the
 * paper's unit-norm regime, main.tex:1110). `A`, `B` must each be length 4.
 * Adversarial property: ||[A,B]|| = eps EXACTLY (the budget is SATURATED, the
 * tightest input for any routine assuming eps-almost-commutation), with ||A|| =
 * eps/2 and ||B|| = 1 both <= 1. eps = 0 REDUCTION: A = 0, [A,B] = 0 exactly (the
 * exact-commuting oracle, CLAUDE.md). */
void rac_adv_maxcomm(double _Complex A[4], double _Complex B[4], double eps);

/* (d) rac_adv_near_commuting — ZERO-STRADDLING commutator (main.tex:996
 * "[A,B] = 0 ... A commutes with B"; the arb_sqrt-of-a-near-zero-norm trigger,
 * FINDINGS §C8 / §C8 ROOT FIX). Produces a 2x2 Hermitian pair whose commutator
 * norm is a small TUNABLE r approaching zero, so the certified op-norm ball
 * ||[A,B]|| = sqrt(lambda_max([A,B]^dag[A,B])) straddles 0 as r -> 0 (the case that
 * returned nan +/- inf under arb_sqrt before arb_sqrtpos):
 *   A = Z = diag(1, -1),   B = Z + r X = [[1, r], [r, -1]],
 * so [A, B] = [Z, r X] = r [Z, X] = r (2 i Y), giving ||[A,B]|| = 2 r EXACTLY (Z
 * commutes with itself; only the r X part contributes). KNOB r >= 0: r ~ O(1) is
 * MILD (a genuinely non-zero, well-separated commutator norm), r -> 0 is LETHAL
 * (the norm ball collapses onto 0, the §C8 straddle). `A`, `B` must each be length
 * 4. Adversarial property: ||[A,B]|| = 2 r EXACTLY, monotone in r and -> 0 as
 * r -> 0 (the zero-straddler). r = 0 REDUCTION: B = Z = A, [A,B] = 0 EXACTLY (the
 * exact-commuting oracle; the certified residual must be a tight UPPER BOUND, not a
 * ball CONTAINING 0 — FINDINGS §C8). */
void rac_adv_near_commuting(double _Complex A[4], double _Complex B[4], double r);

/* (e) rac_adv_almost_1local — NEAR-1-LOCAL 4x4 snap term at the eta_1 boundary
 * (main.tex:1788 eta_1 = sqrt(eps + 16 eta_2) <= 5 eps^{1/6}, the level-1 snapping
 * gap; thm:snapping-2-local-hamiltonian-term, main.tex:1570; FINDINGS §E5 the
 * H^snp_1 bookkeeping). Produces a 4x4 Hermitian 2-local term that is ALMOST
 * 1-local: it is a tensor A (x) B where the second factor B has spectral gap
 * EXACTLY eta straddling the level-1 snapping threshold eta_1, so STEP B's
 * gapped/degenerate decision on the second qubit sits on its boundary:
 *   A = (1/2)(I + Z) = diag(1, 0)   (a fixed rank-1 first factor, gap 1, gapped),
 *   B = diag(1 - eta/2, 1 + eta/2)  (second factor, gap = eta EXACTLY),
 *   h = A (x) B  (length-16 row-major Kronecker product on |i_s i_r>).
 * For eta below eta_1 the second factor would be snapped to lambda_max(B) I (the
 * term becomes 1-local on the first qubit, error <= 4 eta_2 + 4 eta_1,
 * main.tex:1788/1790); for eta >= eta_1 it is left gapped. KNOB eta > 0 (the
 * second-factor gap; sweep around eta_1 = sqrt(eps + 16 eps^{1/3})). `h` must be
 * length 16. Adversarial property: h is Hermitian, ||h|| <= 1 (||A|| = ||B|| <= 1
 * for eta <= 2 since A, B are PSD <= 1; the product norm is the product), the
 * SECOND-factor gap is EXACTLY eta (the eta_1-boundary quantity), and the FIRST
 * factor is firmly gapped (gap 1), so STEP B's decision turns only on eta vs eta_1
 * — the named near-1-local boundary. eta = 0 REDUCTION: B = diag(1,1) = I, so
 * h = A (x) I is EXACTLY 1-local on the first qubit (the snapped target, the
 * oracle). */
void rac_adv_almost_1local(double _Complex h[16], double eta);

#ifdef __cplusplus
}
#endif

#endif /* RAC_ADVERSARIAL_H */
