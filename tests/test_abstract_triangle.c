/* test_abstract_triangle.c — C consumer of the ABSTRACT-triangle oracle fixture
 * (tools/oracle_abstract_triangle.jl -> tests/oracle_abstract_triangle.inc.h),
 * the SECOND end-to-end oracle flagged missing by paper/FINDINGS.md §A3 and
 * HANDOFF.md:173. Bead rac-4ak.3.
 *
 * GROUND TRUTH (VERBATIM, arXiv:2605.26096, the abstract triangle main.tex:483-535):
 *   (1) eq:almost-commuting-A-B (main.tex:508):
 *         ||[A_1^(a), B_1^(b)]|| <= eps,  for all a,b = 0,1,2,3.
 *   (2) THE PINCH EQUALITY (thm:pinch@1232, an EQUALITY not the overview's "<="
 *       at main.tex:523; paper/FINDINGS.md §A2):
 *         ||B - P_A(B)|| = ||[B,A]|| / Delta(A) .
 *   (3) GAP OR SNAP, eta = sqrt(eps) (main.tex:528-535):
 *         - GAPPED Delta(A) >= eta : pinch, ||hatB-B|| <= eps/eta = sqrt(eps).
 *         - DEGENERATE Delta(A) < eta : snap A -> lambda_max(A) I, and
 *           ||hatA-A|| = Delta(A) < eta  (snapping lemma@1334, an EXACT equality).
 *
 * WHY THIS TEST (Rule 6, cross-checks > unit tests). The independent Julia
 * oracle re-implements the pinch/snap FROM THE PAPER (LinearAlgebra eigen, NOT a
 * ccall); this C test re-checks the SAME equalities through librac
 * (rac_2x2_pinch_d / rac_2x2_snap_d / rac_2x2_gap_d / rac_2x2_commutator_norm_d).
 * Agreement of two INDEPENDENT realizations in two LANGUAGES on the abstract-
 * triangle Pauli matrices is the cross-check; a divergence is a real finding, not
 * something to tune away. The oracle's generator already ASSERTS its own
 * equalities before emitting, so a poisoned fixture cannot reach this test.
 *
 * Every assertion checks a VALUE or a paper equality, never "no crash" (Rule 5).
 * Compiled WITHOUT -DNDEBUG so assert() is live (the headers' fail-loud guards).
 */
#include <complex.h>
#include <math.h>
#include <stdio.h>

#include "rac/rac_pinch.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_snap.h"
#include "rac_test.h" /* RAC_CHECK*, rac_test_report */

#include "oracle_abstract_triangle.inc.h" /* the independent Julia fixture */

/* Reassemble a row-major length-4 double _Complex 2x2 from the fixture's split
 * real/imag arrays (the oracle emits re[] and im[] separately, sibling style). */
static void load2x2(double _Complex out[4], const double re[4], const double im[4])
{
    for (int k = 0; k < 4; k++) out[k] = re[k] + im[k] * I;
}

/* ---- (1) GAPPED arm: the EXACT pinch equality through librac --------------- */
/* Reproduce ||B - P_A(B)|| = ||[B,A]||/Delta(A) (thm:pinch@1232) with the
 * library's pinch + gap + commutator-norm, and confirm it matches the Julia
 * oracle's emitted lhs / gap / commutator-norm to ~1e-12. Also re-derive the
 * gap-or-snap branch (Delta(Ag) >= eta) and the gapped bound eps/eta. */
static double test_gapped_arm(void)
{
    double _Complex A[4], B[4], Bhat[4];
    load2x2(A, rac_abs_Ag_re, rac_abs_Ag_im);
    load2x2(B, rac_abs_Bg_re, rac_abs_Bg_im);

    /* gap-or-snap decision (main.tex:530): this fixture is the GAPPED arm. */
    double gap = rac_2x2_gap_d(A);
    RAC_CHECK_MSG(gap >= rac_abs_eta,
                  "gapped fixture must satisfy Delta(Ag)=%.6e >= eta=%.6e", gap, rac_abs_eta);
    RAC_CHECK_MSG(fabs(gap - rac_abs_gap_g) <= 1e-12,
                  "librac Delta(Ag)=%.17g vs oracle %.17g", gap, rac_abs_gap_g);

    /* the EXACT pinch equality (thm:pinch@1232), computed entirely in librac. */
    rac_2x2_pinch_d(Bhat, A, B);
    double _Complex diff[4];
    for (int k = 0; k < 4; k++) diff[k] = B[k] - Bhat[k];
    double lhs = rac_2x2_opnorm_d(diff);       /* ||B - P_A(B)||, general (non-Herm) */
    double cn = rac_2x2_commutator_norm_d(B, A); /* ||[B,A]|| */
    double rhs = cn / gap;                      /* ||[B,A]||/Delta(A) */
    RAC_CHECK_MSG(fabs(lhs - rhs) <= 1e-12,
                  "thm:pinch@1232 EXACT equality: |lhs-rhs|=%.3e (lhs=%.17g rhs=%.17g)",
                  fabs(lhs - rhs), lhs, rhs);

    /* librac must agree with the independent Julia oracle's emitted values. */
    RAC_CHECK_MSG(fabs(lhs - rac_abs_pinch_lhs) <= 1e-12,
                  "librac ||B-P_A(B)||=%.17g vs oracle %.17g", lhs, rac_abs_pinch_lhs);
    RAC_CHECK_MSG(fabs(cn - rac_abs_comm_g) <= 1e-12,
                  "librac ||[B,A]||=%.17g vs oracle %.17g", cn, rac_abs_comm_g);

    /* [P_A(B), A] = 0 (main.tex:1229). */
    double comm_after = rac_2x2_commutator_norm_d(Bhat, A);
    RAC_CHECK_MSG(comm_after <= 1e-12, "[P_A(B),A]=%.3e must be 0 (main.tex:1229)", comm_after);

    /* the gapped budget: ||hatB-B|| <= eps/eta = sqrt(eps) (main.tex:530). */
    double bound = rac_abs_eps / rac_abs_eta;
    RAC_CHECK_MSG(lhs <= bound + 1e-12,
                  "gapped bound ||hatB-B||=%.3e <= eps/eta=%.3e (main.tex:530)", lhs, bound);

    printf("  GAPPED: Delta(Ag)=%.3f>=eta=%.3e, ||B-P_A(B)||=%.3e == ||[B,A]||/Delta=%.3e "
           "(|diff|=%.2e), [P_A(B),A]=%.2e, eps/eta=%.3e\n",
           gap, rac_abs_eta, lhs, rhs, fabs(lhs - rhs), comm_after, bound);
    return fabs(lhs - rhs);
}

/* ---- (2) DEGENERATE arm: the EXACT snap equality through librac ------------ */
/* Reproduce ||A - S(A)|| = Delta(A) (snapping lemma@1334) with the library's snap
 * + gap, confirm it matches the Julia oracle, and confirm the snapped hatA =
 * lambda_max(A) I commutes with the witness B (main.tex:532). */
static double test_degenerate_arm(void)
{
    double _Complex A[4], B[4], Ahat[4];
    load2x2(A, rac_abs_Ad_re, rac_abs_Ad_im);
    load2x2(B, rac_abs_Bd_re, rac_abs_Bd_im);

    /* gap-or-snap decision (main.tex:532): this fixture is the DEGENERATE arm. */
    double gap = rac_2x2_gap_d(A);
    RAC_CHECK_MSG(gap < rac_abs_eta,
                  "degenerate fixture must satisfy Delta(Ad)=%.6e < eta=%.6e", gap, rac_abs_eta);
    RAC_CHECK_MSG(fabs(gap - rac_abs_gap_d) <= 1e-12,
                  "librac Delta(Ad)=%.17g vs oracle %.17g", gap, rac_abs_gap_d);

    /* the EXACT snap equality (snapping lemma@1334): ||A - S(A)|| = Delta(A). */
    double lmax = rac_2x2_snap_d(Ahat, A);
    (void)lmax;
    double _Complex diff[4];
    for (int k = 0; k < 4; k++) diff[k] = A[k] - Ahat[k];
    double lhs = rac_2x2_opnorm_herm_d(diff); /* A - lambda_max I is Hermitian */
    RAC_CHECK_MSG(fabs(lhs - gap) <= 1e-12,
                  "snapping lemma@1334 EXACT equality: ||A-S(A)||=%.17g vs Delta(A)=%.17g",
                  lhs, gap);
    RAC_CHECK_MSG(fabs(lhs - rac_abs_snap_lhs) <= 1e-12,
                  "librac ||A-S(A)||=%.17g vs oracle %.17g", lhs, rac_abs_snap_lhs);

    /* hatA = lambda_max(A) I commutes with EVERYTHING, in particular B (main.tex:532). */
    double comm = rac_2x2_commutator_norm_d(Ahat, B);
    RAC_CHECK_MSG(comm <= 1e-12, "[S(A),B]=%.3e must be 0 (hatA=lambda_max I, main.tex:532)", comm);

    /* the degenerate budget: ||hatA-A|| < eta = sqrt(eps) (main.tex:533). */
    RAC_CHECK_MSG(lhs < rac_abs_eta,
                  "degenerate bound ||hatA-A||=%.3e < eta=%.3e (main.tex:533)", lhs, rac_abs_eta);

    printf("  DEGENERATE: Delta(Ad)=%.3e<eta=%.3e, ||A-S(A)||=%.3e == Delta(A)=%.3e "
           "(|diff|=%.2e), [S(A),B]=%.2e, eta=%.3e\n",
           gap, rac_abs_eta, lhs, gap, fabs(lhs - gap), comm, rac_abs_eta);
    return fabs(lhs - gap);
}

int main(void)
{
    printf("test_abstract_triangle — librac re-checks the abstract-triangle oracle\n");
    printf("  (arXiv:2605.26096, main.tex:483-535); eps=%.3e, eta=%.3e\n",
           rac_abs_eps, rac_abs_eta);
    double rp = test_gapped_arm();
    double rs = test_degenerate_arm();
    printf("  PASS: pinch eq residual %.2e, snap eq residual %.2e (gate 1e-12); "
           "librac == independent Julia oracle on the abstract triangle.\n", rp, rs);
    rac_test_report("test_abstract_triangle");
    return 0;
}
