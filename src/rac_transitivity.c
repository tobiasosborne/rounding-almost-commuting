/* rac_transitivity.c — double-path TRANSITIVITY OF COMMUTATIVITY through a gapped
 * qubit pivot, lem:transitivity (main.tex:1373-1396). Layer "rac-iu1.4". The arb
 * (certified) path lives in rac_transitivity_arb.c so each file stays under the
 * ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * LEMMA (main.tex:1373-1378, VERBATIM):
 *   "Let A,B,C \in Herm(C^2) and suppose that B has non-zero spectral gap
 *    Delta(B) = lambda_max(B) - lambda_min(B) > 0. Then,
 *        [A,B] = 0  and  [B,C] = 0  implies  [A,C] = 0."
 *
 * FOOTNOTE (main.tex:1382): if B propto I (Delta(B) = 0) the implication FAILS —
 * any two non-commuting A,C are a counterexample. So Delta(B) > 0 is essential; we
 * fail loud below (Rule 4).
 *
 * REALIZATION (CHECKED residual — this is an implication theorem). We verify the
 * hypotheses fail-loud, then RETURN the conclusion's residual ||[A,C]||:
 *   0. Assert A,B,C Hermitian (the FROZEN rac_2x2 primitives do this as a side
 *      effect of gap / commutator-norm).
 *   1. Assert the ESSENTIAL gap precondition Delta(B) > RAC_TRANS_GAP_TOL. Below it
 *      B is a multiple of I and the lemma is false (footnote). [Done implicitly via
 *      rac_2x2_herm_eig_d when the witness Pi is requested — it asserts Delta(B)>0;
 *      we assert the stronger threshold here explicitly for a clear message.]
 *   2. Assert the commutation hypotheses ||[A,B]||, ||[B,C]|| <= ctol, ctol scaled
 *      by input magnitude like rac_simdiag's COMM_TOL (a genuine commuting pair
 *      carries only rounding-floor non-commutation).
 *   3. Return ||[A,C]|| in operator norm. The lemma guarantees this is 0; the test
 *      certifies it (~1e-12 for O(1) inputs). The proof witness (Pi, a_i, c_i) is
 *      the simultaneous diagonalization of (A,B) and (C,B) in B's UNIQUE basis.
 *
 * REUSE (CLAUDE.md Law 2): Delta(B) from rac_2x2_gap_d, B's unique eigenprojector
 * (the witness basis) from rac_2x2_herm_eig_d — the SAME Layer-0 primitive that
 * rac_simdiag_d uses internally for a gapped pivot (we read the eigenvalues as
 * Rayleigh quotients against that one projector, the fact:sim-diag content) —, and
 * commutator norms from rac_2x2_commutator_norm_d. All FROZEN. No bespoke linear
 * algebra.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): the gap and commutation asserts ARE the spec;
 * each checks a paper (in)equality (a value), never "no crash" (Rule 5).
 */
#include "rac/rac_transitivity.h"

#include <assert.h>
#include <complex.h>

#include "rac/rac_qubit2x2.h"

/* Assert the lem:transitivity hypotheses on (A,B,C) and return ||[A,C]||. Factored
 * so residual_d and witness_d share ONE copy of the fail-loud preconditions. */
static double check_hypotheses_and_residual(const double _Complex A[4],
                                            const double _Complex B[4],
                                            const double _Complex C[4])
{
    /* Step 0+1: the ESSENTIAL gap precondition Delta(B) > tol (main.tex:1374,
     * footnote main.tex:1382). rac_2x2_gap_d asserts B Hermitian as a side effect. */
    assert(rac_2x2_gap_d(B) > RAC_TRANS_GAP_TOL &&
           "rac_transitivity: Delta(B) <= tol (B propto I; lemma FALSE, main.tex:1382)");

    /* Step 2: the commutation hypotheses ||[A,B]||, ||[B,C]|| <= ctol. Scale ctol
     * by input magnitude (rac_2x2_opnorm_herm_d asserts A,B,C Hermitian too). */
    double nA = rac_2x2_opnorm_herm_d(A);
    double nB = rac_2x2_opnorm_herm_d(B);
    double nC = rac_2x2_opnorm_herm_d(C);
    double sAB = nA * nB, sBC = nB * nC;
    double ctolAB = RAC_TRANS_COMM_TOL * (sAB > 1.0 ? sAB : 1.0);
    double ctolBC = RAC_TRANS_COMM_TOL * (sBC > 1.0 ? sBC : 1.0);
    assert(rac_2x2_commutator_norm_d(A, B) <= ctolAB &&
           "rac_transitivity: ||[A,B]|| > tol (hypothesis [A,B]=0 violated)");
    assert(rac_2x2_commutator_norm_d(B, C) <= ctolBC &&
           "rac_transitivity: ||[B,C]|| > tol (hypothesis [B,C]=0 violated)");

    /* Step 3: the conclusion's residual ||[A,C]|| (the lemma guarantees == 0). */
    return rac_2x2_commutator_norm_d(A, C);
}

double rac_transitivity_residual_d(const double _Complex A[4],
                                   const double _Complex B[4],
                                   const double _Complex C[4])
{
    return check_hypotheses_and_residual(A, B, C);
}

double rac_transitivity_witness_d(const double _Complex A[4],
                                  const double _Complex B[4],
                                  const double _Complex C[4],
                                  double _Complex Pi[4], double *a1, double *a2,
                                  double *c1, double *c2)
{
    double res = check_hypotheses_and_residual(A, B, C);

    /* Witness: B is gapped (asserted above), so B's lambda_min projector is the
     * UNIQUE common eigenprojector {Pi, I-Pi} of main.tex:1380 — the lemma's basis.
     * This is EXACTLY the basis fact:sim-diag (rac_simdiag_d) selects when B is the
     * gapped pivot, so we reuse the SAME Layer-0 primitive (rac_2x2_herm_eig_d) it
     * uses internally and read ALL FOUR eigenvalues against the ONE projector PiB,
     * keeping a1,a2,c1,c2 on a single consistent {Pi, I-Pi} (the header contract).
     * A and C are diagonal in this basis (each commutes with B, Delta(B)>0), so the
     * Rayleigh quotient a1 = Tr[PiB A] is exactly A's eigenvalue on PiB's range. */
    double _Complex PiB[4], iPiB[4];
    rac_2x2_herm_eig_d(B, NULL, NULL, PiB);   /* B's unique lambda_min projector */
    for (int k = 0; k < 4; k++)
        iPiB[k] = (k == 0 || k == 3) ? 1.0 - PiB[k] : -PiB[k];
    /* a_i = Tr[PiB A] (Tr[PiB] = 1, exact), main.tex:1383; c_i = Tr[PiB C], 1389. */
    if (a1) *a1 = creal(PiB[0]*A[0] + PiB[1]*A[2] + PiB[2]*A[1] + PiB[3]*A[3]);
    if (a2) *a2 = creal(iPiB[0]*A[0] + iPiB[1]*A[2] + iPiB[2]*A[1] + iPiB[3]*A[3]);
    if (c1) *c1 = creal(PiB[0]*C[0] + PiB[1]*C[2] + PiB[2]*C[1] + PiB[3]*C[3]);
    if (c2) *c2 = creal(iPiB[0]*C[0] + iPiB[1]*C[2] + iPiB[2]*C[1] + iPiB[3]*C[3]);
    if (Pi) for (int k = 0; k < 4; k++) Pi[k] = PiB[k];
    return res;
}
