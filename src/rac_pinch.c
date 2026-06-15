/* rac_pinch.c — double-path PINCHING operator P_A (Layer 1). Realizes
 * def:pinching-operator (main.tex:1207-1217) and is the operative side of the
 * headline exact-equality oracle thm:pinch (main.tex:1221-1235). The arb
 * (certified) path lives in rac_pinch_arb.c so each file stays under the ~200 LOC
 * limit (CLAUDE.md Rule 10).
 *
 * DEFINITION (main.tex:1213-1214). For A in Herm(C^2) with spectral decomposition
 * A = lambda_min Pi + lambda_max (I - Pi), and any X in C^{2x2} (general, NOT
 * necessarily Hermitian):
 *     P_A(X) = Pi X Pi + (I - Pi) X (I - Pi).
 * Equivalently (main.tex:1276-1283), in A's eigenbasis this keeps X's diagonal
 * and drops its off-diagonal block.
 *
 * thm:pinch (main.tex:1229-1234, EXACT EQUALITIES) then gives, for any B:
 *     [P_A(B), A] = 0   and   ||B - P_A(B)|| = ||[B,A]|| / Delta(A).
 * These are asserted as VALUES in tests/test_pinch.c (the oracle), not here.
 *
 * REUSE (CLAUDE.md Law 2): Pi is the lambda_min eigenspace projector from
 * rac_2x2_herm_eig_d (the FROZEN Layer-0 primitive, convention main.tex:1240-1248);
 * we do not re-derive the eigendecomposition. (I - Pi) is formed entrywise.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): rac_2x2_herm_eig_d asserts A is Hermitian and,
 * because we request the projector, asserts Delta(A) > 0 — a pinch by a
 * numerically degenerate pivot is a loud error, not a divide-by-near-zero
 * (paper/FINDINGS.md §C1).
 */
#include "rac/rac_pinch.h"

#include "rac/rac_qubit2x2.h"

/* C = X * Y for row-major 2x2 [00,01,10,11]. C must alias neither X nor Y.
 * rac_qubit2x2 does not expose a 2x2 multiply, so this is a private helper (the
 * header notes the primitive is not exported; we add it here, not there). */
static void mat2_mul(double _Complex C[4], const double _Complex X[4],
                     const double _Complex Y[4])
{
    C[0] = X[0] * Y[0] + X[1] * Y[2]; /* (0,0) */
    C[1] = X[0] * Y[1] + X[1] * Y[3]; /* (0,1) */
    C[2] = X[2] * Y[0] + X[3] * Y[2]; /* (1,0) */
    C[3] = X[2] * Y[1] + X[3] * Y[3]; /* (1,1) */
}

void rac_2x2_pinch_d(double _Complex out[4], const double _Complex A[4],
                     const double _Complex B[4])
{
    /* Pi = lambda_min eigenspace projector of A. Requesting Pi asserts A is
     * Hermitian AND Delta(A) > 0 (rac_2x2_herm_eig_d, FINDINGS §C1). */
    double _Complex Pi[4];
    rac_2x2_herm_eig_d(A, NULL, NULL, Pi);

    /* I - Pi (row-major; subtract 1 only on the diagonal). */
    double _Complex Qi[4] = {1.0 - Pi[0], -Pi[1], -Pi[2], 1.0 - Pi[3]};

    /* P_A(B) = Pi B Pi + (I-Pi) B (I-Pi) (main.tex:1213-1214). */
    double _Complex t[4], PiBPi[4], QiBQi[4];
    mat2_mul(t, Pi, B);       /* Pi B          */
    mat2_mul(PiBPi, t, Pi);   /* Pi B Pi       */
    mat2_mul(t, Qi, B);       /* (I-Pi) B      */
    mat2_mul(QiBQi, t, Qi);   /* (I-Pi) B (I-Pi) */

    for (int k = 0; k < 4; k++) out[k] = PiBPi[k] + QiBQi[k];
}
