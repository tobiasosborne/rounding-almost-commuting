/* rac_commutator_tri.c — double-path commutator triangle / sub-multiplicativity
 * bound (Layer 0 leaf). Realizes the RIGHT-HAND SIDE of
 * lem:transitivity-of-almost-commutatitivty (main.tex:999-1004). The arb
 * (certified) path lives in rac_commutator_tri_arb.c so each file stays under the
 * ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * VERBATIM (main.tex:1000-1003):
 *   "Let A,B,C in C^{d x d} be arbitrary matrices. Then,
 *        || [A,C] || <= 2 . ||A-B|| . ||C|| + || [B,C] ||."
 * PROOF (main.tex:1006-1019): [A,C] = [A-B,C] + [B,C] (linearity), then the
 * operator-norm triangle inequality and sub-multiplicativity give
 *   ||[A,C]|| <= ||(A-B)C|| + ||C(A-B)|| + ||[B,C]|| <= 2 ||A-B|| ||C|| + ||[B,C]||.
 *
 * REALIZATION. A,B,C arbitrary 2x2 complex (NOT necessarily Hermitian,
 * main.tex:1000), so every norm is the GENERAL singular-value operator norm:
 *   bound = 2 * ||A-B|| * ||C|| + ||[B,C]||,
 * with ||.|| = rac_2x2_opnorm_d (largest singular value; FROZEN primitive) and
 * ||[.,.]|| = rac_2x2_commutator_norm_d (which routes through rac_2x2_opnorm_d).
 * The constant 2 is EXACT (main.tex:1002 / CLAUDE.md callout): do not loosen it.
 *
 * FAIL-LOUD (Rule 4): the lemma holds for ARBITRARY matrices (main.tex:1000), so
 * there is no Hermiticity or gap precondition to assert; the load-bearing
 * invariant is the inequality ||[A,C]|| <= bound, certified by the test against
 * this realized bound (rac_2x2_opnorm_d already guards its own inputs).
 */
#include "rac/rac_commutator_tri.h"

#include "rac/rac_qubit2x2.h"

double rac_commutator_tri_bound_d(const double _Complex A[4],
                                  const double _Complex B[4],
                                  const double _Complex C[4])
{
    /* AmB = A - B (the (A-B) of [A-B,C], main.tex:1009). */
    double _Complex AmB[4];
    for (int k = 0; k < 4; k++) AmB[k] = A[k] - B[k];

    double normAmB = rac_2x2_opnorm_d(AmB);            /* ||A-B|| */
    double normC = rac_2x2_opnorm_d(C);                /* ||C||   */
    double normBC = rac_2x2_commutator_norm_d(B, C);   /* ||[B,C]|| */

    /* 2 . ||A-B|| . ||C|| + ||[B,C]||  (main.tex:1002; the 2 is EXACT). */
    return 2.0 * normAmB * normC + normBC;
}
