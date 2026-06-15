/* rac_snap_2local.c — double-path snapping of a 2-local Hamiltonian term into a
 * 1-local term (Layer "rac-iu1.9"). Realizes thm:snapping-2-local-hamiltonian-term
 * (main.tex:1570-1577). The arb (certified) path lives in rac_snap_2local_arb.c so
 * each file stays under the ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * GROUND TRUTH + CONSTRUCTION: see rac_snap_2local.h (verbatim theorem + proof).
 * Briefly: decompose h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)
 * (algebra-fact-pauli-decomposition, main.tex:1437); the NOT-(s,eta)-gapped
 * hypothesis gives Delta(A_s^(alpha)) < eta for all alpha (main.tex:1584); snap
 * each to S(A_s^(alpha)) = lambda_max(A_s^(alpha)) I (def:snapping-operator,
 * main.tex:1322) and recompose
 *   hat{h}_r = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha)   (main.tex:1587),
 * a 1-local term on r. The returned cost = sum_alpha Delta(A_s^(alpha)) is the
 * proof's controlling quantity (main.tex:1594): each summand is the EXACT
 * per-component snapping error ||A_s^(alpha) - S(A_s^(alpha))|| (snapping lemma,
 * main.tex:1333), so cost upper-bounds || h - hat{h}_r || and is <= 4 eta.
 *
 * REUSE (CLAUDE.md Law 2): rac_local_pauli_decompose_d for the four components;
 * rac_2x2_snap_d to snap each (returns lambda_max, the diagonal value) and
 * rac_2x2_gap_d for each Delta (the per-component cost); rac_local_pauli_recompose_d
 * with the snapped components to build hat{h}_r. No bespoke linear algebra.
 *
 * PRECONDITION, FAIL-LOUD (Rule 4, no -DNDEBUG): assert h is NOT (s,eta)-gapped via
 * rac_2x2_s_gapped_d before snapping. The theorem holds only under that hypothesis;
 * a (s,eta)-gapped h is a LOUD error (some component gap >= eta would make the
 * snapping cost of that component >= eta, breaking the 4 eta accounting). The same
 * decision asserts h Hermitian transitively.
 */
#include "rac/rac_snap_2local.h"

#include <assert.h>
#include <complex.h>

#include "rac/rac_gapped_pauli.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_snap.h"

double rac_snap_2local_d(const double _Complex h[16], double eta,
                         double _Complex h_hat_r[16])
{
    /* PRECONDITION (Rule 4): the theorem requires h NOT (s,eta)-gapped. A gapped h
     * (some Delta(A_s^(alpha)) >= eta) breaks the 4 eta bound — abort loudly.
     * rac_2x2_s_gapped_d also asserts h Hermitian. */
    assert(rac_2x2_s_gapped_d(h, eta, NULL, NULL) == 0 &&
           "rac_snap_2local: h is (s,eta)-gapped; thm:snapping-2-local hypothesis "
           "(NOT (s,eta)-gapped) is violated");

    /* Decompose h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)
     * (algebra-fact-pauli-decomposition, main.tex:1437). */
    double _Complex As[4][4];
    rac_local_pauli_decompose_d(As, h);

    /* Snap each component to S(A_s^(alpha)) = lambda_max I (main.tex:1322) and
     * accumulate the cost sum_alpha Delta(A_s^(alpha)) (main.tex:1594). */
    double _Complex Ahat[4][4];
    double cost = 0.0;
    for (int a = 0; a < 4; a++) {
        rac_2x2_snap_d(Ahat[a], As[a]);          /* Ahat[a] = lambda_max I_s */
        cost += rac_2x2_gap_d(As[a]);            /* Delta(A_s^(alpha)) >= 0  */
    }

    /* hat{h}_r = sum_alpha S(A_s^(alpha)) (x) sigma_r^(alpha)
     * = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha) (main.tex:1587),
     * 1-local on r (each s-factor is lambda_max I_s). */
    rac_local_pauli_recompose_d(h_hat_r, Ahat);

    return cost;
}
