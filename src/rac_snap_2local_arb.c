/* rac_snap_2local_arb.c — certified (arb/acb) path of snapping a 2-local
 * Hamiltonian term into a 1-local term (thm:snapping-2-local-hamiltonian-term,
 * main.tex:1570-1577). Computes the SAME hat{h}_r and cost = sum_alpha
 * Delta(A_s^(alpha)) as the double path (rac_snap_2local.c) with FLINT arb
 * arithmetic, returning a verified enclosure of the cost and a certified hat{h}_r.
 *
 * GROUND TRUTH + CONSTRUCTION: see rac_snap_2local.h / rac_snap_2local.c. The
 * components come from the FROZEN rac_local_pauli_decompose_arb (main.tex:1437);
 * each snapped to lambda_max I via rac_2x2_snap_arb (def:snapping-operator,
 * main.tex:1322); each gap from rac_2x2_gap_arb (the per-component cost,
 * main.tex:1333); hat{h}_r from rac_local_pauli_recompose_arb (main.tex:1587).
 *
 * PRECONDITION, FAIL-LOUD (Rule 4): assert h is NOT (s,eta)-gapped via
 * rac_2x2_s_gapped_arb. A certified-YES (the gap ball is provably >= eta) is a LOUD
 * error: the theorem hypothesis (NOT (s,eta)-gapped) is then provably violated. An
 * UNDECIDED straddle (the max-gap ball touches eta at this precision, CLAUDE.md
 * gap-vs-eta) is PERMITTED — the bound is robust at the boundary and the cost ball
 * still encloses the true sum_alpha Delta; only a provable YES aborts. The same
 * decision asserts h (numerically) Hermitian.
 */
#include "rac/rac_snap_2local.h"

#include <assert.h>

#include "rac/rac_gapped_pauli.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_snap.h"

void rac_snap_2local_arb(acb_mat_t h_hat_r, arb_t cost, const acb_mat_t h,
                         double eta, slong prec)
{
    /* PRECONDITION (Rule 4): h must NOT be (s,eta)-gapped. A certified-YES is a
     * loud error (hypothesis provably violated); UNDECIDED is tolerated (robust
     * boundary). rac_2x2_s_gapped_arb also asserts h Hermitian. */
    rac_gapped_decision_t dec = rac_2x2_s_gapped_arb(h, eta, NULL, NULL, prec);
    assert(dec != RAC_GAPPED_YES &&
           "rac_snap_2local_arb: h is certifiably (s,eta)-gapped; "
           "thm:snapping-2-local hypothesis (NOT (s,eta)-gapped) is violated");

    /* Decompose h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha) (main.tex:1437). */
    acb_mat_t As[4], Ahat[4];
    for (int a = 0; a < 4; a++) {
        acb_mat_init(As[a], 2, 2);
        acb_mat_init(Ahat[a], 2, 2);
    }
    rac_local_pauli_decompose_arb(As, h, prec);

    /* Snap each component to lambda_max I (main.tex:1322); accumulate the certified
     * cost = sum_alpha Delta(A_s^(alpha)) (main.tex:1594). */
    arb_t g;
    arb_init(g);
    arb_zero(cost);
    for (int a = 0; a < 4; a++) {
        rac_2x2_snap_arb(Ahat[a], As[a], prec);   /* lambda_max I_s */
        rac_2x2_gap_arb(g, As[a], prec);          /* Delta(A_s^(alpha)) */
        arb_add(cost, cost, g, prec);
    }

    /* hat{h}_r = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha) (main.tex:1587),
     * 1-local on r. */
    rac_local_pauli_recompose_arb(h_hat_r, Ahat, prec);

    arb_clear(g);
    for (int a = 0; a < 4; a++) {
        acb_mat_clear(As[a]);
        acb_mat_clear(Ahat[a]);
    }
}
