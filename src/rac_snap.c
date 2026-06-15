/* rac_snap.c — the SNAPPING operator S (Layer 1, double + arb paths). Realizes
 * def:snapping-operator (main.tex:1319-1325) and is the operative side of the
 * exact-equality oracle lemma:snapping-hermitian-qubit-hermitian-operator
 * (main.tex:1326-1369). The impl is tiny (S(B) = lambda_max(B) I), so both number
 * paths fit here under the ~200 LOC limit (CLAUDE.md Rule 10) — no separate
 * rac_snap_arb.c needed.
 *
 * DEFINITION (main.tex:1322). For B in Herm(C^2):
 *     S(B) := lambda_max(B) I,
 * a multiple of the identity, which therefore commutes with EVERY matrix.
 *
 * THE SNAPPING LEMMA (main.tex:1333-1334, EXACT EQUALITY) then gives:
 *     ||B - S(B)|| = lambda_max(B) - lambda_min(B) = Delta(B).
 * Asserted as a VALUE in tests/test_snap.c (the oracle), not here. The norm there
 * is the HERMITIAN op-norm: B - S(B) = B - lambda_max I is Hermitian with
 * eigenvalues (-Delta, 0) (CLAUDE.md callout; contrast pinch's non-Hermitian
 * B - P_A(B)).
 *
 * REUSE (CLAUDE.md Law 2): lambda_max is the top eigenvalue from
 * rac_2x2_herm_eig_d / _arb (the FROZEN Layer-0 primitive). We request it with
 * Pi_min == NULL: snapping needs NO eigenvector, so it tolerates a DEGENERATE B
 * (Delta = 0, e.g. a multiple of I) where the eigenprojector path would assert.
 * This is the def:snapping-operator note (main.tex:1156-1159 shard C): lambda_max
 * ties are harmless. Snapping a multiple of identity is the identity map.
 *
 * CONVENTION (paper/FINDINGS.md §C2): lambda_max, NOT the midpoint. A midpoint
 * snap would cost Delta/2, not Delta; the paper's headline 216 is convention-
 * dependent here, and we match the paper. The test oracle rejects a midpoint snap.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): rac_2x2_herm_eig_d / _arb assert B is
 * Hermitian (S is defined on Herm(C^2)). NO gap precondition is imposed — that
 * would wrongly reject the legitimate degenerate input.
 */
#include "rac/rac_snap.h"

#include "rac/rac_qubit2x2.h"

double rac_2x2_snap_d(double _Complex out[4], const double _Complex B[4])
{
    /* lambda_max(B). Pi_min == NULL: eigenvalues only, no gap precondition, so a
     * degenerate B is fine (def:snapping-operator, main.tex:1319). Asserts B is
     * Hermitian. */
    double lmax;
    rac_2x2_herm_eig_d(B, NULL, &lmax, NULL);

    /* S(B) = lambda_max(B) I (main.tex:1322). */
    out[0] = lmax;
    out[1] = 0.0;
    out[2] = 0.0;
    out[3] = lmax;
    return lmax;
}

void rac_2x2_snap_arb(acb_mat_t out, const acb_mat_t B, slong prec)
{
    /* lambda_max(B) as a certified ball; Pi_min == NULL tolerates degeneracy and
     * asserts B is (numerically) Hermitian. */
    arb_t lmin, lmax;
    arb_init(lmin);
    arb_init(lmax);
    rac_2x2_herm_eig_arb(lmin, lmax, NULL, B, prec);

    /* out = lambda_max(B) I (main.tex:1322): diagonal = lmax, off-diagonal = 0. */
    acb_zero(acb_mat_entry(out, 0, 1));
    acb_zero(acb_mat_entry(out, 1, 0));
    acb_set_arb(acb_mat_entry(out, 0, 0), lmax);
    acb_set_arb(acb_mat_entry(out, 1, 1), lmax);

    arb_clear(lmin);
    arb_clear(lmax);
}
