/* rac_commutator_tri_arb.c — certified (arb/acb) path of the commutator triangle
 * bound. Computes the SAME right-hand side of
 * lem:transitivity-of-almost-commutatitivty as the double path
 * (rac_commutator_tri.c) with FLINT acb/arb arithmetic, returning a verified ball.
 *
 * VERBATIM (main.tex:1002): "|| [A,C] || <= 2 . ||A-B|| . ||C|| + || [B,C] ||."
 * This routine returns the certified ball for the right-hand side
 *     bound = 2 * ||A-B|| * ||C|| + ||[B,C]||,
 * and the cross-check (tests/test_commutator_tri.c) certifies
 *     bound - ||[A,C]|| >= 0   (arb lower bound provably non-negative),
 * the certified form of the paper inequality.
 *
 * REUSE (Law 2): the GENERAL singular-value op-norm reuses ONLY the frozen
 * rac_2x2_opnorm_herm_arb. For an arbitrary 2x2 acb M (NOT Hermitian),
 *     ||M|| = largest singular value = sqrt(lambda_max(M^dagger M)),
 * and M^dagger M is Hermitian PSD, so rac_2x2_opnorm_herm_arb(M^dagger M) returns
 * lambda_max (= max|lambda|, all eigenvalues >= 0) and arb_sqrt gives ||M||. The
 * commutator [B,C] = BC - CB is formed with acb_mat_mul. No bespoke arb linear
 * algebra; same M^dagger-M-then-sqrt route the pinch path uses for ||B-P_A(B)||.
 *
 * FAIL-LOUD (Rule 4): the lemma is stated for ARBITRARY matrices (main.tex:1000),
 * so there is no Hermiticity/gap precondition here. (M^dagger M is Hermitian PSD
 * by construction, satisfying rac_2x2_opnorm_herm_arb's own assert.)
 */
#include "rac/rac_commutator_tri.h"

#include "rac/rac_qubit2x2.h"

/* ||M|| = sqrt(lambda_max(M^dagger M)) as a certified arb ball, M an arbitrary
 * 2x2 acb_mat (singular-value op-norm; main.tex:970-973). */
static void opnorm_general_arb(arb_t nrm, const acb_mat_t M, slong prec)
{
    acb_mat_t Mh, G;          /* Mh = M^dagger, G = M^dagger M (Hermitian PSD) */
    acb_mat_init(Mh, 2, 2);
    acb_mat_init(G, 2, 2);
    acb_mat_conjugate_transpose(Mh, M);
    acb_mat_mul(G, Mh, M, prec);
    rac_2x2_opnorm_herm_arb(nrm, G, prec); /* lambda_max(M^dagger M), >= 0 */
    arb_sqrt(nrm, nrm, prec);              /* largest singular value = ||M|| */
    acb_mat_clear(Mh);
    acb_mat_clear(G);
}

void rac_commutator_tri_bound_arb(arb_t bound, const acb_mat_t A,
                                  const acb_mat_t B, const acb_mat_t C,
                                  slong prec)
{
    acb_mat_t AmB, BC, t;
    acb_mat_init(AmB, 2, 2);
    acb_mat_init(BC, 2, 2);
    acb_mat_init(t, 2, 2);

    /* AmB = A - B (the (A-B) of [A-B,C], main.tex:1009). */
    acb_mat_sub(AmB, A, B, prec);

    /* [B,C] = BC - CB (main.tex:989-991). */
    acb_mat_mul(BC, B, C, prec);   /* BC */
    acb_mat_mul(t, C, B, prec);    /* CB */
    acb_mat_sub(BC, BC, t, prec);  /* [B,C] */

    arb_t normAmB, normC, normBC;
    arb_init(normAmB);
    arb_init(normC);
    arb_init(normBC);
    opnorm_general_arb(normAmB, AmB, prec);  /* ||A-B|| */
    opnorm_general_arb(normC, C, prec);      /* ||C||   */
    opnorm_general_arb(normBC, BC, prec);    /* ||[B,C]|| */

    /* bound = 2 * ||A-B|| * ||C|| + ||[B,C]||  (main.tex:1002; the 2 is EXACT). */
    arb_mul(bound, normAmB, normC, prec);    /* ||A-B|| * ||C|| */
    arb_mul_2exp_si(bound, bound, 1);        /* * 2 (exact, no rounding) */
    arb_add(bound, bound, normBC, prec);     /* + ||[B,C]|| */

    arb_clear(normAmB);
    arb_clear(normC);
    arb_clear(normBC);
    acb_mat_clear(AmB);
    acb_mat_clear(BC);
    acb_mat_clear(t);
}
