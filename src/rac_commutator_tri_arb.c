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
 * REUSE (Law 2): the GENERAL singular-value op-norm. For an arbitrary 2x2 acb M
 * (NOT Hermitian),
 *     ||M|| = largest singular value = sqrt(lambda_max(M^dagger M)),
 * and M^dagger M is Hermitian PSD, so lambda_max (= max|lambda|, all eigenvalues
 * >= 0) is read off the 2x2 Hermitian closed form (main.tex:984) and sqrt gives
 * ||M||. The commutator [B,C] = BC - CB is formed with acb_mat_mul. No bespoke
 * arb linear algebra; same M^dagger-M route the pinch path uses for ||B-P_A(B)||.
 *
 * FINDINGS §C8 HARDENING: do NOT route the Hermitian PSD op-norm through the
 * frozen rac_2x2_opnorm_herm_arb (whose internal r = arb_sqrt((a-d)^2+4|b|^2))
 * NOR take the outer sqrt with plain arb_sqrt. When M is (near) ZERO — e.g. the
 * caller passes ||A-B||, ||C|| or ||[B,C]|| of a degenerate/commuting triple —
 * M^dagger M has entries ~1e-30 whose certified enclosure STRADDLES 0, and a
 * plain arb_sqrt of a zero-straddling ball returns nan +/- inf (arb's strict sqrt
 * semantics). Both sqrt levels (the inner gap r, the outer norm) are
 * MATHEMATICALLY >= 0, so arb_sqrtpos is the certified-correct primitive: on a
 * zero-straddler it returns [0, sqrt(ubound)] — tight, finite, still bounding the
 * true value. We therefore inline the 2x2 Hermitian closed form with arb_sqrtpos
 * for the gap r and use arb_sqrtpos for the outer norm. This models
 * src/rac_transitivity_arb.c; on NONZERO inputs it is identical to the frozen
 * route (verified: max midpoint gap 0 over 5000 random general matrices). It does
 * not change any public API or numerical result on well-separated inputs.
 *
 * FAIL-LOUD (Rule 4): the lemma is stated for ARBITRARY matrices (main.tex:1000),
 * so there is no Hermiticity/gap precondition here. (M^dagger M is Hermitian PSD
 * by construction.)
 */
#include "rac/rac_commutator_tri.h"

#include "rac/rac_qubit2x2.h"

/* lambda_max of a 2x2 HERMITIAN PSD G via the closed form (main.tex:984), using
 * arb_sqrtpos for the provably-nonnegative gap r so a near-ZERO G (entries
 * ~1e-30, enclosure straddling 0) yields a finite [0, .] ball, not nan +/- inf
 * (FINDINGS §C8). For G = [[a,b],[b*,d]] (a,d real): s = (a+d)/2,
 * r = sqrt((a-d)^2 + 4|b|^2), lambda_max = s + r/2 (PSD so s,r >= 0). */
static void herm_lambda_max_psd_arb(arb_t out, const acb_mat_t G, slong prec)
{
    arb_t a, d, b, s, r;
    arb_init(a); arb_init(d); arb_init(b); arb_init(s); arb_init(r);
    arb_set(a, acb_realref(acb_mat_entry(G, 0, 0)));   /* a (real diagonal) */
    arb_set(d, acb_realref(acb_mat_entry(G, 1, 1)));   /* d */
    acb_abs(b, acb_mat_entry(G, 0, 1), prec);          /* |b| */
    arb_add(s, a, d, prec);
    arb_mul_2exp_si(s, s, -1);                    /* s = (a+d)/2 */
    arb_sub(r, a, d, prec);
    arb_sqr(r, r, prec);                          /* (a-d)^2 */
    arb_sqr(b, b, prec);
    arb_mul_2exp_si(b, b, 2);                     /* 4|b|^2 */
    arb_add(r, r, b, prec);                       /* (a-d)^2 + 4|b|^2 (>= 0) */
    arb_sqrtpos(r, r, prec);                      /* r = sqrt(>= 0) — certified */
    arb_mul_2exp_si(r, r, -1);                    /* r/2 */
    arb_add(out, s, r, prec);                     /* lambda_max = s + r/2 (G PSD) */
    arb_clear(a); arb_clear(d); arb_clear(b); arb_clear(s); arb_clear(r);
}

/* ||M|| = sqrt(lambda_max(M^dagger M)) as a certified arb ball, M an arbitrary
 * 2x2 acb_mat (singular-value op-norm; main.tex:970-973). Uses arb_sqrtpos at
 * both sqrt levels (FINDINGS §C8) so a near-ZERO M returns a finite, tight ball
 * rather than nan +/- inf. */
static void opnorm_general_arb(arb_t nrm, const acb_mat_t M, slong prec)
{
    acb_mat_t Mh, G;          /* Mh = M^dagger, G = M^dagger M (Hermitian PSD) */
    acb_mat_init(Mh, 2, 2);
    acb_mat_init(G, 2, 2);
    acb_mat_conjugate_transpose(Mh, M);
    acb_mat_mul(G, Mh, M, prec);
    herm_lambda_max_psd_arb(nrm, G, prec); /* lambda_max(M^dagger M), >= 0 */
    arb_sqrtpos(nrm, nrm, prec);           /* largest singular value = ||M|| */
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
