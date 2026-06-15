/* rac_transitivity_almost_arb.c — certified (arb/acb) path of ROBUST transitivity
 * of ALMOST-commutativity through a gapped qubit pivot, lem:transitivity-almost
 * (main.tex:1406-1422). Computes the SAME certified bound and pinch residual as the
 * double path (rac_transitivity_almost.c) with FLINT acb/arb arithmetic.
 *
 * LEMMA (main.tex:1409): ||[A,C]|| <= (2 eps / xi)(||A|| + ||C|| + eps/xi), under
 * A,B,C in Herm(C^2), Delta(B) > xi, ||[A,B]|| <= eps, ||[B,C]|| <= eps.
 *
 * ALGORITHM (mirrors rac_transitivity_almost.c):
 *   1. Assert eps PROVABLY >= 0, xi PROVABLY > 0 (the lemma's parameters).
 *   2. Assert the ESSENTIAL gap precondition Delta(B) PROVABLY > xi (a certified
 *      lower bound above xi; a ball straddling xi is REJECTED, main.tex:1407).
 *   3. Assert the commutation hypotheses: neither ||[A,B]|| nor ||[B,C]|| is
 *      PROVABLY above eps (a widened-eps ceiling absorbs the arb rounding floor).
 *   4. Return bound = (2 eps/xi)(||A|| + ||C|| + eps/xi) as a verified ball.
 * The pinch residual returns ||X - P_B(X)|| via the frozen rac_2x2_pinch_arb.
 *
 * REUSE (Law 2): ||A||,||C|| from rac_2x2_opnorm_herm_arb, Delta from
 * rac_2x2_gap_arb, P_B from rac_2x2_pinch_arb — FROZEN Layer-0/1 primitives.
 * acb_mat_mul for commutators. No bespoke arb linear algebra.
 *
 * §C8 GUARD. Commutator norms here use the closed-form Hermitian op-norm on the
 * Hermitian i[.,.] with arb_sqrtpos (the SAME pattern proved out in
 * rac_transitivity_arb.c), because under the lemma's hypotheses ||[A,B]|| can sit
 * at ~0; plain arb_sqrt of a zero-straddling ball returns nan+/-inf. Likewise the
 * pinch residual ||X-P_B(X)|| (a GENERAL singular-value op-norm) goes through
 * sqrt(lambda_max(D^dag D)) with arb_sqrtpos at BOTH sqrt levels, since X may
 * commute with B (residual 0).
 *
 * FAIL-LOUD (Rule 4): the parameter / gap / commutation asserts ARE the spec;
 * arb_gt / arb_lt / arb_ge are PROVABLE comparisons (an undecided ball does not
 * satisfy them), so an undecided gap falls into the reject branch.
 */
#include "rac/rac_transitivity_almost.h"

#include <assert.h>

#include "rac/rac_pinch.h"
#include "rac/rac_qubit2x2.h"

/* ||[A,B]|| as a certified arb ball via the Hermitian closed form on iC = i[A,B]
 * with arb_sqrtpos for the (provably-nonnegative, possibly-zero) gap r (§C8). This
 * is the SAME routine as in rac_transitivity_arb.c (kept local to stay file-local
 * and avoid coupling two cores). */
static void commutator_norm_arb(arb_t out, const acb_mat_t A, const acb_mat_t B,
                                slong prec)
{
    acb_mat_t AB, BA, C, iC;
    acb_mat_init(AB, 2, 2); acb_mat_init(BA, 2, 2);
    acb_mat_init(C, 2, 2); acb_mat_init(iC, 2, 2);
    acb_mat_mul(AB, A, B, prec);
    acb_mat_mul(BA, B, A, prec);
    acb_mat_sub(C, AB, BA, prec);
    acb_t imm;
    acb_init(imm); acb_onei(imm);
    acb_mat_scalar_mul_acb(iC, C, imm, prec);     /* iC Hermitian, ||C||=||iC|| */

    arb_t a, d, b, s, r, lo, hi;
    arb_init(a); arb_init(d); arb_init(b);
    arb_init(s); arb_init(r); arb_init(lo); arb_init(hi);
    arb_set(a, acb_realref(acb_mat_entry(iC, 0, 0)));
    arb_set(d, acb_realref(acb_mat_entry(iC, 1, 1)));
    acb_abs(b, acb_mat_entry(iC, 0, 1), prec);
    arb_add(s, a, d, prec);
    arb_mul_2exp_si(s, s, -1);                    /* s = (a+d)/2 */
    arb_sub(r, a, d, prec);
    arb_sqr(r, r, prec);
    arb_sqr(b, b, prec);
    arb_mul_2exp_si(b, b, 2);
    arb_add(r, r, b, prec);                       /* (a-d)^2 + 4|b|^2 (>= 0) */
    arb_sqrtpos(r, r, prec);                      /* certified sqrt of >= 0 (§C8) */
    arb_mul_2exp_si(r, r, -1);
    arb_sub(lo, s, r, prec); arb_abs(lo, lo);
    arb_add(hi, s, r, prec); arb_abs(hi, hi);
    arb_max(out, lo, hi, prec);

    arb_clear(a); arb_clear(d); arb_clear(b);
    arb_clear(s); arb_clear(r); arb_clear(lo); arb_clear(hi);
    acb_clear(imm);
    acb_mat_clear(AB); acb_mat_clear(BA); acb_mat_clear(C); acb_mat_clear(iC);
}

/* ||M|| = sqrt(lambda_max(M^dag M)), the GENERAL singular-value op-norm, for M the
 * possibly-NEAR-ZERO D = X - P_B(X). We CANNOT route through the frozen
 * rac_2x2_opnorm_herm_arb here: when X (near) commutes with B, D ~ 0 and
 * G = M^dag M ~ c*I, so G's gap r = sqrt((G00-G11)^2 + 4|G01|^2) is a ball
 * STRADDLING 0; the frozen primitive's internal arb_sqrt then returns nan+/-inf
 * (the §C8 trap, but firing INSIDE the frozen routine on the degenerate G). Instead
 * we compute lambda_max(G) = s + r/2 with the closed form (main.tex:984) using
 * arb_sqrtpos for the provably-nonnegative gap r, then arb_sqrtpos again for ||M|| —
 * both arguments are mathematically >= 0 (a gap, a squared norm). G is Hermitian PSD
 * so lambda_max = s + r/2 (s = (G00+G11)/2 >= 0, r >= 0). */
static void opnorm_general_arb(arb_t nrm, const acb_mat_t M, slong prec)
{
    acb_mat_t Mh, G;
    acb_mat_init(Mh, 2, 2); acb_mat_init(G, 2, 2);
    acb_mat_conjugate_transpose(Mh, M);
    acb_mat_mul(G, Mh, M, prec);                  /* G = M^dag M (Hermitian PSD) */

    arb_t a, d, b, s, r;
    arb_init(a); arb_init(d); arb_init(b); arb_init(s); arb_init(r);
    arb_set(a, acb_realref(acb_mat_entry(G, 0, 0)));   /* G00 (real) */
    arb_set(d, acb_realref(acb_mat_entry(G, 1, 1)));   /* G11 (real) */
    acb_abs(b, acb_mat_entry(G, 0, 1), prec);          /* |G01| */
    arb_add(s, a, d, prec);
    arb_mul_2exp_si(s, s, -1);                    /* s = (G00+G11)/2 */
    arb_sub(r, a, d, prec);
    arb_sqr(r, r, prec);                          /* (G00-G11)^2 */
    arb_sqr(b, b, prec);
    arb_mul_2exp_si(b, b, 2);                      /* 4|G01|^2 */
    arb_add(r, r, b, prec);                       /* (G00-G11)^2 + 4|G01|^2 (>= 0) */
    arb_sqrtpos(r, r, prec);                      /* certified sqrt of >= 0 (§C8) */
    arb_mul_2exp_si(r, r, -1);                    /* r/2 */
    arb_add(nrm, s, r, prec);                     /* lambda_max(G) = s + r/2 (>= 0) */
    arb_sqrtpos(nrm, nrm, prec);                  /* ||M|| = sqrt(lambda_max) (§C8) */

    arb_clear(a); arb_clear(d); arb_clear(b); arb_clear(s); arb_clear(r);
    acb_mat_clear(Mh); acb_mat_clear(G);
}

void rac_transitivity_almost_bound_arb(arb_t bound, const acb_mat_t A,
                                       const acb_mat_t B, const acb_mat_t C,
                                       const arb_t eps, const arb_t xi, slong prec)
{
    /* Step 1: eps PROVABLY >= 0, xi PROVABLY > 0. */
    arb_t zero;
    arb_init(zero);
    assert(arb_is_nonnegative(eps) &&
           "rac_transitivity_almost_arb: eps not provably >= 0");
    assert(arb_is_positive(xi) &&
           "rac_transitivity_almost_arb: xi not provably > 0");
    arb_clear(zero);

    /* Step 2: ESSENTIAL gap precondition Delta(B) PROVABLY > xi (main.tex:1407).
     * rac_2x2_gap_arb asserts B (numerically) Hermitian. */
    arb_t gB;
    arb_init(gB);
    rac_2x2_gap_arb(gB, B, prec);
    assert(arb_gt(gB, xi) &&
           "rac_transitivity_almost_arb: Delta(B) not provably > xi (main.tex:1407)");

    /* Step 3: commutation hypotheses ||[A,B]||, ||[B,C]|| not PROVABLY above eps
     * (widen eps by a tiny slack absorbing the arb rounding floor). */
    arb_t cAB, cBC, epsw, slack;
    arb_init(cAB); arb_init(cBC); arb_init(epsw); arb_init(slack);
    commutator_norm_arb(cAB, A, B, prec);
    commutator_norm_arb(cBC, B, C, prec);
    arb_set(epsw, eps);
    arb_set_d(slack, 1e-12);
    arb_add(epsw, epsw, slack, prec);
    assert(!arb_gt(cAB, epsw) &&
           "rac_transitivity_almost_arb: ||[A,B]|| provably > eps (hypothesis violated)");
    assert(!arb_gt(cBC, epsw) &&
           "rac_transitivity_almost_arb: ||[B,C]|| provably > eps (hypothesis violated)");

    /* Step 4: bound = (2 eps/xi)(||A|| + ||C|| + eps/xi). */
    arb_t nA, nC, ex, t;
    arb_init(nA); arb_init(nC); arb_init(ex); arb_init(t);
    rac_2x2_opnorm_herm_arb(nA, A, prec);
    rac_2x2_opnorm_herm_arb(nC, C, prec);
    arb_div(ex, eps, xi, prec);                   /* eps/xi */
    arb_add(t, nA, nC, prec);                     /* ||A|| + ||C|| */
    arb_add(t, t, ex, prec);                      /* + eps/xi */
    arb_mul(bound, ex, t, prec);                  /* (eps/xi)(...) */
    arb_mul_2exp_si(bound, bound, 1);             /* * 2 (exact) */

    arb_clear(gB);
    arb_clear(cAB); arb_clear(cBC); arb_clear(epsw); arb_clear(slack);
    arb_clear(nA); arb_clear(nC); arb_clear(ex); arb_clear(t);
}

void rac_transitivity_almost_pinch_residual_arb(arb_t res, const acb_mat_t X,
                                                const acb_mat_t B, slong prec)
{
    /* X' = P_B(X) (rac_2x2_pinch_arb asserts B Hermitian, Delta(B) > 0). */
    acb_mat_t Xp, D;
    acb_mat_init(Xp, 2, 2); acb_mat_init(D, 2, 2);
    rac_2x2_pinch_arb(Xp, B, X, prec);
    acb_mat_sub(D, X, Xp, prec);                  /* X - P_B(X) */
    opnorm_general_arb(res, D, prec);             /* ||X - P_B(X)|| (sqrtpos, §C8) */
    acb_mat_clear(Xp); acb_mat_clear(D);
}
