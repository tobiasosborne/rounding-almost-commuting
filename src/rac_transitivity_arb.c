/* rac_transitivity_arb.c — certified (arb/acb) path of TRANSITIVITY OF
 * COMMUTATIVITY through a gapped qubit pivot, lem:transitivity (main.tex:1373-
 * 1396). Computes the SAME checked residual as the double path (rac_transitivity.c)
 * with FLINT acb arithmetic, returning a verified ball for ||[A,C]||.
 *
 * LEMMA (main.tex:1374-1376): for A,B,C in Herm(C^2) with Delta(B) > 0,
 *   [A,B] = 0 and [B,C] = 0  implies  [A,C] = 0.
 *
 * ALGORITHM (mirrors rac_transitivity.c):
 *   0. Assert A,B,C (numerically) Hermitian (the FROZEN rac_2x2_*_arb primitives).
 *   1. Assert the ESSENTIAL gap precondition: Delta(B) is PROVABLY > gaptol (a
 *      certified lower bound above the threshold). A ball that merely straddles
 *      gaptol is REJECTED — the footnote (main.tex:1382) makes the lemma FALSE for
 *      B propto I, so we demand a certified gap, not a hopeful one.
 *   2. Assert the commutation hypotheses: neither ||[A,B]|| nor ||[B,C]|| is
 *      PROVABLY above ctol (ctol scaled by input magnitude, matching the double
 *      path and rac_simdiag).
 *   3. Return ||[A,C]|| = sqrt(lambda_max(C12^dag C12)), C12 = [A,C], as a verified
 *      ball. The lemma guarantees it contains 0; the test certifies the tight
 *      enclosure (assert_certified) and that it contains 0.
 *
 * REUSE (Law 2): Delta from rac_2x2_gap_arb, the Hermitian op-norm (for the
 * commutator norms via C^dag C) from rac_2x2_opnorm_herm_arb — FROZEN Layer-0
 * primitives. acb_mat_mul for products; no bespoke arb linear algebra.
 *
 * FAIL-LOUD (Rule 4): the gap and commutation asserts ARE the spec; arb_gt / arb_lt
 * are PROVABLE comparisons (a ball straddling a threshold does not satisfy them),
 * so an UNDECIDED gap falls into the reject branch — the certified analogue of the
 * double path's strict precondition.
 */
#include "rac/rac_transitivity.h"

#include <assert.h>

#include "rac/rac_qubit2x2.h"

/* ||[A,B]|| as a certified arb ball. C = [A,B] = AB - BA is ANTI-Hermitian
 * (C^dag = -C for Hermitian A,B), so iC is HERMITIAN and ||C|| = ||iC|| =
 * max(|lambda_min(iC)|, |lambda_max(iC)|). We compute that via the 2x2 Hermitian
 * closed form (main.tex:984): for iC = [[a,b],[conj(b),d]] (a,d real),
 *   s = (a+d)/2,  r = sqrt((a-d)^2 + 4|b|^2),  lambda = s +- r/2,
 *   ||iC|| = max(|s - r/2|, |s + r/2|).
 *
 * WHY NOT the frozen rac_2x2_opnorm_herm_arb(C^dag C) + arb_sqrt path (FINDINGS
 * §C8, this leaf). When [A,C] is (near) ZERO — the lemma's CONCLUSION, exactly the
 * regime this routine returns — C^dag C has entries ~1e-30 and its certified gap
 * ball r = sqrt((a-d)^2+4|b|^2) STRADDLES 0; plain arb_sqrt of a ball with a
 * negative lower bound returns nan +/- inf (arb's strict sqrt semantics), so the
 * frozen op-norm yields a USELESS nan ball and the outer sqrt cannot recover. The
 * quantities under BOTH sqrt levels are MATHEMATICALLY >= 0 (r is a length, ||.||
 * a norm), so the certified-correct primitive is arb_sqrtpos, which takes the sqrt
 * of the ball's NONNEGATIVE part: on a zero-straddling ball it returns
 * [0, sqrt(ubound)] — tight, finite, still containing the true value. Working on iC
 * directly (one sqrtpos for r) also avoids the C^dag C entry-squaring that drove
 * the magnitudes to ~1e-30 in the first place. This is a faithful realization of
 * the SAME closed form (main.tex:984); it differs from the frozen primitive only
 * in using sqrtpos for the provably-nonnegative r. */
static void commutator_norm_arb(arb_t out, const acb_mat_t A, const acb_mat_t B,
                                slong prec)
{
    acb_mat_t AB, BA, C, iC;
    acb_mat_init(AB, 2, 2); acb_mat_init(BA, 2, 2);
    acb_mat_init(C, 2, 2); acb_mat_init(iC, 2, 2);
    acb_mat_mul(AB, A, B, prec);
    acb_mat_mul(BA, B, A, prec);
    acb_mat_sub(C, AB, BA, prec);                 /* C = [A,B] (anti-Hermitian) */
    acb_t imm;
    acb_init(imm);
    acb_onei(imm);
    acb_mat_scalar_mul_acb(iC, C, imm, prec);     /* iC (Hermitian); ||C|| = ||iC|| */

    /* closed-form Hermitian op-norm of iC with sqrtpos for the nonnegative gap. */
    arb_t a, d, b, s, r, lo, hi;
    arb_init(a); arb_init(d); arb_init(b);
    arb_init(s); arb_init(r); arb_init(lo); arb_init(hi);
    arb_set(a, acb_realref(acb_mat_entry(iC, 0, 0)));   /* a (real diagonal) */
    arb_set(d, acb_realref(acb_mat_entry(iC, 1, 1)));   /* d */
    acb_abs(b, acb_mat_entry(iC, 0, 1), prec);          /* |b| */
    arb_add(s, a, d, prec);
    arb_mul_2exp_si(s, s, -1);                    /* s = (a+d)/2 */
    arb_sub(r, a, d, prec);
    arb_sqr(r, r, prec);                          /* (a-d)^2 */
    arb_sqr(b, b, prec);
    arb_mul_2exp_si(b, b, 2);                      /* 4|b|^2 */
    arb_add(r, r, b, prec);                       /* (a-d)^2 + 4|b|^2 (>= 0) */
    arb_sqrtpos(r, r, prec);                      /* r = sqrt(>= 0) — certified */
    arb_mul_2exp_si(r, r, -1);                    /* r/2 */
    arb_sub(lo, s, r, prec); arb_abs(lo, lo);
    arb_add(hi, s, r, prec); arb_abs(hi, hi);
    arb_max(out, lo, hi, prec);                   /* ||iC|| = max(|s-r/2|,|s+r/2|) */

    arb_clear(a); arb_clear(d); arb_clear(b);
    arb_clear(s); arb_clear(r); arb_clear(lo); arb_clear(hi);
    acb_clear(imm);
    acb_mat_clear(AB); acb_mat_clear(BA); acb_mat_clear(C); acb_mat_clear(iC);
}

/* ctol = RAC_TRANS_COMM_TOL * max(1, ||X|| ||Y||). Uses arb_set_d + arb_mul (the
 * proven-safe pattern from rac_simdiag_arb.c), not arb_mul_d. */
static void make_ctol(arb_t ctol, const acb_mat_t X, const acb_mat_t Y, slong prec)
{
    arb_t nX, nY, one, base;
    arb_init(nX); arb_init(nY); arb_init(one); arb_init(base);
    rac_2x2_opnorm_herm_arb(nX, X, prec);
    rac_2x2_opnorm_herm_arb(nY, Y, prec);
    arb_mul(ctol, nX, nY, prec);
    arb_one(one);
    arb_max(ctol, ctol, one, prec);               /* max(1, ||X|| ||Y||) */
    arb_set_d(base, RAC_TRANS_COMM_TOL);
    arb_mul(ctol, ctol, base, prec);
    arb_clear(nX); arb_clear(nY); arb_clear(one); arb_clear(base);
}

void rac_transitivity_residual_arb(arb_t res, const acb_mat_t A,
                                   const acb_mat_t B, const acb_mat_t C,
                                   slong prec)
{
    /* Step 1: the ESSENTIAL gap precondition Delta(B) PROVABLY > gaptol
     * (main.tex:1374; footnote main.tex:1382 makes the lemma false otherwise).
     * rac_2x2_gap_arb asserts B (numerically) Hermitian. */
    arb_t gB, gtol;
    arb_init(gB); arb_init(gtol);
    rac_2x2_gap_arb(gB, B, prec);
    arb_set_d(gtol, RAC_TRANS_GAP_TOL);
    assert(arb_gt(gB, gtol) &&
           "rac_transitivity_arb: Delta(B) not provably > tol (B propto I? lemma FALSE)");

    /* Step 2: commutation hypotheses ||[A,B]||, ||[B,C]|| not PROVABLY above ctol. */
    arb_t cAB, cBC, ctolAB, ctolBC;
    arb_init(cAB); arb_init(cBC); arb_init(ctolAB); arb_init(ctolBC);
    commutator_norm_arb(cAB, A, B, prec);
    commutator_norm_arb(cBC, B, C, prec);
    make_ctol(ctolAB, A, B, prec);
    make_ctol(ctolBC, B, C, prec);
    assert(!arb_gt(cAB, ctolAB) &&
           "rac_transitivity_arb: ||[A,B]|| provably > tol (hypothesis [A,B]=0 violated)");
    assert(!arb_gt(cBC, ctolBC) &&
           "rac_transitivity_arb: ||[B,C]|| provably > tol (hypothesis [B,C]=0 violated)");

    /* Step 3: the conclusion's certified residual ||[A,C]|| (lemma: == 0). */
    commutator_norm_arb(res, A, C, prec);

    arb_clear(gB); arb_clear(gtol);
    arb_clear(cAB); arb_clear(cBC); arb_clear(ctolAB); arb_clear(ctolBC);
}
