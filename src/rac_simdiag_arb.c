/* rac_simdiag_arb.c — certified (arb/acb) path of SIMULTANEOUS DIAGONALIZATION
 * of two exactly-commuting 2x2 Hermitians (Layer "rac-iu1.1"). Computes the SAME
 * pivot selection + Rayleigh-quotient eigenvalues as the double path
 * (rac_simdiag.c) with FLINT acb arithmetic, returning verified balls. Realizes
 * fact:sim-diag (main.tex:1022-1028).
 *
 * FACT (main.tex:1025): A = a_1 Pi + a_2 (I-Pi), B = b_1 Pi + b_2 (I-Pi), with
 * a_i,b_i the eigenvalues of A,B and {Pi, I-Pi} the COMMON eigenprojectors.
 *
 * ALGORITHM (mirrors rac_simdiag.c):
 *   0. Assert ||[A,B]|| does not provably exceed RAC_SIMDIAG_COMM_TOL (fact's
 *      hypothesis; Rule 4). ||[A,B]|| = ||iC|| via the 2x2 Hermitian closed form on
 *      iC = i(AB - BA) (anti-Hermitian C -> Hermitian iC), with arb_sqrtpos for the
 *      provably-nonnegative gap so a (near-)ZERO commutator — the COMMUTING regime
 *      this routine selects a pivot for — yields a FINITE certified ball, not
 *      nan +/- inf (FINDINGS §C8). The OLD sqrt(lambda_max(C^dag C)) + arb_sqrt
 *      route returned nan on a commuting pair, silently passing the arb_gt check.
 *   1. Pick the LARGER-GAP gapped pivot (FINDINGS §C7: conditioning ~2^-prec/Delta,
 *      so the better-gapped of the two valid pivots minimizes the certified ball
 *      radius). Use A when Delta(A) is provably > gaptol AND Delta(A) is not
 *      provably less than Delta(B); elif Delta(B) provably > gaptol -> B; else
 *      Pi = diag(1,0). Both pivots diagonalize the commuting pair; the choice is
 *      purely numerical. arb_gt / arb_lt are PROVABLE comparisons so a ball
 *      straddling a threshold falls through to a still-valid branch.
 *   2. a_1 = Re Tr[Pi A], a_2 = Re Tr[(I-Pi) A], b_1 = Re Tr[Pi B], b_2 likewise.
 *
 * REUSE (Law 2): Delta from rac_2x2_gap_arb, the lambda_min projector from
 * rac_2x2_herm_eig_arb, the Hermitian op-norm (for ||A||, ||B|| in the tolerance
 * scale) from rac_2x2_opnorm_herm_arb — FROZEN Layer-0 primitives. The commutator
 * norm uses the SAME closed form as those primitives but with arb_sqrtpos (FINDINGS
 * §C8; see commutator_norm_arb). acb_mat_mul for products; no bespoke arb linear
 * algebra.
 *
 * FAIL-LOUD (Rule 4): the eig/gap primitives assert A,B (numerically) Hermitian;
 * this file additionally asserts the commutation precondition. The gap test uses
 * arb_gt (a PROVABLE lower bound above gaptol) so a ball straddling the threshold
 * falls through to the next branch rather than forming a projector on a possibly-
 * degenerate pivot.
 */
#include "rac/rac_simdiag.h"

#include <assert.h>

#include "rac/rac_qubit2x2.h"

/* ||[A,B]|| as an arb ball. A,B are Hermitian (asserted upstream via the eig/gap
 * primitives), so C = [A,B] = AB - BA is ANTI-Hermitian (C^dag = -C) and iC is
 * HERMITIAN with ||C|| = ||iC|| = max(|lambda_min(iC)|, |lambda_max(iC)|). We take
 * that via the 2x2 Hermitian closed form (main.tex:984): for iC = [[a,b],[b*,d]]
 * (a,d real), s = (a+d)/2, r = sqrt((a-d)^2 + 4|b|^2), ||iC|| = max(|s-r/2|,|s+r/2|).
 *
 * WHY NOT the frozen rac_2x2_opnorm_herm_arb(C^dag C) + arb_sqrt path (FINDINGS
 * §C8). When [A,B] is (near) ZERO — exactly the commuting regime simdiag selects
 * a pivot for — C^dag C has entries ~1e-30 with a CERTIFIED enclosure that
 * STRADDLES 0, and rac_2x2_opnorm_herm_arb's internal r = arb_sqrt of a
 * zero-straddling ball returns nan +/- inf (arb's strict sqrt semantics), so the
 * commutator norm came back nan and the commutation precondition test (arb_gt
 * against ctol) was vacuous — the nan fell through as "not provably greater". The
 * quantities under BOTH sqrt levels are MATHEMATICALLY >= 0 (r a length, ||.|| a
 * norm), so arb_sqrtpos is the certified-correct primitive: on a zero-straddling
 * ball it returns [0, sqrt(ubound)] — tight, finite, still bounding the true value.
 * Working on iC directly (one sqrtpos for r) also avoids the C^dag C entry-squaring
 * that drove the magnitudes to ~1e-30. Same closed form (main.tex:984) as the
 * frozen primitive, differing only in sqrtpos for the provably-nonnegative r. This
 * matches src/rac_transitivity_arb.c's commutator_norm_arb. */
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

/* Re Tr[P M] for 2x2 acb_mat P, M: Re( P00 M00 + P01 M10 + P10 M01 + P11 M11 ). */
static void re_trace_prod(arb_t out, const acb_mat_t P, const acb_mat_t M,
                          slong prec)
{
    acb_t tr, t;
    acb_init(tr); acb_init(t);
    acb_mul(tr, acb_mat_entry(P, 0, 0), acb_mat_entry(M, 0, 0), prec);
    acb_mul(t, acb_mat_entry(P, 0, 1), acb_mat_entry(M, 1, 0), prec);
    acb_add(tr, tr, t, prec);
    acb_mul(t, acb_mat_entry(P, 1, 0), acb_mat_entry(M, 0, 1), prec);
    acb_add(tr, tr, t, prec);
    acb_mul(t, acb_mat_entry(P, 1, 1), acb_mat_entry(M, 1, 1), prec);
    acb_add(tr, tr, t, prec);
    arb_set(out, acb_realref(tr));                /* eigenvalues are real */
    acb_clear(tr); acb_clear(t);
}

void rac_simdiag_arb(const acb_mat_t A, const acb_mat_t B, acb_mat_t Pi,
                     arb_t a1, arb_t a2, arb_t b1, arb_t b2, slong prec)
{
    /* Step 0: certified commutation precondition. Scale the tolerance by ||A|| ||B||
     * so it tracks input magnitude (rac_2x2_opnorm_herm_arb asserts Hermiticity). */
    arb_t cn, ctol, nA, nB, scale, one;
    arb_init(cn); arb_init(ctol); arb_init(nA); arb_init(nB);
    arb_init(scale); arb_init(one);
    rac_2x2_opnorm_herm_arb(nA, A, prec);
    rac_2x2_opnorm_herm_arb(nB, B, prec);
    arb_mul(scale, nA, nB, prec);
    arb_one(one);
    arb_max(scale, scale, one, prec);             /* max(1, ||A|| ||B||) */
    arb_set_d(ctol, RAC_SIMDIAG_COMM_TOL);
    arb_mul(ctol, ctol, scale, prec);
    commutator_norm_arb(cn, A, B, prec);
    /* Fail loud only if ||[A,B]|| is PROVABLY above tol (lower bound > ctol upper
     * bound); a ball that merely overlaps tol is accepted (it could be commuting). */
    assert(!arb_gt(cn, ctol) &&
           "rac_simdiag_arb: ||[A,B]|| provably > tol (fact:sim-diag needs [A,B]=0)");

    /* Step 1: LARGER-GAP gapped-pivot projector. Use a PROVABLE gap (lower bound >
     * gaptol) and prefer the better-conditioned pivot (larger Delta, FINDINGS §C7).
     * A wins when it is provably gapped and not provably worse-gapped than B. */
    arb_t gA, gB, gtol, lmin, lmax;
    arb_init(gA); arb_init(gB); arb_init(gtol);
    arb_init(lmin); arb_init(lmax);
    rac_2x2_gap_arb(gA, A, prec);
    rac_2x2_gap_arb(gB, B, prec);
    arb_set_d(gtol, RAC_SIMDIAG_GAP_TOL);
    if (arb_gt(gA, gtol) && !arb_lt(gA, gB)) {
        rac_2x2_herm_eig_arb(lmin, lmax, Pi, A, prec);   /* A is the better pivot */
    } else if (arb_gt(gB, gtol)) {
        rac_2x2_herm_eig_arb(lmin, lmax, Pi, B, prec);   /* B is the better pivot */
    } else if (arb_gt(gA, gtol)) {
        rac_2x2_herm_eig_arb(lmin, lmax, Pi, A, prec);   /* A gapped, B degenerate */
    } else {
        acb_zero(acb_mat_entry(Pi, 0, 1));               /* both propto I */
        acb_zero(acb_mat_entry(Pi, 1, 0));
        acb_zero(acb_mat_entry(Pi, 1, 1));
        acb_one(acb_mat_entry(Pi, 0, 0));                /* Pi = diag(1,0) */
    }

    /* I - Pi. */
    acb_mat_t iPi;
    acb_mat_init(iPi, 2, 2);
    acb_mat_one(iPi);
    acb_mat_sub(iPi, iPi, Pi, prec);

    /* Step 2: eigenvalues as Rayleigh quotients (any may be NULL). */
    if (a1) re_trace_prod(a1, Pi, A, prec);
    if (a2) re_trace_prod(a2, iPi, A, prec);
    if (b1) re_trace_prod(b1, Pi, B, prec);
    if (b2) re_trace_prod(b2, iPi, B, prec);

    acb_mat_clear(iPi);
    arb_clear(cn); arb_clear(ctol); arb_clear(nA); arb_clear(nB);
    arb_clear(scale); arb_clear(one);
    arb_clear(gA); arb_clear(gB); arb_clear(gtol);
    arb_clear(lmin); arb_clear(lmax);
}
