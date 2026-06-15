/* rac_qubit2x2_arb.c — certified (arb/acb) path of the 2x2 Hermitian spectral
 * primitive. Computes the SAME closed form as the double path (rac_qubit2x2.c)
 * with FLINT arb arithmetic, returning verified balls.
 *
 * WHY NOT acb_mat_eig_simple: it ABORTS on a repeated eigenvalue, and a 2x2
 * Hermitian is degenerate exactly when b = 0 and a = d (e.g. any multiple of I).
 * Snapping (def:snapping-operator, main.tex:1319) routinely produces such
 * degenerate inputs, so an aborting eigensolver is unusable here. The closed
 * form (main.tex:980-985) has no such branch.
 *
 * CLOSED FORM (main.tex:980-985). A = [[a,b],[conj(b),d]], a,d real,
 * s = (a+d)/2, r = sqrt((a-d)^2 + 4|b|^2):
 *     lambda_min = s - r/2,  lambda_max = s + r/2,  Delta(A) = r,
 *     Pi_min = (A - lambda_max I) / (lambda_min - lambda_max)   [needs r > 0].
 *
 * FAIL-LOUD (Rule 4): assert Hermiticity (numerically) on the inputs; assert the
 * gap is provably positive (lower bound > 0) before forming a projector. The
 * Hermiticity check uses acb_overlaps so it accepts inexact balls that still
 * could be Hermitian, rather than rejecting a faithful enclosure.
 */
#include "rac/rac_qubit2x2.h"

#include <assert.h>
#include <complex.h>

void rac_2x2_d_to_acb_mat(acb_mat_t out, const double _Complex A[4])
{
    acb_mat_init(out, 2, 2); /* row-major matches acb_mat (i,j) indexing */
    acb_set_d_d(acb_mat_entry(out, 0, 0), creal(A[0]), cimag(A[0]));
    acb_set_d_d(acb_mat_entry(out, 0, 1), creal(A[1]), cimag(A[1]));
    acb_set_d_d(acb_mat_entry(out, 1, 0), creal(A[2]), cimag(A[2]));
    acb_set_d_d(acb_mat_entry(out, 1, 1), creal(A[3]), cimag(A[3]));
}

/* Hermiticity: A01 and conj(A10) must be reconcilable as balls, and the
 * diagonal must be (possibly) real. acb_overlaps is the right predicate for
 * enclosures (rejecting only when the balls are provably distinct). */
static void assert_hermitian_acb(const acb_mat_t A)
{
    acb_t c;
    acb_init(c);
    acb_conj(c, acb_mat_entry(A, 1, 0));
    assert(acb_overlaps(acb_mat_entry(A, 0, 1), c) &&
           "rac_2x2_arb: A01 != conj(A10) (non-Hermitian)");
    assert(arb_contains_zero(acb_imagref(acb_mat_entry(A, 0, 0))) &&
           "rac_2x2_arb: A00 not real (non-Hermitian)");
    assert(arb_contains_zero(acb_imagref(acb_mat_entry(A, 1, 1))) &&
           "rac_2x2_arb: A11 not real (non-Hermitian)");
    acb_clear(c);
}

/* s = (a+d)/2 and r = sqrt((a-d)^2 + 4|b|^2) as arb balls (main.tex:984). */
static void herm_sr_arb(arb_t s, arb_t r, const acb_mat_t A, slong prec)
{
    arb_t a, d, diff, bmag, tmp;
    arb_init(a); arb_init(d); arb_init(diff); arb_init(bmag); arb_init(tmp);

    arb_set(a, acb_realref(acb_mat_entry(A, 0, 0)));
    arb_set(d, acb_realref(acb_mat_entry(A, 1, 1)));
    arb_add(s, a, d, prec);
    arb_mul_2exp_si(s, s, -1);            /* s = (a+d)/2 */

    arb_sub(diff, a, d, prec);            /* a - d */
    arb_sqr(diff, diff, prec);            /* (a-d)^2 */
    acb_abs(bmag, acb_mat_entry(A, 0, 1), prec); /* |b| */
    arb_sqr(bmag, bmag, prec);            /* |b|^2 */
    arb_mul_2exp_si(bmag, bmag, 2);       /* 4|b|^2 */
    arb_add(tmp, diff, bmag, prec);       /* (a-d)^2 + 4|b|^2  (mathematically >= 0) */
    /* arb_sqrtpos, not arb_sqrt (paper/FINDINGS.md §C8): the radicand is a sum of
     * squares, mathematically >= 0, but its certified enclosure can dip slightly
     * below 0 when the true value is (near) ZERO — a degenerate Hermitian (b = 0,
     * a = d, e.g. any multiple of I; def:snapping, main.tex:1319, produces these).
     * arb_sqrt returns nan +/- inf on a zero-straddling ball (strict real-sqrt
     * semantics), poisoning rac_2x2_gap_arb / rac_2x2_opnorm_herm_arb and every
     * arb consumer. arb_sqrtpos takes the sqrt of the ball's NONNEGATIVE part:
     * on a lower-bound->= 0 ball it is BYTE-FOR-BYTE identical to arb_sqrt (so no
     * non-degenerate result changes — verified, all-equal over many seeds), and on
     * a zero-straddler it returns the finite [0, sqrt(ubound)] enclosure that still
     * contains the true r. */
    arb_sqrtpos(r, tmp, prec);            /* r = sqrt((a-d)^2 + 4|b|^2) >= 0 — certified */

    arb_clear(a); arb_clear(d); arb_clear(diff); arb_clear(bmag); arb_clear(tmp);
}

void rac_2x2_herm_eig_arb(arb_t lmin, arb_t lmax, acb_mat_t Pi_min,
                          const acb_mat_t A, slong prec)
{
    assert_hermitian_acb(A);
    arb_t s, r, half_r;
    arb_init(s); arb_init(r); arb_init(half_r);
    herm_sr_arb(s, r, A, prec);
    arb_mul_2exp_si(half_r, r, -1);       /* r/2 */
    arb_sub(lmin, s, half_r, prec);       /* s - r/2 */
    arb_add(lmax, s, half_r, prec);       /* s + r/2 */

    if (Pi_min) {
        /* Need a provably nonzero gap for the unique eigenbasis (FINDINGS §C1):
         * the lower bound of the ball r must be strictly positive. */
        assert(arb_is_positive(r) &&
               "rac_2x2_arb: eigenprojector needs Delta(A) > 0 (certified)");
        /* Pi_min = (A - lmax*I) / (lmin - lmax),  lmin - lmax = -r. */
        acb_t denom_inv, t;
        acb_init(denom_inv); acb_init(t);
        arb_neg(acb_realref(denom_inv), r);            /* -r (real) */
        acb_inv(denom_inv, denom_inv, prec);           /* 1/(lmin-lmax) */
        for (int i = 0; i < 2; i++) {
            for (int j = 0; j < 2; j++) {
                acb_set(t, acb_mat_entry(A, i, j));
                if (i == j) arb_sub(acb_realref(t), acb_realref(t), lmax, prec);
                acb_mul(acb_mat_entry(Pi_min, i, j), t, denom_inv, prec);
            }
        }
        acb_clear(denom_inv); acb_clear(t);
    }
    arb_clear(s); arb_clear(r); arb_clear(half_r);
}

void rac_2x2_gap_arb(arb_t gap, const acb_mat_t A, slong prec)
{
    assert_hermitian_acb(A);
    arb_t s;
    arb_init(s);
    herm_sr_arb(s, gap, A, prec); /* gap = r = Delta(A) (main.tex:983-985) */
    arb_clear(s);
}

void rac_2x2_opnorm_herm_arb(arb_t nrm, const acb_mat_t A, slong prec)
{
    assert_hermitian_acb(A);
    arb_t s, r, lo, hi;
    arb_init(s); arb_init(r); arb_init(lo); arb_init(hi);
    herm_sr_arb(s, r, A, prec);
    arb_mul_2exp_si(r, r, -1);             /* r/2 */
    arb_sub(lo, s, r, prec);
    arb_add(hi, s, r, prec);
    arb_abs(lo, lo);
    arb_abs(hi, hi);
    arb_max(nrm, lo, hi, prec);            /* max(|lmin|,|lmax|) */
    arb_clear(s); arb_clear(r); arb_clear(lo); arb_clear(hi);
}
