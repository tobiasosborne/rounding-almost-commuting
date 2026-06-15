/* rac_weyl_arb.c — certified (arb/acb) path of the lambda_min extractor that
 * underlies fact:weyl-corollary (main.tex:1042). Returns a verified enclosure of
 *   lambda_min(H) = min_i lambda_i(H),
 * the eigenvalue-floor sibling of rac_opnxn_arb.c (which encloses max|lambda|),
 * and the certificate for the corollary
 *   |lambda_min(A) - lambda_min(B)| <= ||A - B||   (a direct consequence of
 * Weyl's inequality, lem:spectral-stab, main.tex:1033, EXTERNAL — not reproved).
 *
 * WHY NOT acb_mat_eig_simple / acb_mat_eig_multiple: eig_simple by design
 * TERMINATES (returns 0) instead of computing clusters when eigenvalues cannot
 * be isolated; eig_multiple FAILS (0/nan) on an exactly-diagonal repeated
 * spectrum such as diag(4,4,4,4,-4,-4,-4,-4). The matrices this primitive serves
 * are routinely degenerate, so we need a method that NEVER aborts — identical
 * reasoning to rac_opnxn_arb.c.
 *
 * REALIZATION — global eigenvalue enclosure (Bauer-Fike / Miyajima, FLINT
 * acb_mat_eig_global_enclosure). Seed floating-point eigenvalues E_approx and
 * right eigenvectors R_approx (acb_mat_approx_eig_qr), then certify a rigorous
 * mag `eps` such that EVERY eigenvalue lies within `eps` of some E_approx[k].
 * Form the certified balls B_k = E_approx[k] +- eps and return
 *   out = min_k Re(B_k)
 * via arb_min over acb_realref(B_k). (rac_opnxn_arb.c instead maxes acb_abs(B_k);
 * here we minimise the REAL part — the spectrum is real because H is Hermitian.)
 *
 * RIGOR of the min. The union of the B_k contains all eigenvalues, so the true
 * (real) lambda_min lies in some B_{k*}, hence lambda_min in Re(B_{k*}); also
 * each E_approx[k] is within eps of a true eigenvalue >= lambda_min, so
 * sup(Re(B_k)) >= lambda_min for all k. Therefore
 *   inf(out) = min_k inf(Re(B_k)) <= lambda_min  and
 *   sup(out) = min_k sup(Re(B_k)) >= lambda_min,
 * so `out` rigorously CONTAINS lambda_min, with radius ~ eps (tight: ~1e-13 at
 * prec=53 on random Hermitians, exactly 0 on exact degenerate spectra).
 *
 * NO ZERO-STRADDLING SQRT (paper/FINDINGS.md §C8). The reduction is a pure
 * arb_min over real parts — there is NO sqrt anywhere — so §C8 cannot bite (it
 * is vacuous here, unlike the acb_abs reduction in rac_opnxn_arb.c which goes
 * through the certified-nonnegative arb_sqrtpos).
 *
 * FAIL-LOUD (Rule 4): assert H is square and (numerically) Hermitian via
 * acb_overlaps. No spectral precondition (min lambda is defined on a degenerate
 * spectrum).
 */
#include "rac/rac_weyl.h"

#include <assert.h>

/* Hermiticity for an acb_mat enclosure: H[i,j] must be reconcilable with
 * conj(H[j,i]) as balls (acb_overlaps rejects only provably-distinct balls). */
static void assert_hermitian_acb(const acb_mat_t H, slong n)
{
    acb_t c;
    acb_init(c);
    for (slong i = 0; i < n; i++)
        for (slong j = 0; j < n; j++) {
            acb_conj(c, acb_mat_entry(H, j, i));
            assert(acb_overlaps(acb_mat_entry(H, i, j), c) &&
                   "rac_weyl_arb: H not Hermitian");
        }
    acb_clear(c);
}

void rac_lambda_min_herm_arb(arb_t out, const acb_mat_t H, slong prec)
{
    slong n = acb_mat_nrows(H);
    assert(n >= 1 && acb_mat_ncols(H) == n && "rac_weyl_arb: H not square (n>=1)");
    assert_hermitian_acb(H, n);

    /* Seed: floating-point eigenvalues E_approx and right eigenvectors R_approx
     * via shifted QR (no rigor needed — it only seeds the certified bound).
     * NULL tol / 0 maxiter use FLINT defaults. */
    acb_ptr E_approx = _acb_vec_init(n);
    acb_mat_t R_approx;
    acb_mat_init(R_approx, n, n);
    acb_mat_approx_eig_qr(E_approx, NULL, R_approx, H, NULL, 0, prec);

    /* Rigorous global enclosure: every eigenvalue is within `eps` of some
     * E_approx[k]. Never aborts; rigorous on any (incl. degenerate) spectrum. */
    mag_t eps;
    mag_init(eps);
    acb_mat_eig_global_enclosure(eps, H, E_approx, R_approx, prec);

    /* out = min_k Re(E_approx[k] +- eps)  (rigorously contains lambda_min). */
    arb_t rk;
    acb_t bk;
    arb_init(rk);
    acb_init(bk);
    for (slong i = 0; i < n; i++) {
        acb_set(bk, E_approx + i);
        acb_add_error_mag(bk, eps);      /* certified ball B_k = E_k +- eps */
        arb_set(rk, acb_realref(bk));    /* Re(B_k): contains Re(lambda) if in B_k */
        if (i == 0) arb_set(out, rk);
        else arb_min(out, out, rk, prec);
    }
    arb_clear(rk);
    acb_clear(bk);

    mag_clear(eps);
    _acb_vec_clear(E_approx, n);
    acb_mat_clear(R_approx);
}
