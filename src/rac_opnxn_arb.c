/* rac_opnxn_arb.c — certified (arb/acb) path of the GENERAL n x n Hermitian
 * operator norm. Returns a verified enclosure of ||H|| = max_i |lambda_i(H)|
 * (main.tex:970-973, 1364-1366), the arb sibling of rac_opnxn.c and the
 * n-dimensional generalization of the frozen rac_op4x4_arb.c.
 *
 * WHY NOT acb_mat_eig_simple / acb_mat_eig_multiple: eig_simple by design
 * TERMINATES (returns 0) instead of computing clusters when eigenvalues cannot be
 * isolated; and eig_multiple, while it certifies multiplicities for most inputs,
 * FAILS (returns 0, nan output) on an exactly-diagonal repeated spectrum such as
 * diag(4,4,4,4,-4,-4,-4,-4) — the within-cluster seed eigenvectors are not a
 * clean enough basis for the Rump validation. The n x n objects this primitive
 * serves (the 8x8 3-qubit commutator of thm:comm-propagates-down, snapped /
 * Pauli-tensor operators) are routinely such degenerate operators, so we need a
 * method that NEVER aborts.
 *
 * REALIZATION — global eigenvalue enclosure (Bauer-Fike / Miyajima, FLINT
 * acb_mat_eig_global_enclosure). Given approximate eigenvalues E_approx and right
 * eigenvectors R_approx (from the floating-point acb_mat_approx_eig_qr seed), it
 * returns a rigorous mag `eps` such that EVERY eigenvalue lambda of H lies within
 * `eps` of some E_approx[k]. This never aborts and is rigorous on any spectrum,
 * degenerate or not. We then form the certified balls B_k = E_approx[k] +- eps
 * and return  out = max_k |B_k|. Identical strategy to rac_op4x4_arb.c, with the
 * fixed 4 replaced by a runtime n (so the seed vectors are heap acb objects).
 *
 * RIGOR of the max. The union of the B_k contains all eigenvalues, so the
 * dominant lambda* (|lambda*| = max|lambda|) lies in some B_{k*}; hence
 * |lambda*| in acb_abs(B_{k*}) subset arb_max_k acb_abs(B_k) = out. So `out`
 * rigorously CONTAINS max|lambda|, with radius ~ eps (tight: ~1e-13 at prec=53 on
 * random Hermitians, exactly 0 on exact degenerate spectra).
 *
 * NO ZERO-STRADDLING SQRT (paper/FINDINGS.md §C8). |B_k| is taken with acb_abs,
 * which computes sqrt(re^2 + im^2) via the certified-nonnegative arb_sqrtpos; the
 * radicand is provably >= 0 so the ball never straddles zero. No bare arb_sqrt.
 *
 * FAIL-LOUD (Rule 4): assert H is square and (numerically) Hermitian via
 * acb_overlaps. No spectral precondition (max|.| is defined on a degenerate
 * spectrum).
 */
#include "rac/rac_opnxn.h"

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
                   "rac_opnxn_arb: H not Hermitian");
        }
    acb_clear(c);
}

void rac_opnxn_opnorm_herm_arb(arb_t out, const acb_mat_t H, slong prec)
{
    slong n = acb_mat_nrows(H);
    assert(n >= 1 && acb_mat_ncols(H) == n && "rac_opnxn_arb: H not square (n>=1)");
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

    /* out = max_k |E_approx[k] +- eps|  (rigorously contains max|lambda|). */
    arb_t ai;
    acb_t bk;
    arb_init(ai);
    acb_init(bk);
    for (slong i = 0; i < n; i++) {
        acb_set(bk, E_approx + i);
        acb_add_error_mag(bk, eps);      /* certified ball B_k = E_k +- eps */
        acb_abs(ai, bk, prec);           /* |B_k|, via arb_sqrtpos (FINDINGS §C8) */
        if (i == 0) arb_set(out, ai);
        else arb_max(out, out, ai, prec);
    }
    arb_clear(ai);
    acb_clear(bk);

    mag_clear(eps);
    _acb_vec_clear(E_approx, n);
    acb_mat_clear(R_approx);
}
