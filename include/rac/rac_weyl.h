/* rac_weyl.h — fact:weyl-corollary (main.tex:1042), the smallest-eigenvalue
 * stability corollary of Weyl's inequality, plus the lambda_min extractor it
 * needs. This is the eigenvalue-floor sibling of the operator-norm primitive
 * rac_opnxn.h (which returns max_i |lambda_i|): here we return min_i lambda_i.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *  - Weyl's inequality (lem:spectral-stab, main.tex:1033-1039), EXTERNAL — cited,
 *    NOT reproved (CLAUDE.md "external ingredients"; e.g. Tao 2010):
 *      "Let A,B in Herm(C^d). Then, for all i in [d],
 *           |lambda_i(A+B) - lambda_i(A)| <= ||B|| ,
 *       where lambda_i(A) and lambda_i(A+B) denote the i-th eigenvalues."
 *  - fact:weyl-corollary (main.tex:1042-1044), the result THIS file realizes
 *    (a DIRECT consequence of Weyl's inequality, VERBATIM):
 *      "Let A,B in Herm(C^d) and eps >= 0. Then, ||A - B|| <= eps implies
 *           |lambda_min(A) - lambda_min(B)| <= eps."
 *    Proof (one line, not reproved here): write B = A + (B - A); by Weyl applied
 *    to the perturbation (B - A) at the index attaining lambda_min,
 *      |lambda_min(A) - lambda_min(B)| <= ||B - A|| = ||A - B|| <= eps.
 *    The sharp form (the spec the test asserts) is the eps-free inequality
 *      |lambda_min(A) - lambda_min(B)| <= ||A - B||
 *    of which the eps-version is the immediate corollary.
 *
 * STORAGE CONVENTION (rac.h, row-major). An n x n operator is a length-n^2
 * row-major `double _Complex` buffer:  H[i*n + j] = entry (i,j),  i,j in 0..n-1.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): LAPACKE_zheev('N','U',n) returns the n real
 *    eigenvalues ASCENDING; lambda_min is w[0]. Modelled on rac_opnxn.c but
 *    returns min(w), not max|w|. zheev clobbers its matrix arg, so H is copied.
 *  - arb path (suffix _arb): a CERTIFIED enclosure of lambda_min via the same
 *    degeneracy-proof seed+certify strategy as rac_opnxn_arb.c
 *    (acb_mat_approx_eig_qr seed + acb_mat_eig_global_enclosure), but reducing
 *    with the MINIMUM REAL PART of the certified eigenvalue balls B_k (Hermitian
 *    => real spectrum) via arb_min over acb_realref(B_k), NOT max|B_k|. Never
 *    uses acb_mat_eig_simple/_multiple (they abort on degenerate spectra). No
 *    zero-straddling arb_sqrt: the min-real-part reduction uses only arb_min on
 *    real parts, no sqrt at all (paper/FINDINGS.md §C8 is vacuous here).
 * The primary cross-check is double vs arb@prec=53 (tests/test_weyl.c):
 * certified containment of the double lambda_min AND a tight ball radius.
 *
 * RIGOR of the arb min. The global enclosure guarantees every eigenvalue lambda
 * of H lies within eps of some E_approx[k], i.e. lambda in some B_k. The true
 * (real) lambda_min lies in some B_{k*}, so lambda_min in Re(B_{k*}); also each
 * E_approx[k] is within eps of a true eigenvalue >= lambda_min, so
 * sup(Re(B_k)) >= lambda_min for all k. Hence
 *   inf(arb_min_k Re(B_k)) = min_k inf(Re(B_k)) <= lambda_min  and
 *   sup(arb_min_k Re(B_k)) = min_k sup(Re(B_k)) >= lambda_min,
 * so the returned ball rigorously CONTAINS lambda_min, with radius ~ eps.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). Both extractor paths
 * assert n>=1 and H Hermitian. There is NO spectral precondition: lambda_min is
 * well defined on a degenerate spectrum, so degeneracy is a happy path.
 * rac_weyl_corollary_check_d asserts the paper inequality
 * |lambda_min(A)-lambda_min(B)| <= ||A-B|| (A-B is Hermitian) and returns the
 * slack ||A-B|| - |lambda_min(A)-lambda_min(B)| >= 0 (the certified margin).
 */
#ifndef RAC_WEYL_H
#define RAC_WEYL_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* Smallest eigenvalue of an n x n HERMITIAN H (row-major length-n^2,
 * H[i*n+j]=(i,j)):  lambda_min(H) = min_i lambda_i(H),  via LAPACKE_zheev
 * (eigenvalues only, ascending => w[0]). Asserts n>=1 and H Hermitian. */
double rac_lambda_min_herm_d(const double _Complex *H, int n);

/* Verify fact:weyl-corollary (main.tex:1042) for the Hermitian pair A,B (both
 * n x n, row-major). Asserts the sharp inequality
 *   |lambda_min(A) - lambda_min(B)|  <=  ||A - B||
 * (||A - B|| computed via rac_opnxn_opnorm_herm_d on the Hermitian A-B) and
 * returns the nonnegative certified margin  ||A - B|| - |dlambda_min| >= 0.
 * Asserts n>=1 and A,B Hermitian. */
double rac_weyl_corollary_check_d(const double _Complex *A,
                                  const double _Complex *B, int n);

/* ---- arb path (suffix _arb; certified ball at precision `prec`) ----------- */

/* Smallest eigenvalue of an n x n HERMITIAN acb_mat_t H as a CERTIFIED arb ball:
 *   out = enclosure of  min_i lambda_i(H).
 * Handles degenerate/repeated spectra without aborting (acb_mat_approx_eig_qr
 * seed + acb_mat_eig_global_enclosure certification; min over the REAL PARTS of
 * the certified balls B_k = E_approx[k] +- eps via arb_min on acb_realref). No
 * sqrt at all, so paper/FINDINGS.md §C8 cannot bite. `out` must be an
 * initialized arb_t; H must be a square (n x n) acb_mat_t. Asserts H is
 * (numerically) Hermitian. */
void rac_lambda_min_herm_arb(arb_t out, const acb_mat_t H, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_WEYL_H */
