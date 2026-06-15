/* rac_weyl.c — double-path lambda_min extractor and the fact:weyl-corollary
 * verifier (main.tex:1042). Realizes:
 *   lambda_min(H) = min_i lambda_i(H)                     (extractor)
 *   |lambda_min(A) - lambda_min(B)| <= ||A - B||          (fact:weyl-corollary)
 * The eigenvalue-floor sibling of rac_opnxn.c (which returns max_i |lambda_i|);
 * the arb (certified) path lives in rac_weyl_arb.c so each file stays under the
 * ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * GROUND TRUTH (main.tex:1042-1044, fact:weyl-corollary, VERBATIM):
 *   "Let A,B in Herm(C^d) and eps >= 0. Then, ||A - B|| <= eps implies
 *    |lambda_min(A) - lambda_min(B)| <= eps."
 * a DIRECT consequence of Weyl's inequality (lem:spectral-stab, main.tex:1033,
 * EXTERNAL — cited, NOT reproved): |lambda_i(A+B) - lambda_i(A)| <= ||B||. With
 * the perturbation P = B - A and i the index attaining lambda_min,
 *   |lambda_min(A) - lambda_min(B)| <= ||B - A|| = ||A - B||.
 * The sharp eps-free inequality (right-hand side ||A-B||) is the spec the
 * verifier asserts; the eps-version is its immediate corollary.
 *
 * REALIZATION (Law 2 — reuse LAPACK, do not hand-roll an eigensolver).
 * LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', n, ...) returns the n real
 * eigenvalues of the n x n Hermitian H in ASCENDING order; lambda_min is w[0].
 * 'N' = eigenvalues only, 'U' = upper triangle. zheev OVERWRITES its matrix, so
 * we copy H into a heap buffer first. This is the SAME call rac_opnxn.c makes,
 * differing only in the reduction: min(w) here vs max|w| there. The verifier
 * forms the Hermitian difference A-B and takes ||A-B|| via the frozen
 * rac_opnxn_opnorm_herm_d (Law 2 — reuse the n x n operator-norm primitive).
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): assert n>=1 and H Hermitian. NO spectral
 * precondition — lambda_min is well defined on a degenerate spectrum, so unlike
 * a pinch this routine does not require a nonzero gap. The verifier additionally
 * asserts the paper inequality holds (with a tiny rounding tolerance) and would
 * abort loudly if the extractor ever returned a wrong floor.
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_weyl.h"
#include "rac/rac_opnxn.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

#include <lapacke.h>

/* tolerance for the Hermiticity invariant, scaled by the largest entry
 * magnitude (mirrors rac_opnxn.c RAC_HERM_TOL convention). */
#define RAC_HERM_TOL 1e-9

/* rounding slack for the corollary inequality assert: zheev eigenvalues and the
 * opnorm both carry ~1e-12 floating error, so a strict <= would spuriously fire
 * exactly at the (tightness) equality case. Scaled by ||A-B|| below. */
#define RAC_WEYL_TOL 1e-9

static void assert_hermitian(const double _Complex *H, int n)
{
    double scale = 0.0;
    for (int k = 0; k < n * n; k++) {
        double v = cabs(H[k]);
        if (v > scale) scale = v;
    }
    double tol = RAC_HERM_TOL * (scale > 1.0 ? scale : 1.0);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            assert(cabs(H[i * n + j] - conj(H[j * n + i])) <= tol &&
                   "rac_weyl: H not Hermitian");
}

double rac_lambda_min_herm_d(const double _Complex *H, int n)
{
    assert(n >= 1 && "rac_weyl: n must be >= 1");
    assert_hermitian(H, n);

    /* zheev clobbers the matrix; copy first. Row-major, n x n, heap (n is
     * arbitrary). */
    lapack_complex_double *M = malloc((size_t)n * n * sizeof(*M));
    double *w = malloc((size_t)n * sizeof(*w));
    assert(M != NULL && w != NULL && "rac_weyl: allocation failed");
    for (int k = 0; k < n * n; k++) M[k] = H[k];

    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', n, M, n, w);
    assert(info == 0 && "rac_weyl: LAPACKE_zheev failed to converge");

    /* eigenvalues ascending => lambda_min = w[0]. */
    double lo = w[0];

    free(M);
    free(w);
    return lo;
}

double rac_weyl_corollary_check_d(const double _Complex *A,
                                  const double _Complex *B, int n)
{
    assert(n >= 1 && "rac_weyl: n must be >= 1");
    assert_hermitian(A, n);
    assert_hermitian(B, n);

    /* D = A - B is Hermitian (difference of Hermitians); ||D|| via the frozen
     * n x n operator-norm primitive (Law 2). */
    double _Complex *D = malloc((size_t)n * n * sizeof(*D));
    assert(D != NULL && "rac_weyl: allocation failed");
    for (int k = 0; k < n * n; k++) D[k] = A[k] - B[k];
    double normAB = rac_opnxn_opnorm_herm_d(D, n);
    free(D);

    double dlmin = fabs(rac_lambda_min_herm_d(A, n) - rac_lambda_min_herm_d(B, n));

    /* fact:weyl-corollary: |lambda_min(A)-lambda_min(B)| <= ||A-B||. Assert with
     * a scaled rounding slack (the equality case sits right at the boundary). */
    double tol = RAC_WEYL_TOL * (normAB > 1.0 ? normAB : 1.0);
    assert(dlmin <= normAB + tol &&
           "fact:weyl-corollary VIOLATED: |dlambda_min| > ||A-B||");

    /* certified margin (nonnegative up to rounding): the slack ||A-B|| -
     * |dlambda_min| the caller can inspect for tightness. */
    return normAB - dlmin;
}
