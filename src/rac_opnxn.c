/* rac_opnxn.c — double-path operator norm of a GENERAL n x n Hermitian matrix.
 * Realizes ||H|| = max_i |lambda_i(H)| (main.tex:970-973 operator-norm
 * definition; main.tex:1364-1366 "the operator norm of a Hermitian matrix equals
 * the maximum absolute value of its eigenvalues"). The n-dimensional sibling of
 * the frozen rac_op4x4.c; the arb (certified) path lives in rac_opnxn_arb.c so
 * each file stays under the ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * REALIZATION (Law 2 — reuse LAPACK, do not hand-roll an eigensolver).
 * LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', n, ...) returns the n real
 * eigenvalues of the n x n Hermitian H in ascending order; we return the maximum
 * of their absolute values. 'N' = eigenvalues only (no vectors), 'U' = read the
 * upper triangle (the lower is reconstructed by Hermiticity). LAPACKE_zheev
 * OVERWRITES its matrix argument, so we copy H into a heap buffer first (n is
 * arbitrary, so it cannot live on a fixed stack array like the 4x4 case did).
 * For n=4 this is the exact same call rac_op4x4_opnorm_herm_d makes, so the two
 * agree to machine precision — the anchor cross-check in test_opnxn.c.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): assert n>=1 and H Hermitian. There is NO
 * spectral precondition — max|lambda| is well defined on a degenerate spectrum,
 * so unlike a pinch this routine does not require a nonzero gap.
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_opnxn.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

#include <lapacke.h>

/* tolerance for the Hermiticity invariant, scaled by the largest entry magnitude
 * (mirrors rac_op4x4.c / rac_qubit2x2.c RAC_HERM_TOL convention). */
#define RAC_HERM_TOL 1e-9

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
                   "rac_opnxn: H not Hermitian");
}

double rac_opnxn_opnorm_herm_d(const double _Complex *H, int n)
{
    assert(n >= 1 && "rac_opnxn: n must be >= 1");
    assert_hermitian(H, n);

    /* LAPACKE_zheev clobbers the matrix; copy first. Row-major, n x n. n is
     * arbitrary, so the copy and the eigenvalue vector live on the heap. */
    lapack_complex_double *M = malloc((size_t)n * n * sizeof(*M));
    double *w = malloc((size_t)n * sizeof(*w));
    assert(M != NULL && w != NULL && "rac_opnxn: allocation failed");
    for (int k = 0; k < n * n; k++) M[k] = H[k];

    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', n, M, n, w);
    assert(info == 0 && "rac_opnxn: LAPACKE_zheev failed to converge");

    /* ||H|| = max_i |lambda_i| (main.tex:1364-1366). */
    double m = fabs(w[0]);
    for (int i = 1; i < n; i++) {
        double a = fabs(w[i]);
        if (a > m) m = a;
    }

    free(M);
    free(w);
    return m;
}
