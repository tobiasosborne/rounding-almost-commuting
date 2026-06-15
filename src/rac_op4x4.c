/* rac_op4x4.c — double-path operator norm of a 4x4 Hermitian matrix. Realizes
 * ||H|| = max_i |lambda_i(H)| (main.tex:970-973 operator-norm definition;
 * main.tex:1364-1366 "the operator norm of a Hermitian matrix equals the maximum
 * absolute value of its eigenvalues"). The arb (certified) path lives in
 * rac_op4x4_arb.c so each file stays under the ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * REALIZATION (Law 2 — reuse LAPACK, do not hand-roll a 4x4 eigensolver).
 * LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', 4, ...) returns the four real
 * eigenvalues of the 4x4 Hermitian H in ascending order; we return the maximum
 * of their absolute values. 'N' = eigenvalues only (no vectors), 'U' = read the
 * upper triangle (the lower is reconstructed by Hermiticity). LAPACKE_zheev
 * OVERWRITES its matrix argument, so we copy H into a local buffer first.
 * This is the same reference the 2x2 closed form is validated against; here a
 * 4x4 closed form is impractical, so the library solver IS the double anchor.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): assert H is Hermitian. There is NO spectral
 * precondition — max|lambda| is well defined on a degenerate spectrum, so unlike
 * a pinch this routine does not require a nonzero gap.
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_op4x4.h"

#include <assert.h>
#include <complex.h>
#include <math.h>

#include <lapacke.h>

/* tolerance for the Hermiticity invariant, scaled by the largest entry magnitude
 * (mirrors rac_qubit2x2.c / rac_gapped_pauli.c RAC_HERM_TOL convention). */
#define RAC_HERM_TOL 1e-9

static void assert_hermitian16(const double _Complex H[16])
{
    double scale = 0.0;
    for (int k = 0; k < 16; k++) {
        double v = cabs(H[k]);
        if (v > scale) scale = v;
    }
    double tol = RAC_HERM_TOL * (scale > 1.0 ? scale : 1.0);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            assert(cabs(H[i * 4 + j] - conj(H[j * 4 + i])) <= tol &&
                   "rac_op4x4: H not Hermitian");
}

double rac_op4x4_opnorm_herm_d(const double _Complex H[16])
{
    assert_hermitian16(H);

    /* LAPACKE_zheev clobbers the matrix; copy first. Row-major, 4x4. */
    lapack_complex_double M[16];
    for (int k = 0; k < 16; k++) M[k] = H[k];

    double w[4]; /* eigenvalues, ascending */
    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', 4, M, 4, w);
    assert(info == 0 && "rac_op4x4: LAPACKE_zheev failed to converge");

    /* ||H|| = max_i |lambda_i| (main.tex:1364-1366). */
    double m = fabs(w[0]);
    for (int i = 1; i < 4; i++) {
        double a = fabs(w[i]);
        if (a > m) m = a;
    }
    return m;
}
