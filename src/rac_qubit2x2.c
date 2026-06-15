/* rac_qubit2x2.c — double-path 2x2 Hermitian spectral primitive + small-matrix
 * helpers (Layer 0). Realizes the spectral decomposition (main.tex:980), gap
 * (main.tex:983-985), operator norm (main.tex:970-973), and commutator
 * (main.tex:989-991). The arb (certified) path lives in rac_qubit2x2_arb.c so
 * each file stays under the ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * CLOSED FORM (main.tex:980-985). For A = [[a,b],[conj(b),d]] with a,d real,
 * s = (a+d)/2 and r = sqrt((a-d)^2 + 4|b|^2):
 *     lambda_min = s - r/2,  lambda_max = s + r/2,  Delta(A) = r,
 * and Pi onto the lambda_min eigenspace (when r > 0) is
 *     Pi_min = (A - lambda_max I) / (lambda_min - lambda_max).
 * The pinch proof fixes Pi as the lambda_min projector (main.tex:1240-1248).
 * Preferred over zheev (Law 2): exact up to rounding for the 2x2 case and with
 * no aborting degenerate branch; validated against zheev in the tests.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): assert Hermiticity on eig/gap/herm-op-norm;
 * assert Delta(A) > 0 before forming a projector (paper/FINDINGS.md §C1).
 */
#include "rac/rac_qubit2x2.h"

#include <assert.h>
#include <complex.h>
#include <math.h>

/* tolerance for the Hermiticity invariant: |A01 - conj(A10)| and the imaginary
 * parts of the (real) diagonal must vanish to this absolute slack. Scaled by the
 * largest entry magnitude so it tracks the input's scale. */
#define RAC_HERM_TOL 1e-9

static double max_abs4(const double _Complex A[4])
{
    double m = 0.0;
    for (int k = 0; k < 4; k++) {
        double v = cabs(A[k]);
        if (v > m) m = v;
    }
    return m;
}

static void assert_hermitian(const double _Complex A[4])
{
    double scale = max_abs4(A);
    double tol = RAC_HERM_TOL * (scale > 1.0 ? scale : 1.0);
    assert(fabs(cimag(A[0])) <= tol && "rac_2x2: A00 not real (non-Hermitian)");
    assert(fabs(cimag(A[3])) <= tol && "rac_2x2: A11 not real (non-Hermitian)");
    assert(cabs(A[1] - conj(A[2])) <= tol && "rac_2x2: A01 != conj(A10)");
}

/* half-trace s and gap r = sqrt((a-d)^2 + 4|b|^2) (main.tex:984). */
static void herm_sr(const double _Complex A[4], double *s, double *r)
{
    double a = creal(A[0]), d = creal(A[3]);
    double bmag = cabs(A[1]); /* |A01| */
    double diff = a - d;
    *s = 0.5 * (a + d);
    *r = sqrt(diff * diff + 4.0 * bmag * bmag);
}

void rac_2x2_herm_eig_d(const double _Complex A[4], double *lmin, double *lmax,
                        double _Complex Pi_min[4])
{
    assert_hermitian(A);
    double s, r;
    herm_sr(A, &s, &r);
    double lo = s - 0.5 * r;
    double hi = s + 0.5 * r;
    if (lmin) *lmin = lo;
    if (lmax) *lmax = hi;

    if (Pi_min) {
        /* Unique eigenbasis requires a nonzero gap (main.tex:1373 footnote;
         * paper/FINDINGS.md §C1). A pinch/projector by a degenerate operator is
         * a loud error, not a silent divide-by-near-zero. */
        assert(r > 0.0 && "rac_2x2: eigenprojector needs Delta(A) > 0");
        /* Pi_min = (A - hi*I) / (lo - hi),  lo - hi = -r. */
        double inv = 1.0 / (lo - hi);
        Pi_min[0] = (A[0] - hi) * inv;
        Pi_min[1] = A[1] * inv;
        Pi_min[2] = A[2] * inv;
        Pi_min[3] = (A[3] - hi) * inv;
    }
}

double rac_2x2_gap_d(const double _Complex A[4])
{
    assert_hermitian(A);
    double s, r;
    herm_sr(A, &s, &r);
    (void)s;
    return r; /* Delta(A) = |lambda_max - lambda_min| = r (main.tex:983-985) */
}

double rac_2x2_opnorm_herm_d(const double _Complex A[4])
{
    assert_hermitian(A);
    double s, r;
    herm_sr(A, &s, &r);
    double lo = s - 0.5 * r, hi = s + 0.5 * r;
    /* ||A|| = max(|lambda_min|, |lambda_max|) (main.tex:1364-1366). */
    return fmax(fabs(lo), fabs(hi));
}

double rac_2x2_opnorm_d(const double _Complex A[4])
{
    /* Largest singular value: sqrt(lambda_max(A^dagger A)) (main.tex:970-973).
     * H = A^dagger A is 2x2 PSD Hermitian; reuse the Hermitian closed form. */
    double _Complex H[4];
    /* (A^dagger A)_{ij} = sum_k conj(A_{ki}) A_{kj}. Row-major A. */
    double _Complex a00 = A[0], a01 = A[1], a10 = A[2], a11 = A[3];
    H[0] = conj(a00) * a00 + conj(a10) * a10;       /* (0,0) */
    H[1] = conj(a00) * a01 + conj(a10) * a11;       /* (0,1) */
    H[2] = conj(a01) * a00 + conj(a11) * a10;       /* (1,0) = conj(H[1]) */
    H[3] = conj(a01) * a01 + conj(a11) * a11;       /* (1,1) */
    double s, r;
    herm_sr(H, &s, &r);
    double hi = s + 0.5 * r; /* lambda_max(A^dagger A) >= 0 */
    if (hi < 0.0) hi = 0.0;  /* guard tiny negative from rounding */
    return sqrt(hi);
}

void rac_2x2_commutator_d(double _Complex out[4], const double _Complex A[4],
                          const double _Complex B[4])
{
    /* [A,B] = AB - BA (main.tex:989-991), row-major 2x2. */
    double _Complex ab0 = A[0] * B[0] + A[1] * B[2];
    double _Complex ab1 = A[0] * B[1] + A[1] * B[3];
    double _Complex ab2 = A[2] * B[0] + A[3] * B[2];
    double _Complex ab3 = A[2] * B[1] + A[3] * B[3];
    double _Complex ba0 = B[0] * A[0] + B[1] * A[2];
    double _Complex ba1 = B[0] * A[1] + B[1] * A[3];
    double _Complex ba2 = B[2] * A[0] + B[3] * A[2];
    double _Complex ba3 = B[2] * A[1] + B[3] * A[3];
    out[0] = ab0 - ba0;
    out[1] = ab1 - ba1;
    out[2] = ab2 - ba2;
    out[3] = ab3 - ba3;
}

double rac_2x2_commutator_norm_d(const double _Complex A[4],
                                 const double _Complex B[4])
{
    double _Complex C[4];
    rac_2x2_commutator_d(C, A, B);
    /* [A,B] is generally not Hermitian (it is anti-Hermitian for Hermitian
     * A,B), so use the general singular-value op-norm. */
    return rac_2x2_opnorm_d(C);
}
