/* test_opnxn.c — cross-checks for the general n x n Hermitian operator-norm
 * primitive (include/rac/rac_opnxn.h). Written BEFORE the impl (TDD, CLAUDE.md
 * Rule 7); every assertion checks a VALUE or the paper identity
 * ||H|| = max_i |lambda_i| (main.tex:970-973, 1364-1366), never mere "no crash"
 * (Rule 5). Strongest checks (Rule 6):
 *
 *  (1) n=4 AGREEMENT with the FROZEN rac_op4x4 oracle on 2000 random Hermitian
 *      4x4: rac_opnxn_opnorm_herm_d must reproduce rac_op4x4_opnorm_herm_d to
 *      ~1e-12, and the arb paths must produce overlapping certified balls. This
 *      is the ANCHOR — the new general routine must match the frozen n=4 one.
 *  (2) n=8 KNOWN spectra as exact oracles:
 *        diag(1,-2,3,-4,5,-6,7,-8)  -> ||.|| = 8   (dominant eigenvalue NEGATIVE)
 *        X (x) X (x) X (eigvals +-1) -> ||.|| = 1
 *        2 * I_8                     -> ||.|| = 2
 *        diag(3,-9,1,2,-4,5,-1,0)   -> ||.|| = 9   (MUTATION witness max|.| vs max.)
 *      plus random 8x8 Hermitian validated against an INDEPENDENT LAPACKE_zheev
 *      call done in the test itself (Law 2 reference, general n).
 *  (3) DEGENERATE n=8 (I_8, repeated eigenvalues, rotated degenerate blocks):
 *      the arb certified method (acb_mat_eig_global_enclosure) must return the
 *      correct norm and NOT abort the way acb_mat_eig_simple / _multiple would.
 *  (4) DOUBLE vs ARB@prec=53 for n=2,4,8 (assert_certified containment + tight
 *      radius); a junk-wide ball or biased midpoint is REJECTED.
 *
 * The non-Hermitian fail-loud assert (Rule 4) is the library's guard; per the
 * suite convention (test_op4x4.c) an abort is intended behaviour, so it is NOT
 * exercised as a failing ctest. Compiled WITHOUT -DNDEBUG so assert() is live.
 */
#define LAPACK_COMPLEX_C99
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <lapacke.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_op4x4.h"
#include "rac/rac_opnxn.h"

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random n x n Hermitian, row-major H[i*n+j], H[j*n+i] = conj(H[i*n+j]). */
static void rand_herm(double _Complex *H, int n)
{
    for (int i = 0; i < n; i++) {
        H[i * n + i] = frand(); /* real diagonal */
        for (int j = i + 1; j < n; j++) {
            double _Complex z = frand() + frand() * I;
            H[i * n + j] = z;
            H[j * n + i] = conj(z);
        }
    }
}

/* INDEPENDENT reference: ||H|| = max|lambda| via LAPACKE_zheev (eigenvalues only,
 * ascending), general n. The oracle the impl's own LAPACKE call must match and
 * the value the arb certified ball must contain. */
static double zheev_opnorm(const double _Complex *H, int n)
{
    lapack_complex_double *M = malloc((size_t)n * n * sizeof(*M));
    double *w = malloc((size_t)n * sizeof(*w));
    for (int k = 0; k < n * n; k++) M[k] = H[k]; /* row-major copy (zheev clobbers) */
    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', n, M, n, w);
    assert(info == 0);
    double m = fabs(w[0]);
    for (int i = 1; i < n; i++)
        if (fabs(w[i]) > m) m = fabs(w[i]);
    free(M);
    free(w);
    return m;
}

/* build an n x n acb_mat_t (exact, zero-radius) from a row-major double buffer. */
static void d_to_acb_mat(acb_mat_t out, const double _Complex *H, int n)
{
    acb_mat_init(out, n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(H[i * n + j]), cimag(H[i * n + j]));
}

/* tensor product P (x) Q of an (a x a) and a (b x b) row-major buffer into an
 * (ab x ab) row-major H: H[(b i_p + i_q)*ab + (b j_p + j_q)] = P_{ip jp} Q_{iq jq}. */
static void kron(double _Complex *H, const double _Complex *P, int a,
                 const double _Complex *Q, int b)
{
    int ab = a * b;
    for (int ip = 0; ip < a; ip++)
        for (int iq = 0; iq < b; iq++)
            for (int jp = 0; jp < a; jp++)
                for (int jq = 0; jq < b; jq++)
                    H[(b * ip + iq) * ab + (b * jp + jq)] =
                        P[ip * a + jp] * Q[iq * b + jq];
}

/* ---- (1) n=4 AGREEMENT with the FROZEN rac_op4x4 oracle ------------------ */

static void test_agree_op4x4(void)
{
    for (int t = 0; t < 2000; t++) {
        double _Complex H[16];
        rand_herm(H, 4);
        /* double path: must reproduce the frozen 4x4 oracle exactly (both call
         * LAPACKE_zheev under the hood, so agreement is to ~machine eps). */
        double a = rac_opnxn_opnorm_herm_d(H, 4);
        double b = rac_op4x4_opnorm_herm_d(H);
        assert(fabs(a - b) < 1e-12 &&
               "n=4 double path disagrees with frozen rac_op4x4 oracle");

        /* arb path: the two certified balls must OVERLAP (both rigorously
         * enclose the same max|lambda|). */
        acb_mat_t M;
        d_to_acb_mat(M, H, 4);
        arb_t n1, n4;
        arb_init(n1);
        arb_init(n4);
        rac_opnxn_opnorm_herm_arb(n1, M, 53);
        rac_op4x4_opnorm_herm_arb(n4, M, 53);
        assert(arb_overlaps(n1, n4) &&
               "n=4 arb path disjoint from frozen rac_op4x4 ball");
        arb_clear(n1);
        arb_clear(n4);
        acb_mat_clear(M);
    }
}

/* ---- (2) n=8 KNOWN spectra + random vs zheev ---------------------------- */

static void test_known_n8(void)
{
    /* diag(1,-2,3,-4,5,-6,7,-8): max|lambda| = 8, dominant eigenvalue NEGATIVE.
     * A max(.) impl (vs max|.|) returns 7 -> a mutation witness. */
    double _Complex D1[64] = {0};
    double d1[8] = {1, -2, 3, -4, 5, -6, 7, -8};
    for (int i = 0; i < 8; i++) D1[i * 8 + i] = d1[i];
    assert(fabs(rac_opnxn_opnorm_herm_d(D1, 8) - 8.0) < 1e-13);

    /* diag(3,-9,1,2,-4,5,-1,0): max|lambda| = 9, dominant NEGATIVE. The primary
     * MUTATION witness: a max(.) impl returns 5, not 9. */
    double _Complex D2[64] = {0};
    double d2[8] = {3, -9, 1, 2, -4, 5, -1, 0};
    for (int i = 0; i < 8; i++) D2[i * 8 + i] = d2[i];
    assert(fabs(rac_opnxn_opnorm_herm_d(D2, 8) - 9.0) < 1e-13);

    /* X (x) X (x) X: eigenvalues +-1, so ||.|| = 1. */
    const double _Complex X[4] = {0, 1, 1, 0};
    double _Complex XX[16], XXX[64];
    kron(XX, X, 2, X, 2);
    kron(XXX, XX, 4, X, 2);
    assert(fabs(rac_opnxn_opnorm_herm_d(XXX, 8) - 1.0) < 1e-13);

    /* 2 * I_8: ||.|| = 2. */
    double _Complex I8[64] = {0};
    for (int i = 0; i < 8; i++) I8[i * 8 + i] = 2.0;
    assert(fabs(rac_opnxn_opnorm_herm_d(I8, 8) - 2.0) < 1e-13);

    /* random 8x8 Hermitian validated against the independent zheev reference. */
    for (int t = 0; t < 2000; t++) {
        double _Complex H[64];
        rand_herm(H, 8);
        assert(fabs(rac_opnxn_opnorm_herm_d(H, 8) - zheev_opnorm(H, 8)) < 1e-10);
    }
}

/* ---- (3) DEGENERATE n=8 through the arb path (must not abort) ------------ */

/* assert the arb norm of an n x n H contains, and is tight about, `expected`. */
static void check_arb_value(const double _Complex *H, int n, double expected,
                            slong prec)
{
    acb_mat_t M;
    d_to_acb_mat(M, H, n);
    arb_t nrm;
    arb_init(nrm);
    rac_opnxn_opnorm_herm_arb(nrm, M, prec);

    arf_t y;
    arf_init(y);
    arf_set_d(y, expected);
    assert(arb_contains_arf(nrm, y) &&
           "arb degenerate: expected norm escapes the certified ball");
    double rad = mag_get_d(arb_radref(nrm));
    assert(rad < 1e-11 && "arb degenerate: ball radius too wide");

    arf_clear(y);
    arb_clear(nrm);
    acb_mat_clear(M);
}

static void test_degenerate_n8(void)
{
    const slong prec = 64;

    /* I_8: lambda = 1 with multiplicity 8. acb_mat_eig_simple would terminate;
     * the global-enclosure path certifies the cluster. ||.|| = 1. */
    double _Complex I8[64] = {0};
    for (int i = 0; i < 8; i++) I8[i * 8 + i] = 1.0;
    check_arb_value(I8, 8, 1.0, prec);

    /* diag(4,4,4,4,-4,-4,-4,-4): two clusters of multiplicity 4. ||.|| = 4. The
     * exactly-diagonal repeated spectrum on which acb_mat_eig_multiple aborts. */
    double _Complex D[64] = {0};
    for (int i = 0; i < 4; i++) D[i * 8 + i] = 4.0;
    for (int i = 4; i < 8; i++) D[i * 8 + i] = -4.0;
    check_arb_value(D, 8, 4.0, prec);

    /* ROTATED degenerate blocks: place the 2x2 block [[1,2],[2,1]] (eigenvalues
     * 3,-1) on the four index pairs (0,1),(2,3),(4,5),(6,7). The spectrum is
     * {3,-1} each with multiplicity 4, but H is genuinely off-diagonal so the
     * cluster structure must be discovered. max|.| = 3. */
    double _Complex R[64] = {0};
    for (int p = 0; p < 8; p += 2) {
        R[p * 8 + p] = 1;       R[p * 8 + (p + 1)] = 2;
        R[(p + 1) * 8 + p] = 2; R[(p + 1) * 8 + (p + 1)] = 1;
    }
    assert(fabs(rac_opnxn_opnorm_herm_d(R, 8) - 3.0) < 1e-12);
    check_arb_value(R, 8, 3.0, prec);

    /* a complex-entried degenerate 8x8: X (x) Y (x) X has eigenvalues +-1, each
     * of multiplicity 4. ||.|| = 1. */
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex Y[4] = {0, -I, I, 0};
    double _Complex XY[16], XYX[64];
    kron(XY, X, 2, Y, 2);
    kron(XYX, XY, 4, X, 2);
    check_arb_value(XYX, 8, 1.0, prec);
}

/* ---- (4) DOUBLE vs ARB@prec=53 certified (n=2,4,8) ---------------------- */

#define RAC_ARB_SLACK  1e-11   /* widen the ball to absorb the double's rounding */
#define RAC_ARB_RADMAX 1e-11   /* reject junk-wide balls; measured max rad ~1e-13
                                * over the random + degenerate sweep at prec=53. */

static void assert_certified(const arb_t ball, double dval)
{
    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set(wide, ball);
    arb_set_d(slack, RAC_ARB_SLACK);
    arb_add_error(wide, slack);
    arf_set_d(y, dval);
    assert(arb_contains_arf(wide, y) &&
           "arb certification: double value escapes widened ball");
    double rad = mag_get_d(arb_radref(ball));
    assert(rad < RAC_ARB_RADMAX &&
           "arb certification: ball radius too wide (not a tight enclosure)");
    arb_clear(wide); arb_clear(slack); arf_clear(y);
}

static void check_double_vs_arb(const double _Complex *H, int n, slong prec)
{
    double on = rac_opnxn_opnorm_herm_d(H, n);
    acb_mat_t M;
    d_to_acb_mat(M, H, n);
    arb_t aon;
    arb_init(aon);
    rac_opnxn_opnorm_herm_arb(aon, M, prec);
    assert_certified(aon, on);
    arb_clear(aon);
    acb_mat_clear(M);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    const int ns[3] = {2, 4, 8};
    for (int k = 0; k < 3; k++) {
        int n = ns[k];
        double _Complex *H = malloc((size_t)n * n * sizeof(*H));
        for (int t = 0; t < 300; t++) {
            rand_herm(H, n);
            check_double_vs_arb(H, n, prec);
        }
        free(H);
    }
}

int main(void)
{
    srand(20260615u);
    test_agree_op4x4();
    test_known_n8();
    test_degenerate_n8();
    test_double_vs_arb();
    printf("test_opnxn: all assertions passed\n");
    return 0;
}
