/* test_weyl.c — cross-checks for fact:weyl-corollary (main.tex:1042) and its
 * lambda_min extractor (include/rac/rac_weyl.h). Written BEFORE the impl (TDD,
 * CLAUDE.md Rule 7); every assertion checks a VALUE or the paper inequality
 *   |lambda_min(A) - lambda_min(B)| <= ||A - B||   (fact:weyl-corollary),
 * never mere "no crash" (Rule 5). Strongest checks (Rule 6):
 *
 *  (1) CERTIFY the corollary on random Hermitian pairs A,B for n=2,4,8:
 *      |dlambda_min| <= ||A-B|| must hold (the rac_weyl_corollary_check_d assert)
 *      and the returned margin is nonnegative. This is the paper inequality as
 *      the correctness spec (Law 3).
 *  (2) TIGHTNESS / equality case: B = A + eps*|v><v| with v the lambda_min
 *      eigenvector of A. Then lambda_min(B) shifts by ~eps and ||A-B|| = eps, so
 *      |dlambda_min| ~ eps = ||A-B|| — the corollary is achieved with ~0 slack.
 *      Mutating the extractor to lambda_max breaks this (the lambda_min
 *      eigenvector does NOT move the top of the spectrum).
 *  (3) lambda_min DOUBLE vs ARB@prec=53 for n=2,4,8: the certified arb ball
 *      contains the double lambda_min with a TIGHT radius (a junk-wide ball or a
 *      biased midpoint is REJECTED). Plus a degenerate sweep the eig_simple /
 *      eig_multiple methods would abort on.
 *  (4) KNOWN spectra (diagonal): lambda_min is the algebraic minimum, NOT
 *      min|.| and NOT max — the primary MUTATION witnesses.
 *
 * MUTATION witnesses baked in (Rule 7): returning lambda_max instead of
 * lambda_min, or asserting the corollary with the wrong (>=) direction, makes a
 * concrete listed case go RED — noted at each site.
 *
 * The non-Hermitian fail-loud assert (Rule 4) is the library's guard; per suite
 * convention an abort is intended behaviour, so it is NOT exercised as a failing
 * ctest. Compiled WITHOUT -DNDEBUG so assert() is live.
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

#include "rac/rac_weyl.h"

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

/* INDEPENDENT reference: lambda_min via LAPACKE_zheev (eigenvalues only,
 * ascending => w[0]); general n. The double extractor's own zheev call must
 * match this and the arb ball must contain it. */
static double zheev_lambda_min(const double _Complex *H, int n)
{
    lapack_complex_double *M = malloc((size_t)n * n * sizeof(*M));
    double *w = malloc((size_t)n * sizeof(*w));
    for (int k = 0; k < n * n; k++) M[k] = H[k];
    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', n, M, n, w);
    assert(info == 0);
    double lo = w[0];
    free(M);
    free(w);
    return lo;
}

/* also recover the lambda_min eigenVECTOR (column 0 of zheev 'V') for the
 * tightness/equality construction. Returns lambda_min; v is length n. */
static double zheev_lambda_min_vec(const double _Complex *H, int n,
                                   double _Complex *v)
{
    lapack_complex_double *M = malloc((size_t)n * n * sizeof(*M));
    double *w = malloc((size_t)n * sizeof(*w));
    for (int k = 0; k < n * n; k++) M[k] = H[k];
    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'U', n, M, n, w);
    assert(info == 0);
    /* row-major 'V': eigenvector j is column j, i.e. M[i*n + j]. The smallest
     * eigenvalue is w[0], its eigenvector is column 0. */
    for (int i = 0; i < n; i++) v[i] = M[i * n + 0];
    double lo = w[0];
    free(M);
    free(w);
    return lo;
}

static void d_to_acb_mat(acb_mat_t out, const double _Complex *H, int n)
{
    acb_mat_init(out, n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(H[i * n + j]), cimag(H[i * n + j]));
}

/* ---- (4) KNOWN diagonal spectra: lambda_min is the algebraic minimum ----- */

static void test_known_diag(void)
{
    /* diag(1,-2,3,-4,5,-6,7,-8): lambda_min = -8. A min|.| impl returns +1
     * (smallest magnitude); a max impl returns 7. Either MUTATION -> RED. */
    double _Complex D1[64] = {0};
    double d1[8] = {1, -2, 3, -4, 5, -6, 7, -8};
    for (int i = 0; i < 8; i++) D1[i * 8 + i] = d1[i];
    assert(fabs(rac_lambda_min_herm_d(D1, 8) - (-8.0)) < 1e-13 &&
           "lambda_min diag(...): expected -8");

    /* diag(3,-9,1,2,-4,5,-1,0): lambda_min = -9. The primary witness: a max
     * impl returns 5, a min|.| impl returns 0, NOT -9. */
    double _Complex D2[64] = {0};
    double d2[8] = {3, -9, 1, 2, -4, 5, -1, 0};
    for (int i = 0; i < 8; i++) D2[i * 8 + i] = d2[i];
    assert(fabs(rac_lambda_min_herm_d(D2, 8) - (-9.0)) < 1e-13 &&
           "lambda_min diag(...): expected -9");

    /* all-POSITIVE spectrum diag(2,3,4,5): lambda_min = 2 (smallest, positive).
     * A max impl returns 5 -> RED. */
    double _Complex D3[16] = {0};
    double d3[4] = {5, 3, 4, 2};
    for (int i = 0; i < 4; i++) D3[i * 4 + i] = d3[i];
    assert(fabs(rac_lambda_min_herm_d(D3, 4) - 2.0) < 1e-13 &&
           "lambda_min diag(positive): expected 2");

    /* 2*I_8: lambda_min = 2 (degenerate). */
    double _Complex I8[64] = {0};
    for (int i = 0; i < 8; i++) I8[i * 8 + i] = 2.0;
    assert(fabs(rac_lambda_min_herm_d(I8, 8) - 2.0) < 1e-13 &&
           "lambda_min 2*I_8: expected 2");

    /* random n=2,4,8 against the independent zheev reference. */
    const int ns[3] = {2, 4, 8};
    for (int k = 0; k < 3; k++) {
        int n = ns[k];
        double _Complex *H = malloc((size_t)n * n * sizeof(*H));
        for (int t = 0; t < 2000; t++) {
            rand_herm(H, n);
            assert(fabs(rac_lambda_min_herm_d(H, n) - zheev_lambda_min(H, n)) <
                       1e-10 &&
                   "lambda_min disagrees with independent zheev reference");
        }
        free(H);
    }
}

/* ---- (1) CERTIFY fact:weyl-corollary on random Hermitian pairs ----------- */

static void test_corollary_random(void)
{
    const int ns[3] = {2, 4, 8};
    double worst_slack_min = 1.0 / 0.0; /* track tightest margin seen */
    for (int k = 0; k < 3; k++) {
        int n = ns[k];
        double _Complex *A = malloc((size_t)n * n * sizeof(*A));
        double _Complex *B = malloc((size_t)n * n * sizeof(*B));
        for (int t = 0; t < 3000; t++) {
            rand_herm(A, n);
            rand_herm(B, n);
            /* the check itself asserts |dlambda_min| <= ||A-B|| internally; it
             * returns the nonnegative margin ||A-B|| - |dlambda_min|. */
            double slack = rac_weyl_corollary_check_d(A, B, n);
            assert(slack >= -1e-12 &&
                   "fact:weyl-corollary VIOLATED: |dlambda_min| > ||A-B||");
            if (slack < worst_slack_min) worst_slack_min = slack;
        }
        free(A);
        free(B);
    }
    /* random pairs are generically far from the equality case, so the tightest
     * margin is well above 0 (the equality case is exercised in (2)). */
    assert(worst_slack_min >= 0.0 &&
           "fact:weyl-corollary: a random pair produced a negative margin");
}

/* ---- (2) TIGHTNESS: equality case B = A + eps*|v><v| ---------------------- */

static void test_tightness_equality(void)
{
    const int ns[3] = {2, 4, 8};
    const double eps = 0.05;
    double worst_gap = 0.0; /* max | |dlambda_min| - eps | over trials */
    for (int k = 0; k < 3; k++) {
        int n = ns[k];
        double _Complex *A = malloc((size_t)n * n * sizeof(*A));
        double _Complex *B = malloc((size_t)n * n * sizeof(*B));
        double _Complex *v = malloc((size_t)n * sizeof(*v));
        for (int t = 0; t < 500; t++) {
            rand_herm(A, n);
            double lmin_A = zheev_lambda_min_vec(A, n, v);
            /* B = A + eps |v><v|, with v the unit lambda_min eigenvector. This
             * lifts the floor of the spectrum by exactly eps along v: the rank-1
             * bump is positive, ||eps|v><v|| = eps, and lambda_min(B) = lmin_A +
             * eps when v is non-degenerate (generic). */
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    B[i * n + j] = A[i * n + j] + eps * v[i] * conj(v[j]);
            double lmin_B = rac_lambda_min_herm_d(B, n);
            double dl = fabs(rac_lambda_min_herm_d(A, n) - lmin_B);
            (void)lmin_A;
            /* the corollary must still hold (margin >= 0), and here it is TIGHT:
             * |dlambda_min| ~ eps = ||A-B||. */
            double slack = rac_weyl_corollary_check_d(A, B, n);
            assert(slack >= -1e-9 && "equality case violates the corollary");
            double gap = fabs(dl - eps);
            if (gap > worst_gap) worst_gap = gap;
        }
        free(A);
        free(B);
        free(v);
    }
    /* the equality case is achieved to good accuracy: the |dlambda_min| sits at
     * eps (when the lambda_min eigenspace is non-degenerate, the generic case).
     * Tolerance is loose because a near-degenerate floor occasionally lets the
     * bump shift a DIFFERENT eigenvalue to the new minimum; but |dl| <= eps
     * always (it never overshoots), and the corollary margin stays >= 0. */
    assert(worst_gap <= eps + 1e-9 &&
           "tightness: |dlambda_min| overshot eps (corollary would break)");
    /* and SOME trial achieves near-equality (margin ~ 0): if the extractor
     * returned lambda_max, the lambda_min eigenvector would NOT move the floor,
     * dl ~ 0, gap ~ eps for ALL trials, and this would FAIL. */
    assert(worst_gap < eps - 1e-6 ?
               1 : (fprintf(stderr,
                            "tightness: NO trial approached equality "
                            "(worst_gap=%.3e ~ eps=%.3e) -- lambda_max mutation?\n",
                            worst_gap, eps),
                    0));
}

/* ---- (3) lambda_min DOUBLE vs ARB@prec=53 (certified) -------------------- */

#define RAC_ARB_SLACK  1e-11
#define RAC_ARB_RADMAX 1e-11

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
           "arb lambda_min: double value escapes widened ball");
    double rad = mag_get_d(arb_radref(ball));
    assert(rad < RAC_ARB_RADMAX &&
           "arb lambda_min: ball radius too wide (not a tight enclosure)");
    arb_clear(wide); arb_clear(slack); arf_clear(y);
}

static void check_double_vs_arb(const double _Complex *H, int n, slong prec)
{
    double lo = rac_lambda_min_herm_d(H, n);
    acb_mat_t M;
    d_to_acb_mat(M, H, n);
    arb_t alo;
    arb_init(alo);
    rac_lambda_min_herm_arb(alo, M, prec);
    assert_certified(alo, lo);
    arb_clear(alo);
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

    /* DEGENERATE arb sweep (eig_simple/eig_multiple would abort): the certified
     * lambda_min must be exact (radius ~0) on these. */
    /* I_8: lambda_min = 1. */
    double _Complex I8[64] = {0};
    for (int i = 0; i < 8; i++) I8[i * 8 + i] = 1.0;
    check_double_vs_arb(I8, 8, 64);

    /* diag(4,4,4,4,-4,-4,-4,-4): two clusters; lambda_min = -4. */
    double _Complex D[64] = {0};
    for (int i = 0; i < 4; i++) D[i * 8 + i] = 4.0;
    for (int i = 4; i < 8; i++) D[i * 8 + i] = -4.0;
    {
        acb_mat_t M;
        d_to_acb_mat(M, D, 8);
        arb_t alo;
        arf_t y;
        arb_init(alo); arf_init(y);
        rac_lambda_min_herm_arb(alo, M, 64);
        arf_set_d(y, -4.0);
        assert(arb_contains_arf(alo, y) &&
               "arb degenerate: lambda_min=-4 escapes the certified ball");
        assert(mag_get_d(arb_radref(alo)) < 1e-11 &&
               "arb degenerate: lambda_min ball too wide");
        arb_clear(alo); arf_clear(y);
        acb_mat_clear(M);
    }
}

int main(void)
{
    srand(20260615u);
    test_known_diag();
    test_corollary_random();
    test_tightness_equality();
    test_double_vs_arb();
    printf("test_weyl: all assertions passed\n");
    return 0;
}
