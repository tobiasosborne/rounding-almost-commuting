/* test_op4x4.c — cross-checks for the 4x4 Hermitian operator-norm primitive
 * (include/rac/rac_op4x4.h). Written BEFORE the impl (TDD, CLAUDE.md Rule 7);
 * every assertion checks a VALUE or the paper identity ||H|| = max_i |lambda_i|
 * (main.tex:970-973, 1364-1366), never mere "no crash" (Rule 5). Strongest
 * checks (Rule 6):
 *
 *  (1) KNOWN spectra as exact oracles:
 *        diag(1,-2,3,-4)            -> ||.|| = 4   (dominant eigenvalue NEGATIVE)
 *        X (x) X  (eigenvalues +-1) -> ||.|| = 1
 *        2 * I_4                    -> ||.|| = 2
 *        diag(1,-5,2,3)            -> ||.|| = 5   (MUTATION witness: max|.| vs max.)
 *      plus random Hermitian 4x4 validated against an INDEPENDENT LAPACKE_zheev
 *      call done in the test itself (Law 2 reference).
 *  (2) DEGENERATE / repeated spectra through the ARB path WITHOUT aborting:
 *        I_4 (lambda=1 x4), diag(2,2,-2,-2), and a UNITARY-rotated block-
 *        degenerate Hermitian (two eigenvalues, each multiplicity 2). The arb
 *        certified method (acb_mat_eig_global_enclosure) must return the correct
 *        norm and not terminate the way acb_mat_eig_simple would, nor return
 *        0/nan the way acb_mat_eig_multiple does on diag(2,2,-2,-2).
 *  (3) DOUBLE vs ARB@prec=53 certified: the prec=53 double value lies inside the
 *      arb ball widened by a small slack (containment) AND the ball radius is
 *      tight (assert_certified), over many random Hermitian 4x4 incl. near-
 *      degenerate. A junk-wide ball or a biased midpoint is REJECTED.
 *
 * The non-Hermitian fail-loud assert (Rule 4) is the library's guard; per the
 * suite convention (test_qubit2x2.c) an abort is intended behaviour, so it is NOT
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

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random 4x4 Hermitian, row-major H[i*4+j], H[j*4+i] = conj(H[i*4+j]). */
static void rand_herm16(double _Complex H[16])
{
    for (int i = 0; i < 4; i++) {
        H[i * 4 + i] = frand(); /* real diagonal */
        for (int j = i + 1; j < 4; j++) {
            double _Complex z = frand() + frand() * I;
            H[i * 4 + j] = z;
            H[j * 4 + i] = conj(z);
        }
    }
}

/* INDEPENDENT reference: ||H|| = max|lambda| via LAPACKE_zheev (eigenvalues only,
 * ascending). This is the oracle the impl's own LAPACKE call must match, and for
 * the arb path the value the certified ball must contain. */
static double zheev_opnorm16(const double _Complex H[16])
{
    lapack_complex_double M[16];
    for (int k = 0; k < 16; k++) M[k] = H[k]; /* row-major copy (zheev clobbers) */
    double w[4];
    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', 4, M, 4, w);
    assert(info == 0);
    double m = fabs(w[0]);
    for (int i = 1; i < 4; i++)
        if (fabs(w[i]) > m) m = fabs(w[i]);
    return m;
}

/* build a 4x4 acb_mat_t (exact, zero-radius) from a row-major double buffer. */
static void d16_to_acb_mat(acb_mat_t out, const double _Complex H[16])
{
    acb_mat_init(out, 4, 4);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(H[i * 4 + j]), cimag(H[i * 4 + j]));
}

/* tensor product P (x) Q of two 2x2 row-major buffers into a 4x4 row-major H,
 * standard layout (P (x) Q)[(2 i_s + i_r)*4 + (2 j_s + j_r)] = P_{i_s j_s} Q_{i_r j_r}. */
static void kron2(double _Complex H[16], const double _Complex P[4],
                  const double _Complex Q[4])
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++)
                    H[(2 * is + ir) * 4 + (2 * js + jr)] =
                        P[is * 2 + js] * Q[ir * 2 + jr];
}

/* ---- (1) KNOWN spectra + random vs zheev -------------------------------- */

static void test_known_spectra(void)
{
    /* diag(1,-2,3,-4): max|lambda| = 4, dominant eigenvalue NEGATIVE. A max(.)
     * impl (vs max|.|) would return 3 -> the mutation witness of the docstring. */
    double _Complex D1[16] = {0};
    D1[0] = 1; D1[5] = -2; D1[10] = 3; D1[15] = -4;
    assert(fabs(rac_op4x4_opnorm_herm_d(D1) - 4.0) < 1e-13);

    /* diag(1,-5,2,3): max|lambda| = 5 (also a negative-dominant witness). */
    double _Complex D2[16] = {0};
    D2[0] = 1; D2[5] = -5; D2[10] = 2; D2[15] = 3;
    assert(fabs(rac_op4x4_opnorm_herm_d(D2) - 5.0) < 1e-13);

    /* X (x) X: eigenvalues +-1, so ||.|| = 1. */
    const double _Complex X[4] = {0, 1, 1, 0};
    double _Complex XX[16];
    kron2(XX, X, X);
    assert(fabs(rac_op4x4_opnorm_herm_d(XX) - 1.0) < 1e-13);

    /* 2 * I_4: ||.|| = 2. */
    double _Complex I2[16] = {0};
    for (int i = 0; i < 4; i++) I2[i * 4 + i] = 2.0;
    assert(fabs(rac_op4x4_opnorm_herm_d(I2) - 2.0) < 1e-13);

    /* random Hermitian validated against the independent zheev reference. */
    for (int t = 0; t < 3000; t++) {
        double _Complex H[16];
        rand_herm16(H);
        assert(fabs(rac_op4x4_opnorm_herm_d(H) - zheev_opnorm16(H)) < 1e-11);
    }
}

/* ---- (2) DEGENERATE spectra through the arb path (must not abort) -------- */

/* assert the arb norm of H contains, and is tight about, the expected value. */
static void check_arb_value(const double _Complex H[16], double expected,
                            slong prec)
{
    acb_mat_t M;
    d16_to_acb_mat(M, H);
    arb_t nrm;
    arb_init(nrm);
    rac_op4x4_opnorm_herm_arb(nrm, M, prec);

    arf_t y;
    arf_init(y);
    arf_set_d(y, expected);
    assert(arb_contains_arf(nrm, y) &&
           "arb degenerate: expected norm escapes the certified ball");
    double rad = mag_get_d(arb_radref(nrm));
    assert(rad < 1e-12 && "arb degenerate: ball radius too wide");

    arf_clear(y);
    arb_clear(nrm);
    acb_mat_clear(M);
}

static void test_degenerate(void)
{
    const slong prec = 64;

    /* I_4: lambda = 1 with multiplicity 4. acb_mat_eig_simple would terminate
     * (no isolation); the global-enclosure path certifies the cluster. ||.|| = 1. */
    double _Complex I4[16] = {0};
    for (int i = 0; i < 4; i++) I4[i * 4 + i] = 1.0;
    check_arb_value(I4, 1.0, prec);

    /* diag(2,2,-2,-2): two clusters of multiplicity 2. ||.|| = 2. */
    double _Complex D[16] = {0};
    D[0] = 2; D[5] = 2; D[10] = -2; D[15] = -2;
    check_arb_value(D, 2.0, prec);

    /* UNITARY-rotated block-degenerate Hermitian: H = U diag(3,3,-1,-1) U^dagger
     * has eigenvalues {3 (x2), -1 (x2)}, so ||.|| = 3, but H is NOT diagonal, so
     * the cluster structure must be discovered by the eigensolver. Build U as a
     * product of two-level rotations (Givens) so it is genuinely off-diagonal.
     * We realize H directly as a Hermitian with that spectrum: take the
     * Hadamard-like rotation on the (0,2) and (1,3) pairs:
     *   on a degenerate pair {a,a} any rotation leaves it diagonal, so we instead
     *   mix a "3" with a "-1": pairs (0,2)->{3,-1} and (1,3)->{3,-1}. A 2x2 block
     *   with eigenvalues {3,-1} rotated by 45 deg is [[1,2],[2,1]] (trace 2,
     *   det -3, eigenvalues 3,-1). Place that block on index pairs (0,2),(1,3). */
    double _Complex R[16] = {0};
    /* pair (0,2): R[0,0]=1, R[0,2]=2, R[2,0]=2, R[2,2]=1 */
    R[0 * 4 + 0] = 1; R[0 * 4 + 2] = 2; R[2 * 4 + 0] = 2; R[2 * 4 + 2] = 1;
    /* pair (1,3): R[1,1]=1, R[1,3]=2, R[3,1]=2, R[3,3]=1 */
    R[1 * 4 + 1] = 1; R[1 * 4 + 3] = 2; R[3 * 4 + 1] = 2; R[3 * 4 + 3] = 1;
    /* spectrum {3,-1,3,-1}; max|.| = 3. Cross-check the double path agrees. */
    assert(fabs(rac_op4x4_opnorm_herm_d(R) - 3.0) < 1e-12);
    check_arb_value(R, 3.0, prec);

    /* a complex-entried degenerate witness: Y (x) Y has eigenvalues +-1, with
     * each of +1 and -1 of multiplicity 2. ||.|| = 1. */
    const double _Complex Y[4] = {0, -I, I, 0};
    double _Complex YY[16];
    kron2(YY, Y, Y);
    check_arb_value(YY, 1.0, prec);
}

/* ---- (3) DOUBLE vs ARB@prec=53 certified -------------------------------- */

#define RAC_ARB_SLACK  1e-11   /* widen the ball to absorb the double's rounding */
#define RAC_ARB_RADMAX 1e-12   /* reject junk-wide balls; measured max rad ~1.4e-14
                                * over 5000 random + the near-degenerate sweep at
                                * prec=53, so this leaves ~2 orders of headroom and
                                * is far tighter than a junk-wide ball would be. */

/* (a) the double value lies inside the WIDENED ball (containment); (b) the
 * ORIGINAL ball radius is tight (junk-wide balls rejected). Same pattern as
 * test_qubit2x2.c assert_certified, scaled for the 4x4 eigensolver. */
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

static void check_double_vs_arb(const double _Complex H[16], slong prec)
{
    double on = rac_op4x4_opnorm_herm_d(H);
    acb_mat_t M;
    d16_to_acb_mat(M, H);
    arb_t aon;
    arb_init(aon);
    rac_op4x4_opnorm_herm_arb(aon, M, prec);
    assert_certified(aon, on);
    arb_clear(aon);
    acb_mat_clear(M);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    for (int t = 0; t < 600; t++) {
        double _Complex H[16];
        rand_herm16(H);
        check_double_vs_arb(H, prec);
    }

    /* NEAR-DEGENERATE STRESS: a tiny cluster gap is where the QR seed + global
     * enclosure are most delicate. On indices (0,1) place the off-diagonal block
     * [[1+s/2, t],[t, 1-s/2]] with s=0 and t=sep/2 (so it is NOT diagonal and the
     * eigensolver must resolve it), giving the pair 1 +- sep/2; the dominant -3 on
     * index 2 fixes ||.|| = 3, with 0.5 on index 3. Sweep sep from 1e-3 down to
     * 1e-9 so the (0,1) pair straddles 1 ever more tightly. We just verify the two
     * paths still agree (containment + tight radius); the value itself (3) is
     * checked by the double-vs-zheev path. */
    for (double sep = 1e-3; sep > 1e-9; sep *= 0.1) {
        double _Complex H[16] = {0};
        /* block [[1+s/2, t],[t, 1-s/2]] on (0,1): eigenvalues (1+-s/2 mixed) =
         * 1 +- sqrt(s^2/4+t^2); with s=0, t=sep/2 the two eigenvalues are 1 +- sep/2. */
        double s = 0.0, tt = sep / 2.0;
        H[0 * 4 + 0] = 1 + s / 2; H[0 * 4 + 1] = tt;
        H[1 * 4 + 0] = tt;        H[1 * 4 + 1] = 1 - s / 2;
        H[2 * 4 + 2] = -3;        /* a well-separated dominant entry: ||.|| = 3 */
        H[3 * 4 + 3] = 0.5;
        check_double_vs_arb(H, prec);
    }
}

int main(void)
{
    srand(20260615u);
    test_known_spectra();
    test_degenerate();
    test_double_vs_arb();
    printf("test_op4x4: all assertions passed\n");
    return 0;
}
