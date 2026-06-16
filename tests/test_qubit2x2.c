/* test_qubit2x2.c — cross-checks for the 2x2 Hermitian spectral primitive
 * (include/rac/rac_qubit2x2.h). Written BEFORE the impl (TDD, CLAUDE.md Rule 7);
 * every assertion checks a VALUE or a paper equality, never mere "no crash"
 * (Rule 5). The strongest checks here (Rule 6) are:
 *
 *  (1) closed-form double vs LAPACKE_zheev on random Hermitian 2x2 — the
 *      double path validated against the reference eigensolver (Law 2);
 *  (2) double vs arb@prec=53 agreement (~1e-12) for gap, eigenvalues, op-norm —
 *      the primary cross-check between the two number paths;
 *  (3) KNOWN Paulis as exact oracles: Delta(X)=Delta(Y)=Delta(Z)=2, Delta(I)=0,
 *      ||X||=1, and [X,Y]=2iZ so ||[X,Y]||=2 (main.tex:1078-1081, 989-991);
 *  (4) the eigenprojector defining identities: Pi^2=Pi (projector,
 *      main.tex:978), Pi+Pi_perp=I, A = lmin*Pi + lmax*(I-Pi) (main.tex:980),
 *      and [Pi, A] = 0 (a spectral projector commutes with A).
 *
 * The fail-loud non-Hermitian / degenerate-projector asserts (Rule 4) are the
 * library's guards; per the task they are NOT exercised as a failing ctest (an
 * abort is the intended behaviour, not a test failure). The happy paths below
 * cover the degenerate-EIGENVALUE case (Pi_min == NULL) explicitly.
 *
 * Compiled WITHOUT -DNDEBUG so assert() is live.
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

#include "rac/rac_qubit2x2.h"
#include "rac_adversarial.h" /* saturated ||[A,B]|| = eps witness (rac-a6m.1) */

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random 2x2 Hermitian, row-major [A00,A01,A10,A11]. */
static void rand_herm(double _Complex A[4])
{
    double a = frand(), d = frand(), br = frand(), bi = frand();
    A[0] = a;                  /* real diagonal */
    A[1] = br + bi * I;        /* A01 */
    A[2] = br - bi * I;        /* A10 = conj(A01) */
    A[3] = d;
}

static double cnorm_diff4(const double _Complex P[4], const double _Complex Q[4])
{
    double m = 0.0;
    for (int k = 0; k < 4; k++) {
        double e = cabs(P[k] - Q[k]);
        if (e > m) m = e;
    }
    return m;
}

/* eigenvalues of a 2x2 Hermitian via LAPACKE_zheev (reference, ascending). */
static void zheev_eig(const double _Complex A[4], double *lmin, double *lmax)
{
    lapack_complex_double M[4] = {A[0], A[1], A[2], A[3]}; /* row-major */
    double w[2];
    /* 'N' = eigenvalues only, 'U' = upper triangle, row-major. */
    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', 2, M, 2, w);
    assert(info == 0);
    *lmin = w[0];
    *lmax = w[1];
}

/* largest singular value of a GENERAL 2x2 A via LAPACKE_zgesvd (reference).
 * This is the independent oracle for rac_2x2_opnorm_d on non-Hermitian inputs:
 * zgesvd does the full SVD of A itself (it never touches A^dagger A), so it is
 * an honest cross-check of the impl's conjugate-transpose Gram-matrix logic.
 * 'N','N' => no singular vectors; singular values descend, so s[0] is largest. */
static double zgesvd_max_sv(const double _Complex A[4])
{
    lapack_complex_double M[4] = {A[0], A[1], A[2], A[3]}; /* row-major */
    double s[2];
    double superb[1]; /* min(m,n)-1 = 1 entry of superdiagonal workspace */
    lapack_int info = LAPACKE_zgesvd(LAPACK_ROW_MAJOR, 'N', 'N', 2, 2, M, 2,
                                     s, NULL, 2, NULL, 2, superb);
    assert(info == 0);
    return s[0];
}

/* ---- tests --------------------------------------------------------------- */

static void test_paulis(void)
{
    const double _Complex I2[4] = {1, 0, 0, 1};
    const double _Complex X[4]  = {0, 1, 1, 0};
    const double _Complex Y[4]  = {0, -I, I, 0};
    const double _Complex Z[4]  = {1, 0, 0, -1};

    /* Delta(I)=0; Delta(X)=Delta(Y)=Delta(Z)=2 (main.tex:983-985). */
    assert(fabs(rac_2x2_gap_d(I2) - 0.0) < 1e-14);
    assert(fabs(rac_2x2_gap_d(X)  - 2.0) < 1e-14);
    assert(fabs(rac_2x2_gap_d(Y)  - 2.0) < 1e-14);
    assert(fabs(rac_2x2_gap_d(Z)  - 2.0) < 1e-14);

    /* op-norm (Hermitian) of each Pauli is 1; of 0 is 0. */
    assert(fabs(rac_2x2_opnorm_herm_d(X) - 1.0) < 1e-14);
    assert(fabs(rac_2x2_opnorm_herm_d(Y) - 1.0) < 1e-14);
    assert(fabs(rac_2x2_opnorm_herm_d(Z) - 1.0) < 1e-14);
    assert(fabs(rac_2x2_opnorm_herm_d(I2) - 1.0) < 1e-14);

    /* eigenvalues of X are -1, +1. */
    double lmin, lmax;
    rac_2x2_herm_eig_d(X, &lmin, &lmax, NULL);
    assert(fabs(lmin + 1.0) < 1e-14 && fabs(lmax - 1.0) < 1e-14);

    /* [X,Y] = 2iZ, so [X,Y] = [[2i,0],[0,-2i]] and ||[X,Y]|| = 2
     * (main.tex:989-991). */
    double _Complex C[4];
    rac_2x2_commutator_d(C, X, Y);
    const double _Complex twoiZ[4] = {2.0 * I, 0, 0, -2.0 * I};
    assert(cnorm_diff4(C, twoiZ) < 1e-14);
    assert(fabs(rac_2x2_commutator_norm_d(X, Y) - 2.0) < 1e-14);

    /* [X,X] = 0. */
    rac_2x2_commutator_d(C, X, X);
    const double _Complex ZERO[4] = {0, 0, 0, 0};
    assert(cnorm_diff4(C, ZERO) < 1e-14);
    assert(rac_2x2_commutator_norm_d(Z, I2) < 1e-14); /* anything with I */

    /* general op-norm: ||X|| = 1; for a non-Hermitian 2x2 [[0,2],[0,0]] the
     * singular values are {2,0}, so op-norm = 2. */
    assert(fabs(rac_2x2_opnorm_d(X) - 1.0) < 1e-13);
    const double _Complex J[4] = {0, 2, 0, 0};
    assert(fabs(rac_2x2_opnorm_d(J) - 2.0) < 1e-13);
}

/* FIX #1 — general op-norm on a genuinely COMPLEX non-Hermitian matrix. The
 * earlier op-norm coverage (test_paulis) used only real-entried inputs, so the
 * conjugation in H = A^dagger A was untested: dropping conj() leaves A^T A,
 * which has the SAME spectrum as A^dagger A for a real matrix, so a real-only
 * test cannot see the bug. With complex entries A^T A and A^dagger A differ, so
 * this catches a dropped conj(). */
static void test_opnorm_complex_nonhermitian(void)
{
    /* M = [[1+2i, 3-i],[0.5i, -2]], row-major. Largest singular value computed
     * independently to 30 digits (mpmath, M^dagger M closed form):
     *   sigma_max = 4.13735480534638874359259471042...
     * We assert against BOTH the hardcoded constant and the LAPACKE_zgesvd
     * reference (which never forms A^dagger A), so the conjugation is pinned
     * from two directions. */
    const double _Complex M[4] = {1.0 + 2.0 * I, 3.0 - 1.0 * I,
                                  0.5 * I, -2.0};
    const double sigma_max = 4.13735480534638874359259471042;

    double on = rac_2x2_opnorm_d(M);
    assert(fabs(on - sigma_max) < 1e-12);
    assert(fabs(on - zgesvd_max_sv(M)) < 1e-12);

    /* A second complex non-Hermitian witness whose A^T A != A^dagger A, to make
     * the conjugation requirement unambiguous. */
    const double _Complex N[4] = {2.0 + 1.0 * I, 0.0,
                                  1.0 - 3.0 * I, 0.5 * I};
    assert(fabs(rac_2x2_opnorm_d(N) - zgesvd_max_sv(N)) < 1e-12);
    /* commutator-norm path also routes through the general op-norm: build a
     * commutator with a complex spectrum and check vs zgesvd. */
    const double _Complex P[4] = {0.0, 1.0 + 1.0 * I, 1.0 - 1.0 * I, 0.0};
    const double _Complex Q[4] = {1.0, 2.0 * I, -2.0 * I, -1.0};
    double _Complex C[4];
    rac_2x2_commutator_d(C, P, Q);
    assert(fabs(rac_2x2_commutator_norm_d(P, Q) - zgesvd_max_sv(C)) < 1e-12);
}

static void test_projector(void)
{
    const double _Complex X[4] = {0, 1, 1, 0};
    double lmin, lmax;
    double _Complex Pi[4];
    rac_2x2_herm_eig_d(X, &lmin, &lmax, Pi);

    /* Pi is a projector: Pi^2 = Pi (main.tex:978). */
    double _Complex Pi2[4] = {
        Pi[0] * Pi[0] + Pi[1] * Pi[2],
        Pi[0] * Pi[1] + Pi[1] * Pi[3],
        Pi[2] * Pi[0] + Pi[3] * Pi[2],
        Pi[2] * Pi[1] + Pi[3] * Pi[3],
    };
    assert(cnorm_diff4(Pi2, Pi) < 1e-13);

    /* Reconstruct A = lmin*Pi + lmax*(I-Pi) (main.tex:980). */
    double _Complex recon[4];
    for (int k = 0; k < 4; k++) {
        double _Complex Iperp = (k == 0 || k == 3) ? 1.0 - Pi[k] : -Pi[k];
        recon[k] = lmin * Pi[k] + lmax * Iperp;
    }
    assert(cnorm_diff4(recon, X) < 1e-13);

    /* [Pi, X] = 0 (spectral projector commutes with the operator). */
    double _Complex C[4];
    rac_2x2_commutator_d(C, Pi, X);
    const double _Complex ZERO[4] = {0, 0, 0, 0};
    assert(cnorm_diff4(C, ZERO) < 1e-13);
}

/* magnitude (as a double) of the worst-case error between an acb_mat midpoint
 * and a double row-major buffer. */
static double acb_mat_vs_d_mid_err(const acb_mat_t M, const double _Complex D[4])
{
    double worst = 0.0;
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            double re = arf_get_d(arb_midref(acb_realref(acb_mat_entry(M, i, j))),
                                  ARF_RND_NEAR);
            double im = arf_get_d(arb_midref(acb_imagref(acb_mat_entry(M, i, j))),
                                  ARF_RND_NEAR);
            double e = cabs((re + im * I) - D[i * 2 + j]);
            if (e > worst) worst = e;
        }
    }
    return worst;
}

/* FIX #2 — arb eigenprojector coverage. rac_2x2_herm_eig_arb was only called
 * with Pi_min == NULL, so the certified projector branch (the part pinch will
 * depend on) was 0% covered. Here we drive it with a non-NULL Pi_min on gapped
 * Hermitians and assert: (a) the arb projector midpoints match the double
 * projector to ~1e-12; (b) the defining identities A*Pi = lmin*Pi and Pi^2 = Pi
 * hold via acb_mat ops (each entry's certified ball contains 0 of the residual).
 * Mutating the projector denominator (lmin-lmax sign) or numerator breaks both. */
static void check_arb_projector(const double _Complex A[4], slong prec)
{
    double lmin_d, lmax_d;
    double _Complex Pi_d[4];
    rac_2x2_herm_eig_d(A, &lmin_d, &lmax_d, Pi_d);

    acb_mat_t M, Pi;
    acb_mat_init(Pi, 2, 2);
    rac_2x2_d_to_acb_mat(M, A);
    arb_t alo, ahi;
    arb_init(alo); arb_init(ahi);
    rac_2x2_herm_eig_arb(alo, ahi, Pi, M, prec);

    /* (a) arb projector midpoints match the double projector. */
    assert(acb_mat_vs_d_mid_err(Pi, Pi_d) < 1e-12);

    /* (b1) defining identity A*Pi = lmin*Pi, certified: the residual
     * R = A*Pi - lmin*Pi must contain 0 in every entry's ball. */
    acb_mat_t APi, lPi, R;
    acb_mat_init(APi, 2, 2); acb_mat_init(lPi, 2, 2); acb_mat_init(R, 2, 2);
    acb_mat_mul(APi, M, Pi, prec);
    acb_t lminc;
    acb_init(lminc);
    arb_set(acb_realref(lminc), alo);
    acb_mat_scalar_mul_acb(lPi, Pi, lminc, prec);
    acb_mat_sub(R, APi, lPi, prec);
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            assert(acb_contains_zero(acb_mat_entry(R, i, j)) &&
                   "arb projector: A*Pi != lmin*Pi");

    /* (b2) idempotency Pi^2 = Pi, certified. */
    acb_mat_t Pi2;
    acb_mat_init(Pi2, 2, 2);
    acb_mat_mul(Pi2, Pi, Pi, prec);
    acb_mat_sub(R, Pi2, Pi, prec);
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            assert(acb_contains_zero(acb_mat_entry(R, i, j)) &&
                   "arb projector: Pi^2 != Pi");

    acb_clear(lminc);
    acb_mat_clear(APi); acb_mat_clear(lPi); acb_mat_clear(R); acb_mat_clear(Pi2);
    arb_clear(alo); arb_clear(ahi);
    acb_mat_clear(Pi); acb_mat_clear(M);
}

static void test_arb_projector(void)
{
    const slong prec = 53;

    /* diag(-1, 3): gap 4, exact eigenbasis = standard basis. */
    const double _Complex D[4] = {-1, 0, 0, 3};
    check_arb_projector(D, prec);

    /* X has eigenvalues -1, +1 (gap 2) and a nontrivial eigenbasis. */
    const double _Complex X[4] = {0, 1, 1, 0};
    check_arb_projector(X, prec);

    /* random GAPPED Hermitians (reject near-degenerate so the projector is
     * well-defined; the projector branch asserts Delta > 0). */
    int done = 0;
    while (done < 200) {
        double _Complex A[4];
        rand_herm(A);
        if (rac_2x2_gap_d(A) < 1e-3) continue; /* keep a real gap */
        check_arb_projector(A, prec);
        done++;
    }
}

static void test_double_vs_zheev(void)
{
    for (int t = 0; t < 5000; t++) {
        double _Complex A[4];
        rand_herm(A);
        double lmin, lmax, zl, zh;
        rac_2x2_herm_eig_d(A, &lmin, &lmax, NULL);
        zheev_eig(A, &zl, &zh);
        assert(fabs(lmin - zl) < 1e-12);
        assert(fabs(lmax - zh) < 1e-12);
        /* gap and Hermitian op-norm against the reference spectrum. */
        assert(fabs(rac_2x2_gap_d(A) - (zh - zl)) < 1e-12);
        double on = fmax(fabs(zl), fabs(zh));
        assert(fabs(rac_2x2_opnorm_herm_d(A) - on) < 1e-12);
    }
}

/* FIX #3 — CERTIFIED containment, not midpoint slack. The old check did
 * arb_sub(d, double_value, ball) then asserted |midpoint(d)| < 1e-12, which
 * THREW AWAY the ball radius: the arb certification was never verified (it would
 * pass even if the arb routine returned a bare zero-radius midpoint, and would
 * NOT fail if a routine returned an absurdly wide ball whose midpoint happened
 * to be right). We replace it with two complementary certified assertions:
 *
 *  (a) CONTAINMENT: the prec=53 double value lies inside the arb ball WIDENED by
 *      a small absolute slack. Strict arb_contains_d is too tight because the
 *      double path carries its own ~1e-16 rounding that the arb ball need not
 *      cover; widening the ball by +SLACK absorbs that. (a) FAILS if the arb
 *      midpoint is biased (e.g. a 1e-6 midpoint bias escapes the widened ball).
 *
 *  (b) TIGHTNESS: the ball radius is below RAD_MAX, so a degenerate /
 *      absurdly-wide ball is REJECTED. (b) FAILS if a routine widens a ball to,
 *      say, 1e-3. A zero-radius midpoint is *tight*, so it passes (b); its
 *      correctness is then the job of (a).
 */
#define RAC_ARB_SLACK  1e-12   /* widen the ball to absorb double's own rounding */
#define RAC_ARB_RADMAX 1e-10   /* reject junk-wide balls */

static void assert_certified(const arb_t ball, double dval)
{
    /* (a) double value inside the WIDENED ball. (FLINT has no arb_contains_d;
     * convert dval to an exact arf and use arb_contains_arf.) */
    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set(wide, ball);
    arb_set_d(slack, RAC_ARB_SLACK);
    arb_add_error(wide, slack);          /* inflate radius by +SLACK */
    arf_set_d(y, dval);
    assert(arb_contains_arf(wide, y) &&
           "arb certification: double value escapes widened ball");

    /* (b) the ORIGINAL ball radius is tight (junk-wide balls rejected). */
    double rad = mag_get_d(arb_radref(ball));
    assert(rad < RAC_ARB_RADMAX &&
           "arb certification: ball radius too wide (not a tight enclosure)");

    arb_clear(wide); arb_clear(slack); arf_clear(y);
}

/* drive eig/gap/opnorm of one Hermitian A through both paths and certify. */
static void check_double_vs_arb(const double _Complex A[4], slong prec)
{
    double lmin, lmax;
    rac_2x2_herm_eig_d(A, &lmin, &lmax, NULL);
    double gap = rac_2x2_gap_d(A);
    double on  = rac_2x2_opnorm_herm_d(A);

    acb_mat_t M;
    rac_2x2_d_to_acb_mat(M, A);
    arb_t alo, ahi, agap, aon;
    arb_init(alo); arb_init(ahi); arb_init(agap); arb_init(aon);
    rac_2x2_herm_eig_arb(alo, ahi, NULL, M, prec);
    rac_2x2_gap_arb(agap, M, prec);
    rac_2x2_opnorm_herm_arb(aon, M, prec);

    assert_certified(alo, lmin);
    assert_certified(ahi, lmax);
    assert_certified(agap, gap);
    assert_certified(aon, on);

    arb_clear(alo); arb_clear(ahi); arb_clear(agap); arb_clear(aon);
    acb_mat_clear(M);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    for (int t = 0; t < 2000; t++) {
        double _Complex A[4];
        rand_herm(A);
        check_double_vs_arb(A, prec);
    }

    /* FIX #4 — NEAR-DEGENERATE STRESS. Delta ~ eta is the load-bearing
     * finite-precision region (CLAUDE.md "gapped/degenerate decision"): the
     * closed-form r = sqrt((a-d)^2 + 4|b|^2) is most delicate when a-d and b are
     * both tiny. Certify that double and arb still agree there. */

    /* tiny gap from the diagonal alone: a - d = 1e-6, b = 0. */
    const double _Complex G1[4] = {0.5e-6, 0, 0, -0.5e-6};
    check_double_vs_arb(G1, prec);

    /* tiny gap from a tiny off-diagonal: a = d, b = 1e-6. */
    const double _Complex G2[4] = {1.0, 1e-6, 1e-6, 1.0};
    check_double_vs_arb(G2, prec);

    /* tiny gap from both contributions of comparable size (the actual
     * Delta ~ eta crossover shape), plus a complex off-diagonal. */
    const double _Complex G3[4] = {1.0 + 0.5e-6, 0.4e-6 - 0.3e-6 * I,
                                   0.4e-6 + 0.3e-6 * I, 1.0 - 0.5e-6};
    check_double_vs_arb(G3, prec);

    /* a sweep of shrinking gaps to walk down toward the threshold. */
    for (double g = 1e-3; g > 1e-10; g *= 0.1) {
        const double _Complex Gd[4] = {0.5 * g, 0, 0, -0.5 * g};
        const double _Complex Gb[4] = {2.0, 0.5 * g, 0.5 * g, 2.0};
        check_double_vs_arb(Gd, prec);
        check_double_vs_arb(Gb, prec);
    }
}

static void test_degenerate_eigvals(void)
{
    /* A = 3 I is degenerate: lmin = lmax = 3, gap = 0. Eigenvalues are fine
     * without a projector (def:snapping uses only lambda_max, no eigenvector). */
    const double _Complex A[4] = {3, 0, 0, 3};
    double lmin, lmax;
    rac_2x2_herm_eig_d(A, &lmin, &lmax, NULL);
    assert(fabs(lmin - 3.0) < 1e-14 && fabs(lmax - 3.0) < 1e-14);
    assert(fabs(rac_2x2_gap_d(A) - 0.0) < 1e-14);
    assert(fabs(rac_2x2_opnorm_herm_d(A) - 3.0) < 1e-14);

    /* arb path agrees on the degenerate case (acb_mat_eig_simple would ABORT
     * here; the closed form does not). */
    acb_mat_t M;
    rac_2x2_d_to_acb_mat(M, A);
    arb_t agap;
    arb_init(agap);
    rac_2x2_gap_arb(agap, M, 53);
    assert(arb_contains_zero(agap));
    arb_clear(agap);
    acb_mat_clear(M);
}

/* §C8 REGRESSION (rac-iu1.13). The closed-form gap r = sqrt((a-d)^2 + 4|b|^2)
 * (herm_sr_arb in src/rac_qubit2x2_arb.c) is a sqrt of a mathematically-nonneg
 * radicand. The fix replaces arb_sqrt with arb_sqrtpos. The §C8 NaN only fires
 * when the radicand's certified BALL straddles 0 with a NEGATIVE lower bound;
 * arb_sqrt then returns nan +/- inf (strict real-sqrt semantics), poisoning
 * rac_2x2_gap_arb / rac_2x2_opnorm_herm_arb and every arb consumer.
 *
 * SKEPTICISM (Rule 2 / Rule 3 — no test tuned to a false trigger): a matrix
 * built via rac_2x2_d_to_acb_mat has EXACT (zero-radius) entries, so for c*I its
 * radicand is the EXACT zero ball [0 +/- 0] whose lower bound is 0, NOT below 0 —
 * arb_sqrt handles it fine (verified: c*I gap stays [0 +/- 0] even with arb_sqrt).
 * Such a test would NOT discriminate the mutation. The genuine §C8 condition,
 * the one that bit lem:transitivity, needs a degenerate Hermitian whose entries
 * arrive as INEXACT balls STRADDLING the degenerate point (a ~= d and b ~= 0 with
 * residual radii exceeding the tiny midpoints) — exactly what an upstream arb
 * computation (a pinched residual P_B(A) - lambda I, a commutator) produces. Here
 * (a-d)^2 + 4|b|^2 has midpoint ~1e-36 but radius ~1e-30, so its lower bound is
 * negative. We therefore build the acb_mat_t DIRECTLY with straddling entries.
 *
 * Asserts a VALUE (Rule 5): the ball is FINITE (the fix) AND tightly encloses the
 * true gap/op-norm. MUTATION-PROVEN: with arb_sqrt these inputs give gap and
 * op-norm = nan +/- inf (finite == 0); with arb_sqrtpos they are finite and
 * enclose the truth. */

/* build a near-degenerate Hermitian acb_mat_t with INEXACT straddling entries:
 *   A = [[diag + e, off + e'],[conj, diag + e'']],  e,e',e'' ~ +/- 2^err_exp.
 * diag is the (shared) diagonal value, off the (tiny) off-diagonal midpoint.
 * The error balls make (a-d) and b straddle 0, so (a-d)^2 + 4|b|^2 has a NEGATIVE
 * lower bound — the §C8 NaN trigger. */
static void build_straddle_herm(acb_mat_t M, double diag, double off,
                                slong err_exp)
{
    acb_mat_init(M, 2, 2);
    arb_ptr a = acb_realref(acb_mat_entry(M, 0, 0));
    arb_ptr d = acb_realref(acb_mat_entry(M, 1, 1));
    arb_ptr br = acb_realref(acb_mat_entry(M, 0, 1));
    arb_ptr cr = acb_realref(acb_mat_entry(M, 1, 0));
    arb_set_d(a, diag);  arb_add_error_2exp_si(a, err_exp);
    arb_set_d(d, diag);  arb_add_error_2exp_si(d, err_exp);
    arb_set_d(br, off);  arb_add_error_2exp_si(br, err_exp);
    arb_set(cr, br); /* conj of a real off-diagonal */
}

static void check_straddle_arb(const acb_mat_t M, double true_gap_ub,
                               double true_opnorm, slong prec)
{
    arb_t agap, aon;
    arb_init(agap); arb_init(aon);
    rac_2x2_gap_arb(agap, M, prec);
    rac_2x2_opnorm_herm_arb(aon, M, prec);

    /* (1) the §C8 fix: FINITE certified balls, NOT nan +/- inf. With arb_sqrt
     * these are nan +/- inf (finite == 0) — this is what the mutation flips. */
    assert(arb_is_finite(agap) &&
           "§C8: degenerate gap ball is nan/inf (arb_sqrt not arb_sqrtpos?)");
    assert(arb_is_finite(aon) &&
           "§C8: degenerate op-norm ball is nan/inf (arb_sqrt not arb_sqrtpos?)");

    /* (2) VALUE checks (Rule 5). The true gap is ~0 (degenerate): the certified
     * ball must contain 0 (sqrtpos returns [0, sqrt(ubound)] on a straddler) and
     * its UPPER bound must not exceed the analytic gap upper bound. The op-norm
     * (~|diag|, far from 0) must tightly enclose its true value. */
    assert(arb_contains_zero(agap) &&
           "§C8: degenerate gap ball must contain 0 (gap ~ 0)");
    arb_t ub;
    arf_t lo, hi;
    arb_init(ub); arf_init(lo); arf_init(hi);
    arb_get_interval_arf(lo, hi, agap, prec);
    assert(arf_cmp_d(hi, true_gap_ub) <= 0 &&
           "§C8: degenerate gap upper bound exceeds analytic bound");

    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set_d(slack, 1e-12);
    arb_set(wide, aon);
    arb_add_error(wide, slack);
    arf_set_d(y, true_opnorm);
    assert(arb_contains_arf(wide, y) &&
           "§C8: degenerate op-norm ball does not enclose the true op-norm");

    arb_clear(ub); arf_clear(lo); arf_clear(hi);
    arb_clear(wide); arb_clear(slack); arf_clear(y);
    arb_clear(agap); arb_clear(aon);
}

static void test_degenerate_arb_finite(void)
{
    const slong prec = 53;

    /* (A) the genuine §C8 trigger — INEXACT straddling entries (the case that
     * actually returns nan with arb_sqrt; mutation-discriminating). diag = 2.5,
     * off ~ 1e-18, error balls ~ 2^-50 ~ 8.9e-16. Radicand midpoint ~1e-36,
     * radius ~1e-30 => negative lower bound. true gap ~ 2*(off+err) <~ 1e-14;
     * op-norm ~ 2.5. */
    acb_mat_t M;
    build_straddle_herm(M, 2.5, 1e-18, -50);
    check_straddle_arb(M, 1e-13, 2.5, prec);
    acb_mat_clear(M);

    /* (B) off-diagonal exactly 0 midpoint, diagonal equal-but-inexact: a-d
     * straddles 0 from the diagonal alone. diag = 3.0, off = 0, err 2^-50. */
    build_straddle_herm(M, 3.0, 0.0, -50);
    check_straddle_arb(M, 1e-13, 3.0, prec);
    acb_mat_clear(M);

    /* (C) even wider error ball (2^-40 ~ 9e-13) to push the radicand's lower
     * bound further negative; the fix must still return a finite, 0-containing
     * gap and a finite op-norm enclosing |diag| = 1.0. */
    build_straddle_herm(M, 1.0, 1e-15, -40);
    check_straddle_arb(M, 1e-10, 1.0, prec);
    acb_mat_clear(M);

    /* (D) EXACT c*I via the public d->acb bridge: radicand is the exact zero
     * ball, so this path does NOT itself trigger the nan (documented above), but
     * it is the canonical degenerate input and must give gap [0+/-0], op-norm
     * |c|. Asserted as a finite VALUE for completeness. */
    const double _Complex cI[4] = {2.5, 0, 0, 2.5};
    acb_mat_t E;
    rac_2x2_d_to_acb_mat(E, cI);
    arb_t agap, aon;
    arb_init(agap); arb_init(aon);
    rac_2x2_gap_arb(agap, E, prec);
    rac_2x2_opnorm_herm_arb(aon, E, prec);
    assert(arb_is_finite(agap) && arb_contains_zero(agap) &&
           "§C8: exact c*I gap must be a finite ball containing 0");
    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set(wide, aon); arb_set_d(slack, 1e-12); arb_add_error(wide, slack);
    arf_set_d(y, 2.5);
    assert(arb_is_finite(aon) && arb_contains_arf(wide, y) &&
           "§C8: exact c*I op-norm must be a finite ball enclosing |c|");
    arb_clear(wide); arb_clear(slack); arf_clear(y);
    arb_clear(agap); arb_clear(aon);
    acb_mat_clear(E);
}

/* ---- corpus fixture: the SATURATED commutator norm ||[A,B]|| = eps ----------
 * rac_adv_maxcomm (rac_adversarial.h, main.tex:993) gives a 2x2 Hermitian pair with
 * ||[A,B]|| = eps EXACTLY, the tightest input for any eps-almost-commuting
 * hypothesis. We cross-check the commutator-norm primitive against this closed-form
 * value at two budgets and the eps=0 exact-commuting reduction. */
static void test_corpus_maxcomm(void)
{
    double _Complex A[4], B[4];
    rac_adv_maxcomm(A, B, 0.5);
    assert(fabs(rac_2x2_commutator_norm_d(A, B) - 0.5) < 1e-13 &&
           "corpus: ||[A,B]|| = eps = 0.5 (saturated)");
    rac_adv_maxcomm(A, B, 2.0);
    assert(fabs(rac_2x2_commutator_norm_d(A, B) - 2.0) < 1e-13 &&
           "corpus: ||[A,B]|| = eps = 2.0 (maximal qubit commutator)");
    rac_adv_maxcomm(A, B, 0.0);
    assert(rac_2x2_commutator_norm_d(A, B) < 1e-15 &&
           "corpus: eps=0 -> [A,B] = 0 (exact-commuting oracle)");
}

int main(void)
{
    srand(20260615u);
    test_paulis();
    test_opnorm_complex_nonhermitian();
    test_projector();
    test_arb_projector();
    test_double_vs_zheev();
    test_double_vs_arb();
    test_degenerate_eigvals();
    test_degenerate_arb_finite();
    test_corpus_maxcomm();
    printf("test_qubit2x2: all assertions passed\n");
    return 0;
}
