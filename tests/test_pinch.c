/* test_pinch.c — cross-checks for the PINCHING operator and the project's
 * headline EXACT-EQUALITY oracle thm:pinch (include/rac/rac_pinch.h). Written
 * BEFORE the impl (TDD, CLAUDE.md Rule 7); every assertion checks a VALUE or a
 * paper equality, never mere "no crash" (Rule 5). The strongest checks (Rule 6):
 *
 *  (1) EXACT EQUALITY (the thm:pinch oracle, main.tex:1229-1234):
 *      ||B - P_A(B)|| == ||[B,A]|| / Delta(A) to ~1e-12, on random gapped
 *      Hermitian A and random GENERAL (complex, non-Hermitian) B. This is an
 *      equality, not an inequality (paper/FINDINGS.md §A2).
 *  (2) COMMUTATION (main.tex:1229): ||[P_A(B), A]|| == 0 to ~1e-12.
 *  (3) IDEMPOTENCE (P_A(P_A(B)) = P_A(B)) and, in A's eigenbasis, P_A(B) is
 *      diagonal (the off-diagonal-killing form, main.tex:1276-1283).
 *  (4) DOUBLE vs ARB@prec=53: entrywise agreement ~1e-12, plus the arb exact
 *      equality with CERTIFIED containment + tight radius (mirrors
 *      test_qubit2x2.c's assert_certified pattern, FIX #3).
 *  (5) KNOWN CASE A=Z, B=X: P_Z(X) = 0, ||X-0|| = 1, ||[X,Z]||/Delta(Z) = 1.
 *
 * The degenerate guard (Delta(A)=0 must abort) is a fail-loud assert (Rule 4),
 * the library's guard; per the task it is NOT exercised as a failing ctest (an
 * abort is the intended behaviour). It is documented at test_degenerate_doc().
 *
 * Compiled WITHOUT -DNDEBUG so assert() is live.
 */
#include <assert.h>
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_pinch.h"
#include "rac/rac_qubit2x2.h"
#include "rac_test.h"        /* shared harness: RAC_CHECK*, rac_assert_certified (rac-a6m.3) */
#include "rac_adversarial.h" /* deterministic ill-conditioned pinch pivot (rac-a6m.1) */

/* ---- helpers ------------------------------------------------------------- */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random 2x2 Hermitian, row-major [A00,A01,A10,A11]. */
static void rand_herm(double _Complex A[4])
{
    double a = frand(), d = frand(), br = frand(), bi = frand();
    A[0] = a;            /* real diagonal */
    A[1] = br + bi * I;  /* A01 */
    A[2] = br - bi * I;  /* A10 = conj(A01) */
    A[3] = d;
}

/* a random GENERAL (non-Hermitian) 2x2 complex matrix. */
static void rand_general(double _Complex B[4])
{
    for (int k = 0; k < 4; k++) B[k] = frand() + frand() * I;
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

/* B - P_A(B) (row-major). */
static void sub4(double _Complex out[4], const double _Complex P[4],
                 const double _Complex Q[4])
{
    for (int k = 0; k < 4; k++) out[k] = P[k] - Q[k];
}

/* GENERIC small-gap Hermitian pivot (the anti-vacuity fixture, rac-bsi.5). Build
 *   A = s*I + (Delta/2) * ( cos th * Z + sin th * ( cos ph * X + sin ph * Y ) )
 * for a GIVEN gap Delta and random O(1) shift s and angles th, ph. The Bloch unit
 * vector n = (sin th cos ph, sin th sin ph, cos th) gives eigenvalues s +- Delta/2,
 * so the gap is EXACTLY Delta; for generic th, ph the off-diagonal A01 != 0 (rotated
 * eigenbasis). Both the shift s AND the rotation matter for anti-vacuity, via TWO
 * independent ~DBL_EPSILON/Delta error channels (rac_pinch.h operating-envelope):
 *   - the O(1) SHIFT s drives the RHS channel ||[B,A]||/Delta: forming [B,A]=BA-AB
 *     cancels the O(1) s-terms to an O(Delta) result with O(eps_mach) cancellation
 *     error, then /Delta amplifies it. Active even for a DIAGONAL A (where the pinch
 *     is exact) — a diagonal SHIFTED pivot already shows the full blow-up.
 *   - the ROTATION (A01 != 0) drives the LHS channel via the closed-form projector
 *     Pi = (lambda_max I - A)/Delta (src/rac_qubit2x2.c:75-80), whose O(Delta)
 *     off-diagonal numerator from an O(1)-scaled b carries O(eps_mach) error /Delta.
 * The residual collapses to the eps floor (VACUOUS) ONLY for an A that is BOTH
 * diagonal AND shift-free (all entries O(Delta)) — then neither channel fires. So
 * the load-bearing anti-vacuity element is the O(1) SHIFT s (not the rotation alone);
 * this fixture combines both so each channel is exercised. The mechanism contrast
 * (diag+shift blows up via RHS; rotated+noshift stays at floor) is locked by the
 * assertion in test_near_threshold_mechanism(). (main.tex:980-985.) */
static void rand_rotated_pivot(double _Complex A[4], double Delta)
{
    double s = frand();                    /* O(1) shift */
    double th = M_PI * (frand() + 1.0);    /* polar angle in (0, 2pi) */
    double ph = M_PI * (frand() + 1.0);    /* azimuth in (0, 2pi)     */
    double nz = cos(th);
    double nx = sin(th) * cos(ph);
    double ny = sin(th) * sin(ph);
    double h = Delta / 2.0;
    /* Pauli row-major: X=[0,1,1,0], Y=[0,-i,i,0], Z=[1,0,0,-1], I on diagonal. */
    A[0] = s + h * nz;                       /* a = s + (Delta/2) nz */
    A[1] = h * (nx - ny * I);                /* b = (Delta/2)(nx - i ny) */
    A[2] = h * (nx + ny * I);                /* conj(b) */
    A[3] = s - h * nz;                       /* d = s - (Delta/2) nz */
}

/* DIAGONAL small-gap pivot WITH an O(1) shift s: A = diag(s + Delta/2, s - Delta/2)
 * (A01 = 0, so the LHS pinch is EXACT). Used by test_near_threshold_mechanism to
 * prove the RHS commutator/Delta channel ALONE produces the ~eps/Delta blow-up. */
static void rand_diag_shift_pivot(double _Complex A[4], double Delta)
{
    double s = frand();                      /* O(1) shift (the load-bearing part) */
    double h = Delta / 2.0;
    A[0] = s + h; A[1] = 0; A[2] = 0; A[3] = s - h;
}

/* ROTATED small-gap pivot with ZERO shift (s = 0): A = (Delta/2) n.sigma, all
 * entries O(Delta). Used by test_near_threshold_mechanism to prove that the
 * rotation ALONE (no O(1) shift) does NOT blow up — the residual stays at the eps
 * floor. (This is the configuration a maintainer who set s=0 reasoning "rotation
 * is what matters" would silently produce; the test locks that it is vacuous.) */
static void rand_rot_noshift_pivot(double _Complex A[4], double Delta)
{
    double th = M_PI * (frand() + 1.0);
    double ph = M_PI * (frand() + 1.0);
    double h = Delta / 2.0;
    A[0] = h * cos(th);
    A[1] = h * (sin(th) * cos(ph) - sin(th) * sin(ph) * I);
    A[2] = h * (sin(th) * cos(ph) + sin(th) * sin(ph) * I);
    A[3] = -h * cos(th);
}

/* ---- test 1+2: the exact-equality oracle and commutation ----------------- */

/* For one gapped Hermitian A and one general B, assert the thm:pinch equalities:
 *   ||B - P_A(B)|| == ||[B,A]||/Delta(A)   and   ||[P_A(B), A]|| == 0.
 * ||B - P_A(B)|| uses the GENERAL singular-value op-norm (B - P_A(B) is not
 * Hermitian); ||[B,A]|| uses the commutator-norm path; both reuse rac_qubit2x2. */
static void check_exact_equality(const double _Complex A[4],
                                 const double _Complex B[4])
{
    double _Complex P[4], diff[4], C[4];
    rac_2x2_pinch_d(P, A, B);

    sub4(diff, B, P);
    double lhs = rac_2x2_opnorm_d(diff);                 /* ||B - P_A(B)|| */
    double rhs = rac_2x2_commutator_norm_d(B, A)         /* ||[B,A]|| / Delta(A) */
                 / rac_2x2_gap_d(A);
    assert(fabs(lhs - rhs) < 1e-12 &&
           "thm:pinch exact equality ||B-P_A(B)|| = ||[B,A]||/Delta(A) violated");

    /* [P_A(B), A] = 0 (main.tex:1229). */
    rac_2x2_commutator_d(C, P, A);
    const double _Complex ZERO[4] = {0, 0, 0, 0};
    assert(cnorm_diff4(C, ZERO) < 1e-12 && "thm:pinch [P_A(B),A] != 0");
}

static void test_exact_equality(void)
{
    int done = 0;
    while (done < 5000) {
        double _Complex A[4], B[4];
        rand_herm(A);
        if (rac_2x2_gap_d(A) < 1e-3) continue; /* gapped pivot (Delta(A) > 0) */
        rand_general(B);
        check_exact_equality(A, B);
        done++;
    }

    /* eps=0 reduction (cross-check, shard C): if [B,A] = 0 then B = P_A(B)
     * exactly (pinching a commuting matrix is the identity). Take B diagonal in
     * A = Z's basis (B commutes with Z), so P_Z(B) = B. */
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex Bcomm[4] = {2.0 + 0.0 * I, 0, 0, -3.0 + 0.0 * I};
    double _Complex P[4];
    rac_2x2_pinch_d(P, Z, Bcomm);
    assert(cnorm_diff4(P, Bcomm) < 1e-13 &&
           "eps=0: pinching a commuting B is the identity");
}

/* ---- test 3: idempotence and diagonality in A's eigenbasis --------------- */

static void test_idempotence_diagonal(void)
{
    int done = 0;
    while (done < 2000) {
        double _Complex A[4], B[4];
        rand_herm(A);
        if (rac_2x2_gap_d(A) < 1e-3) continue;
        rand_general(B);

        double _Complex P[4], PP[4];
        rac_2x2_pinch_d(P, A, B);
        rac_2x2_pinch_d(PP, A, P);
        assert(cnorm_diff4(PP, P) < 1e-12 && "P_A not idempotent");
        done++;
    }

    /* Diagonality in A's eigenbasis: with U the eigenbasis of A (columns =
     * eigenvectors), U^dagger P_A(B) U must be diagonal. We test the cleanest
     * instance, A diagonal (A = diag(-1,3)), where the eigenbasis is standard:
     * P_A(B) itself must be diagonal (off-diagonal entries vanish). */
    const double _Complex Adiag[4] = {-1, 0, 0, 3};
    double _Complex B[4], P[4];
    rand_general(B);
    rac_2x2_pinch_d(P, Adiag, B);
    assert(cabs(P[1]) < 1e-13 && cabs(P[2]) < 1e-13 &&
           "P_A(B) not diagonal in A's (standard) eigenbasis");
    /* and it equals diag(B11, B22) (the off-diagonal-killing map, L1276-1283). */
    assert(cabs(P[0] - B[0]) < 1e-13 && cabs(P[3] - B[3]) < 1e-13 &&
           "P_A(B) diagonal != diag(B11,B22)");
}

/* ---- test 5: the known case A = Z, B = X --------------------------------- */

static void test_known_case_Z_X(void)
{
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex X[4] = {0, 1, 1, 0};
    double _Complex P[4];
    rac_2x2_pinch_d(P, Z, X);

    /* X is purely off-diagonal in Z's basis, so P_Z(X) = 0 (L1276-1283). */
    const double _Complex ZERO[4] = {0, 0, 0, 0};
    assert(cnorm_diff4(P, ZERO) < 1e-14 && "P_Z(X) != 0");

    /* ||X - P_Z(X)|| = ||X|| = 1; ||[X,Z]||/Delta(Z) = 2/2 = 1 (hand comp:
     * [X,Z] = XZ - ZX = [[0,-1],[1,0]] - [[0,1],[-1,0]] = [[0,-2],[2,0]],
     * largest singular value 2; Delta(Z) = 2). */
    double _Complex diff[4];
    sub4(diff, X, P);
    assert(fabs(rac_2x2_opnorm_d(diff) - 1.0) < 1e-14 && "||X - P_Z(X)|| != 1");
    assert(fabs(rac_2x2_commutator_norm_d(X, Z) - 2.0) < 1e-14 &&
           "||[X,Z]|| != 2");
    assert(fabs(rac_2x2_gap_d(Z) - 2.0) < 1e-14 && "Delta(Z) != 2");
    assert(fabs(rac_2x2_commutator_norm_d(X, Z) / rac_2x2_gap_d(Z) - 1.0)
               < 1e-14 && "||[X,Z]||/Delta(Z) != 1");
}

/* ---- test 4: double vs arb@prec=53, certified ---------------------------- */

/* General singular-value op-norm of a 2x2 acb_mat M as a certified arb ball,
 * using ONLY the frozen rac_qubit2x2 arb API: ||M|| = sqrt(lambda_max(M^dag M)),
 * and M^dag M is Hermitian PSD so rac_2x2_opnorm_herm_arb (= max|lambda|) returns
 * lambda_max; sqrt of that is the largest singular value. */
static void acb_opnorm_general(arb_t nrm, const acb_mat_t M, slong prec)
{
    acb_mat_t Mh, G;       /* Mh = M^dagger, G = M^dagger M */
    acb_mat_init(Mh, 2, 2);
    acb_mat_init(G, 2, 2);
    acb_mat_conjugate_transpose(Mh, M);
    acb_mat_mul(G, Mh, M, prec);
    rac_2x2_opnorm_herm_arb(nrm, G, prec); /* lambda_max(M^dag M) (PSD) */
    arb_sqrt(nrm, nrm, prec);
    acb_mat_clear(Mh); acb_mat_clear(G);
}

/* Commutator [B,A] = BA - AB as an acb_mat. */
static void acb_commutator(acb_mat_t out, const acb_mat_t B, const acb_mat_t A,
                           slong prec)
{
    acb_mat_t BA, AB;
    acb_mat_init(BA, 2, 2); acb_mat_init(AB, 2, 2);
    acb_mat_mul(BA, B, A, prec);
    acb_mat_mul(AB, A, B, prec);
    acb_mat_sub(out, BA, AB, prec);
    acb_mat_clear(BA); acb_mat_clear(AB);
}

/* The comfortable-gap CERTIFIED containment (RAC_ARB_SLACK / RAC_ARB_RADMAX /
 * assert_certified) now lives in the shared harness (tests/rac_test.h, bead
 * rac-a6m.3); use RAC_CHECK_CERTIFIED below. The near-threshold path keeps its
 * OWN Delta-scaled assert_certified_nt (test 8) — that one does not go through
 * the fixed-RADMAX harness predicate. */

/* worst entrywise error between an acb_mat midpoint and a double row-major buf. */
static double acb_mat_vs_d_mid_err(const acb_mat_t M, const double _Complex D[4])
{
    double worst = 0.0;
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            double re = arf_get_d(arb_midref(acb_realref(acb_mat_entry(M, i, j))),
                                  ARF_RND_NEAR);
            double im = arf_get_d(arb_midref(acb_imagref(acb_mat_entry(M, i, j))),
                                  ARF_RND_NEAR);
            double e = cabs((re + im * I) - D[i * 2 + j]);
            if (e > worst) worst = e;
        }
    return worst;
}

static void check_double_vs_arb(const double _Complex A[4],
                                const double _Complex B[4], slong prec)
{
    /* double path */
    double _Complex Pd[4], diff[4];
    rac_2x2_pinch_d(Pd, A, B);
    sub4(diff, B, Pd);
    double lhs_d = rac_2x2_opnorm_d(diff);
    double rhs_d = rac_2x2_commutator_norm_d(B, A) / rac_2x2_gap_d(A);

    /* arb path */
    acb_mat_t Am, Bm, Pm, Dm, Cm;
    acb_mat_init(Pm, 2, 2); acb_mat_init(Dm, 2, 2); acb_mat_init(Cm, 2, 2);
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    rac_2x2_pinch_arb(Pm, Am, Bm, prec);

    /* (i) entrywise P_A(B) agreement double vs arb. */
    assert(acb_mat_vs_d_mid_err(Pm, Pd) < 1e-12 &&
           "double vs arb: P_A(B) entries disagree");

    /* (ii) the arb exact equality, CERTIFIED. Build the two sides as arb balls
     * and assert the double values lie in the (widened) balls with tight radii.
     *   lhs = ||B - P_A(B)||,  rhs = ||[B,A]|| / Delta(A). */
    acb_mat_sub(Dm, Bm, Pm, prec);          /* B - P_A(B) */
    acb_commutator(Cm, Bm, Am, prec);       /* [B,A]      */
    arb_t alhs, anum, agap, arhs;
    arb_init(alhs); arb_init(anum); arb_init(agap); arb_init(arhs);
    acb_opnorm_general(alhs, Dm, prec);     /* ||B - P_A(B)|| */
    acb_opnorm_general(anum, Cm, prec);     /* ||[B,A]||       */
    rac_2x2_gap_arb(agap, Am, prec);        /* Delta(A)        */
    arb_div(arhs, anum, agap, prec);        /* ||[B,A]||/Delta(A) */

    RAC_CHECK_CERTIFIED(alhs, lhs_d);
    RAC_CHECK_CERTIFIED(arhs, rhs_d);
    /* and the two CERTIFIED balls must overlap (the equality holds in arb). */
    assert(arb_overlaps(alhs, arhs) &&
           "arb: ||B-P_A(B)|| ball does not overlap ||[B,A]||/Delta(A) ball");

    arb_clear(alhs); arb_clear(anum); arb_clear(agap); arb_clear(arhs);
    acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Pm);
    acb_mat_clear(Dm); acb_mat_clear(Cm);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;

    /* known case A = Z, B = X. */
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex X[4] = {0, 1, 1, 0};
    check_double_vs_arb(Z, X, prec);

    int done = 0;
    while (done < 1000) {
        double _Complex A[4], B[4];
        rand_herm(A);
        if (rac_2x2_gap_d(A) < 1e-2) continue; /* keep a comfortable gap */
        rand_general(B);
        check_double_vs_arb(A, B, prec);
        done++;
    }
}

/* ---- test 7: near-threshold double residual growth (rac-bsi.5) ----------- */

/* The thm:pinch equality ||B-P_A(B)|| = ||[B,A]||/Delta(A) is EXACT in real
 * arithmetic, but the double path carries absolute error ~ DBL_EPSILON/Delta via
 * TWO channels (rac_pinch.h operating-envelope note): the LHS projector Pi =
 * (lambda_max I - A)/Delta when A is rotated (O(Delta) off-diagonal numerator
 * /Delta) AND the RHS commutator ||[B,A]||/Delta when A carries an O(1) shift (the
 * s-terms cancel to an O(Delta) result with O(eps_mach) error, /Delta). So the
 * residual
 *   R(Delta) = | ||B-P_A(B)|| - ||[B,A]||/Delta |
 * grows ~ DBL_EPSILON/Delta as the gap shrinks. This test certifies that growth
 * law on the GENERIC-pivot fixture (rotated AND shifted, so both channels active;
 * a diagonal-AND-shift-free pivot would stay at the ~DBL_EPSILON floor — see
 * test_near_threshold_mechanism for the channel-isolating contrast). It asserts
 * (a) R(Delta) < C * DBL_EPSILON/Delta with a calibrated C, and (b) the blow-up is
 * REAL: worst residual at gap 1e-6 exceeds that at gap 1e-3 by a large factor (the
 * ~1/Delta slope, not a flat floor). */

/* Calibrated from the observed max ratio R*Delta/DBL_EPSILON across the sweep.
 * For the fixed seed (20260615) the worst ratio is ~1.4; a 40-seed x 8000-trial
 * probe puts the cross-seed worst at ~1.76 (flat across gaps 1e-3..1e-7, i.e. the
 * eps/Delta law is clean). C = 8 leaves ~4.5x margin over that worst ratio (the
 * "~2-5x" band) while staying FAR below the vacuous bound: a flat DBL_EPSILON
 * floor would need C ~ 4.5e6 at Delta=1e-3 to pass, so this bound has real teeth.
 * The detection floor: the C*eps/Delta upper bound catches an additive
 * c*eps/Delta^2 conditioning bug for c >~ 1e-5; smaller super-linear coefficients
 * are caught instead by the arb ball-widening cross-check (test_near_threshold_arb).
 * NB the ~1.76 worst ratio (hence C=8) assumes IEEE double rounding WITHOUT FMA
 * contraction, which holds under the project's -std=c11 build (ISO C => GCC defaults
 * to -ffp-contract=off). A contracted build (-std=gnu11, -ffast-math, or explicit
 * -ffp-contract=fast) can inflate rare residuals (observed worst ratio up to ~3300
 * at gap 1e-4) and would require a larger C; keep -ffp-contract=off for this bound. */
#define RAC_NT_C 8.0

/* Worst thm:pinch residual over `trials` random B, for pivots of gap Delta built
 * by `make_pivot`. Parameterizing the fixture lets test_near_threshold_mechanism
 * reuse this with the channel-isolating builders (diag+shift, rotated+noshift). */
static double worst_residual_at_gap(double Delta, int trials,
                                    void (*make_pivot)(double _Complex[4], double))
{
    double worst = 0.0;
    for (int t = 0; t < trials; t++) {
        double _Complex A[4], B[4], P[4], diff[4];
        make_pivot(A, Delta);
        /* fixture sanity: the gap is EXACTLY Delta (anti-vacuity guarantee). */
        assert(fabs(rac_2x2_gap_d(A) - Delta) < 1e-13 * (Delta + 1.0) &&
               "near-threshold pivot gap != Delta");
        rand_general(B);
        rac_2x2_pinch_d(P, A, B);
        sub4(diff, B, P);
        double lhs = rac_2x2_opnorm_d(diff);
        double rhs = rac_2x2_commutator_norm_d(B, A) / rac_2x2_gap_d(A);
        double r = fabs(lhs - rhs);
        if (r > worst) worst = r;
    }
    return worst;
}

static void test_near_threshold_double(void)
{
    const double gaps[] = {1e-3, 1e-4, 1e-5, 1e-6};
    const int ng = (int)(sizeof gaps / sizeof gaps[0]);
    const int trials = 4000;
    double worst[4];

    for (int g = 0; g < ng; g++) {
        worst[g] = worst_residual_at_gap(gaps[g], trials, rand_rotated_pivot);
        double bound = RAC_NT_C * DBL_EPSILON / gaps[g];
        /* (a) residual stays under the Delta-scaled bound C*eps/Delta. */
        assert(worst[g] < bound &&
               "near-threshold: residual exceeds C*DBL_EPSILON/Delta");
        /* the model R ~ eps/Delta must not be vacuous: residual is well above the
         * flat DBL_EPSILON floor once the gap is small enough (Delta <= 1e-4). */
        if (gaps[g] <= 1e-4)
            assert(worst[g] > 4.0 * DBL_EPSILON &&
                   "near-threshold: residual collapsed to the eps floor (vacuous?)");
    }

    /* (b) STRUCTURAL anti-vacuity: the ~1/Delta blow-up is real. Going from gap
     * 1e-3 to 1e-6 (1000x smaller gap) the worst residual must grow by a large
     * factor (>= 100x); a flat ~eps_mach floor would give factor ~1. The two
     * assertions BRACKET the honest 1/Delta law: this factor>100 check guards the
     * LOWER side (a flat floor / under-blow / vacuity), while the C*eps/Delta bound
     * at (a) guards the UPPER side (over-blow, e.g. a 1/Delta^2 conditioning bug). */
    double factor = worst[3] / worst[0];   /* gap 1e-6 vs 1e-3 */
    assert(factor > 100.0 &&
           "near-threshold: residual did not grow ~1/Delta (blow-up absent)");

    printf("  near-threshold double: R(1e-3)=%.3e R(1e-4)=%.3e R(1e-5)=%.3e "
           "R(1e-6)=%.3e (1e-6/1e-3 factor %.1fx)\n",
           worst[0], worst[1], worst[2], worst[3], factor);
}

/* ---- test 7b: which feature drives the ~eps/Delta blow-up (rac-bsi.5) ------ */

/* Locks the CORRECTED mechanism (a Law-1 faithfulness guard, from the 2026-06-15
 * adversarial review of rac-bsi.5). The residual is conditioned ~DBL_EPSILON/Delta
 * by TWO independent channels; this test pins which fixture feature drives each, so
 * a future "simplification" cannot silently make the near-threshold test vacuous:
 *
 *  (1) DIAGONAL pivot WITH O(1) shift s (A01 = 0 so the LHS pinch is EXACT): shows
 *      the FULL ~eps/Delta blow-up, ENTIRELY via the RHS ||[B,A]||/Delta channel.
 *      This refutes "the blow-up is entirely on the LHS" and "a diagonal small-gap A
 *      pinches exactly [and so] hides it": a diagonal SHIFTED pivot is NOT vacuous.
 *  (2) ROTATED pivot with ZERO shift (all entries O(Delta)): stays at the eps FLOOR.
 *      This refutes "the rotation is what matters": rotation ALONE does not blow up.
 *      (A maintainer who set s=0 reasoning "rotation matters" gets THIS — vacuous.)
 *
 * So the load-bearing anti-vacuity element is the O(1) SHIFT s, not the rotation. */
static void test_near_threshold_mechanism(void)
{
    const double Dhi = 1e-3, Dlo = 1e-6;     /* 1000x gap range */
    const int trials = 4000;

    /* (1) diagonal-with-shift: RHS channel only, must show the full ~1/Delta law. */
    double dh = worst_residual_at_gap(Dhi, trials, rand_diag_shift_pivot);
    double dl = worst_residual_at_gap(Dlo, trials, rand_diag_shift_pivot);
    /* the blow-up is REAL via the RHS even though the pinch (LHS) is exact: */
    assert(dl > 4.0 * DBL_EPSILON &&
           "mechanism: diag+shift residual collapsed to eps floor (RHS channel dead)");
    assert(dl > 100.0 * dh &&
           "mechanism: diag+shift did not grow ~1/Delta (RHS channel absent)");
    /* and it obeys the SAME C*eps/Delta bound as the generic fixture. */
    assert(dl < RAC_NT_C * DBL_EPSILON / Dlo &&
           "mechanism: diag+shift residual exceeds C*DBL_EPSILON/Delta");

    /* (2) rotated-no-shift: BOTH channels off -> residual pinned at the eps floor,
     * NOT growing with 1/Delta. This is the vacuous configuration s=0 would yield. */
    double rh = worst_residual_at_gap(Dhi, trials, rand_rot_noshift_pivot);
    double rl = worst_residual_at_gap(Dlo, trials, rand_rot_noshift_pivot);
    assert(rl < 16.0 * DBL_EPSILON &&
           "mechanism: rotated+noshift residual left the eps floor (unexpected blow-up)");
    assert(rl < 4.0 * rh + 16.0 * DBL_EPSILON &&
           "mechanism: rotated+noshift residual grew with 1/Delta (should be flat)");
    /* the contrast: at the small gap, diag+shift is orders of magnitude above the
     * rotated-noshift floor (the shift, not the rotation, is load-bearing). */
    assert(dl > 1e3 * rl &&
           "mechanism: O(1) shift is not the dominant anti-vacuity feature");

    printf("  near-threshold mechanism: diag+shift R(1e-3)=%.3e R(1e-6)=%.3e "
           "(RHS blow-up); rot+noshift R(1e-3)=%.3e R(1e-6)=%.3e (eps floor)\n",
           dh, dl, rh, rl);
}

/* ---- test 8: near-threshold arb ball widening (rac-bsi.5) ----------------- */

/* The arb path does NOT silently lie under a small gap: instead of a wrong
 * value with a tight ball, it returns a CORRECT value in a WIDER ball, radius
 * ~ 2^{-prec}/Delta (the same 1/Delta conditioning, now honestly reported). This
 * test, at the same small gaps, asserts (i) the lhs and rhs balls still OVERLAP
 * (certified equality preserved), (ii) the double value lies in each widened ball,
 * (iii) the ball radius widens predictably, radius < C_arb * (2^{-prec}/Delta),
 * contrasting the comfortable-gap RADMAX=1e-10 of assert_certified. We use a
 * SEPARATE helper; assert_certified (RADMAX=1e-10) is left intact for the
 * comfortable-gap test_double_vs_arb. */

/* Calibrated C_arb: at prec=53, 2^{-53} ~ 1.11e-16; observed worst radius at
 * gap 1e-6 is ~few e-10, ratio radius*Delta/2^{-prec} ~ a few; C_arb = 64 gives
 * margin while staying far below the no-conditioning expectation. */
#define RAC_NT_CARB 64.0

/* near-threshold certified check: double value in widened ball, radius bounded by
 * C_arb * unit (unit = 2^{-prec}/Delta). Returns the ball radius (for reporting).
 * NB the effective containment tolerance is ~2*unit_bound (own ball radius, itself
 * < unit_bound, PLUS the added unit_bound slack); this is ~32x the actual double
 * error (~DBL_EPSILON/Delta), so a biased midpoint up to that distance is still
 * caught, but the bias-detection power is looser than the comfortable-gap
 * assert_certified (which adds a fixed 1e-12 slack independent of the radius). */
static double assert_certified_nt(const arb_t ball, double dval, double unit_bound)
{
    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set(wide, ball);
    /* widen by the same Delta-scaled slack the ball itself carries, so a biased
     * midpoint is caught but the honestly-wide ball is not over-tightened. */
    arb_set_d(slack, unit_bound);
    arb_add_error(wide, slack);
    arf_set_d(y, dval);
    assert(arb_contains_arf(wide, y) &&
           "near-threshold arb: double value escapes widened ball");
    double rad = mag_get_d(arb_radref(ball));
    assert(rad < unit_bound &&
           "near-threshold arb: ball radius exceeds C_arb*2^{-prec}/Delta");
    arb_clear(wide); arb_clear(slack); arf_clear(y);
    return rad;
}

static double check_near_threshold_arb(const double _Complex A[4],
                                       const double _Complex B[4], double Delta,
                                       slong prec)
{
    double _Complex Pd[4], diff[4];
    rac_2x2_pinch_d(Pd, A, B);
    sub4(diff, B, Pd);
    double lhs_d = rac_2x2_opnorm_d(diff);
    double rhs_d = rac_2x2_commutator_norm_d(B, A) / rac_2x2_gap_d(A);

    acb_mat_t Am, Bm, Pm, Dm, Cm;
    acb_mat_init(Pm, 2, 2); acb_mat_init(Dm, 2, 2); acb_mat_init(Cm, 2, 2);
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    rac_2x2_pinch_arb(Pm, Am, Bm, prec);

    acb_mat_sub(Dm, Bm, Pm, prec);
    acb_commutator(Cm, Bm, Am, prec);
    arb_t alhs, anum, agap, arhs;
    arb_init(alhs); arb_init(anum); arb_init(agap); arb_init(arhs);
    acb_opnorm_general(alhs, Dm, prec);
    acb_opnorm_general(anum, Cm, prec);
    rac_2x2_gap_arb(agap, Am, prec);
    arb_div(arhs, anum, agap, prec);

    /* the Delta-scaled radius budget: C_arb * 2^{-prec}/Delta. */
    double unit_bound = RAC_NT_CARB * exp2(-(double)prec) / Delta;

    /* (i) the two CERTIFIED balls still overlap (equality preserved near gap). */
    assert(arb_overlaps(alhs, arhs) &&
           "near-threshold arb: lhs/rhs balls do not overlap");
    /* (ii) double value contained, (iii) radius widens ~ 2^{-prec}/Delta. */
    double rl = assert_certified_nt(alhs, lhs_d, unit_bound);
    double rr = assert_certified_nt(arhs, rhs_d, unit_bound);

    arb_clear(alhs); arb_clear(anum); arb_clear(agap); arb_clear(arhs);
    acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Pm);
    acb_mat_clear(Dm); acb_mat_clear(Cm);
    return rl > rr ? rl : rr;
}

static void test_near_threshold_arb(void)
{
    const slong prec = 53;
    const double gaps[] = {1e-3, 1e-4, 1e-5, 1e-6};
    const int ng = (int)(sizeof gaps / sizeof gaps[0]);
    const int trials = 200;
    double worst[4];

    for (int g = 0; g < ng; g++) {
        worst[g] = 0.0;
        for (int t = 0; t < trials; t++) {
            double _Complex A[4], B[4];
            rand_rotated_pivot(A, gaps[g]);
            rand_general(B);
            double r = check_near_threshold_arb(A, B, gaps[g], prec);
            if (r > worst[g]) worst[g] = r;
        }
    }

    /* structural: the arb ball, like the double residual, widens ~1/Delta. The
     * comfortable-gap path holds radius < RADMAX=1e-10; near threshold it is
     * honestly larger, growing with shrinking gap. */
    assert(worst[3] > worst[0] * 50.0 &&
           "near-threshold arb: ball radius did not widen ~1/Delta");
    printf("  near-threshold arb: rad(1e-3)=%.3e rad(1e-4)=%.3e rad(1e-5)=%.3e "
           "rad(1e-6)=%.3e\n", worst[0], worst[1], worst[2], worst[3]);
}

/* ---- test 6: degenerate guard (documentation only; not a failing ctest) -- */

static void test_degenerate_doc(void)
{
    /* Pinching by A = c*I (Delta(A) = 0) is undefined (the eigenprojectors are
     * not unique, FINDINGS §C1) and MUST abort: rac_2x2_pinch_d requests Pi from
     * rac_2x2_herm_eig_d, which asserts Delta(A) > 0. We do NOT invoke it here
     * (that would abort the test process); we assert the precondition is
     * detectable so a caller can guard it. */
    const double _Complex Adeg[4] = {2, 0, 0, 2};
    assert(rac_2x2_gap_d(Adeg) == 0.0 &&
           "degenerate pivot must be detectable via Delta(A) == 0");
}

/* ---- corpus fixture: the DETERMINISTIC ill-conditioned pinch pivot ---------
 * rac_adv_small_gap (rac_adversarial.h, FINDINGS §C7) is the closed-form analogue
 * of this file's rand_rotated_pivot: a shifted + rotated pivot with EXACT gap g, so
 * both §C7 anti-vacuity channels fire. We assert the thm:pinch exact equality
 * (main.tex:1232) holds at the boundary g ~ sqrt(DBL_EPSILON) to the §C7 operating-
 * envelope tolerance ~DBL_EPSILON/g, on the deterministic instance (reproducible,
 * unlike the random sweep above). */
static void test_corpus_small_gap(void)
{
    const double _Complex B[4] = {0, 1, 1, 0}; /* X: a non-commuting probe */
    /* MILD g = 1.0: well-conditioned, equality to ~1e-12. */
    double _Complex A[4];
    rac_adv_small_gap(A, 1.0);
    assert(fabs(rac_2x2_gap_d(A) - 1.0) < 1e-14 && "corpus: Delta(A) = g (mild)");
    check_exact_equality(A, B);

    /* LETHAL g = sqrt(DBL_EPSILON) ~ 1.5e-8: 1/Delta ~ 6.7e7; the equality holds to
     * the §C7 envelope ~DBL_EPSILON/g ~ 1.5e-8, NOT 1e-12. */
    const double g = sqrt(DBL_EPSILON);
    rac_adv_small_gap(A, g);
    double _Complex P[4], diff[4];
    rac_2x2_pinch_d(P, A, B);
    sub4(diff, B, P);
    double lhs = rac_2x2_opnorm_d(diff);
    double rhs = rac_2x2_commutator_norm_d(B, A) / rac_2x2_gap_d(A);
    assert(fabs(lhs - rhs) < 100.0 * DBL_EPSILON / g &&
           "corpus §C7: pinch equality holds to ~DBL_EPSILON/g at the lethal gap");
}

int main(void)
{
    srand(20260615u);
    test_exact_equality();
    test_idempotence_diagonal();
    test_known_case_Z_X();
    test_double_vs_arb();
    test_near_threshold_double();
    test_near_threshold_mechanism();
    test_near_threshold_arb();
    test_degenerate_doc();
    test_corpus_small_gap();
    printf("test_pinch: all assertions passed\n");
    rac_test_report("test_pinch");
    return 0;
}
