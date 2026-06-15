/* test_commutator_tri.c — cross-checks for the commutator triangle /
 * sub-multiplicativity bound (include/rac/rac_commutator_tri.h), realizing
 * lem:transitivity-of-almost-commutatitivty (main.tex:999-1004):
 *     || [A,C] || <= 2 . ||A-B|| . ||C|| + || [B,C] ||,   A,B,C arbitrary.
 *
 * Written BEFORE the impl (TDD, CLAUDE.md Rule 7). Every assertion checks a VALUE
 * or the paper (in)equality, never mere "no crash" (Rule 5). The strongest checks
 * (Rule 6):
 *
 *  (1) CERTIFY the inequality ||[A,C]|| <= bound on many random general-complex
 *      2x2 triples AND on adversarial near-boundary triples (B = A + small noise,
 *      where the bound's slack 2||A-B|| ||C|| is tiny so the inequality is least
 *      forgiving). The empirical constant must never need to exceed the paper's 2.
 *
 *  (2) TIGHT case B = A: the slack term 2.||A-B||.||C|| = 0 exactly, so
 *      bound = 0 + ||[A,C]|| = ||[A,C]||. Asserted as an EQUALITY to ~1e-13
 *      (this pins that the bound is not loosened: a stray additive/multiplicative
 *      fudge would break the B=A equality).
 *
 *  (3) CONSTANT-2 SHARPNESS (non-vacuity of the 2). Witness A = X, B = 0, C = Y:
 *      bound = 2.||X-0||.||Y|| + ||[0,Y]|| = 2.1.1 + 0 = 2, and
 *      ||[X,Y]|| = ||2iZ|| = 2, so LHS/bound = 1 EXACTLY — the bound is achieved
 *      with the factor 2 genuinely active. This proves the 2 cannot be lowered
 *      (replacing 2 by anything < 2 makes bound < ||[A,C]|| here -> the mutation).
 *
 *  (4) DOUBLE vs ARB@prec=53, CERTIFIED. (a) the double bound lies inside the
 *      WIDENED arb bound ball with a TIGHT radius (mirrors test_pinch.c /
 *      test_qubit2x2.c FIX #3: widened containment AND radius < ~1e-10, never a
 *      junk-wide ball); (b) the SLACK bound - ||[A,C]|| is certified >= 0 as an
 *      arb ball whose lower bound is provably non-negative (arb_is_nonnegative) —
 *      the certified form of the paper inequality.
 *
 * MUTATION (Rule 7, reported in the structured output): replacing the constant 2
 * by 1.5 in rac_commutator_tri.c makes the X,0,Y witness give bound = 1.5 < 2 =
 * ||[X,Y]||, so tests (1)/(3) go RED; restoring -> GREEN.
 *
 * Compiled WITHOUT -DNDEBUG so assert() is live.
 */
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_commutator_tri.h"
#include "rac/rac_qubit2x2.h"

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random GENERAL (not necessarily Hermitian) 2x2 complex matrix, row-major. */
static void rand_general(double _Complex M[4])
{
    for (int k = 0; k < 4; k++) M[k] = frand() + frand() * I;
}

/* ||[A,C]|| via the frozen primitive (general singular-value op-norm). */
static double lhs_d(const double _Complex A[4], const double _Complex C[4])
{
    return rac_2x2_commutator_norm_d(A, C);
}

/* ---- test 1 + 2 + 3: double-path inequality, tight case, sharpness ------- */

static void test_inequality_random_and_adversarial(void)
{
    int n = 0;
    while (n < 20000) {
        double _Complex A[4], B[4], C[4];
        rand_general(A);
        rand_general(C);
        if (n % 2 == 0) {
            /* generic: B independent of A. */
            rand_general(B);
        } else {
            /* ADVERSARIAL near-boundary: B = A + small noise so the slack
             * 2.||A-B||.||C|| is tiny and the inequality is least forgiving. */
            double scale = pow(10.0, -1.0 - 6.0 * ((double)rand() / RAND_MAX));
            for (int k = 0; k < 4; k++)
                B[k] = A[k] + scale * (frand() + frand() * I);
        }
        double L = lhs_d(A, C);
        double bound = rac_commutator_tri_bound_d(A, B, C);
        /* the paper inequality, with a relative slack absorbing op-norm rounding
         * (each op-norm is a 2x2 singular value ~ a few ulp). */
        double tol = 1e-12 * (1.0 + bound);
        assert(L <= bound + tol &&
               "lem:transitivity-of-almost-commutatitivty: ||[A,C]|| > bound");
        n++;
    }
}

static void test_tight_B_equals_A(void)
{
    /* B = A => 2.||A-B||.||C|| = 0, so bound = ||[A,C]|| EXACTLY. Asserted as an
     * equality to ~1e-13 on random triples. */
    for (int t = 0; t < 5000; t++) {
        double _Complex A[4], C[4];
        rand_general(A);
        rand_general(C);
        double bound = rac_commutator_tri_bound_d(A, A, C); /* B = A */
        double L = lhs_d(A, C);                             /* ||[A,C]|| */
        assert(fabs(bound - L) < 1e-13 &&
               "B=A tight case: bound != ||[A,C]|| (slack term not exactly 0)");
    }
}

static void test_constant_two_sharpness(void)
{
    /* A = X, B = 0, C = Y. ||X||=||Y||=1, [X,Y] = 2iZ so ||[X,Y]||=2, [0,Y]=0.
     * bound = 2.||X-0||.||Y|| + ||[0,Y]|| = 2.1.1 + 0 = 2 = ||[X,Y]||.
     * LHS/bound = 1 EXACTLY: the factor 2 is genuinely active and cannot be
     * lowered (the mutation 2 -> 1.5 makes bound = 1.5 < 2 here). */
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex ZERO[4] = {0, 0, 0, 0};
    const double _Complex Y[4] = {0, -I, I, 0};

    double bound = rac_commutator_tri_bound_d(X, ZERO, Y);
    double L = lhs_d(X, Y);
    assert(fabs(bound - 2.0) < 1e-13 && "X,0,Y witness: bound != 2");
    assert(fabs(L - 2.0) < 1e-13 && "X,0,Y witness: ||[X,Y]|| != 2");
    /* the bound is ACHIEVED: ratio LHS/bound = 1 (the 2 is tight). */
    assert(fabs(L / bound - 1.0) < 1e-13 &&
           "X,0,Y witness: bound not tight (constant 2 not sharp)");
    /* and the inequality holds with no slack to spare. */
    assert(L <= bound + 1e-13 && "X,0,Y witness: ||[A,C]|| > bound");

    /* a second sharpness witness from a scaled pair: A = 3X, B = 0, C = 2Y.
     * bound = 2.||3X||.||2Y|| = 2.3.2 = 12; [3X,2Y] = 6.[X,Y] = 12iZ,
     * ||.|| = 12. Ratio 1 again, factor 2 active. */
    const double _Complex A2[4] = {0, 3, 3, 0};
    const double _Complex C2[4] = {0, -2.0 * I, 2.0 * I, 0};
    double bound2 = rac_commutator_tri_bound_d(A2, ZERO, C2);
    double L2 = lhs_d(A2, C2);
    assert(fabs(bound2 - 12.0) < 1e-12 && "3X,0,2Y witness: bound != 12");
    assert(fabs(L2 - 12.0) < 1e-12 && "3X,0,2Y witness: ||[3X,2Y]|| != 12");
    assert(fabs(L2 / bound2 - 1.0) < 1e-13 &&
           "3X,0,2Y witness: bound not tight");
}

/* ---- test 4: double vs arb@prec=53, certified ---------------------------- */

/* General singular-value op-norm of a 2x2 acb_mat M as a certified arb ball,
 * using ONLY the frozen rac_qubit2x2 arb API (mirrors test_pinch.c): ||M|| =
 * sqrt(lambda_max(M^dag M)); M^dag M is Hermitian PSD so rac_2x2_opnorm_herm_arb
 * returns lambda_max, and sqrt of it is the largest singular value. This is an
 * INDEPENDENT re-derivation of the bound (the source's arb path computes it the
 * same way, so this verifies the source against a hand-built reference). */
static void acb_opnorm_general(arb_t nrm, const acb_mat_t M, slong prec)
{
    acb_mat_t Mh, G;
    acb_mat_init(Mh, 2, 2); acb_mat_init(G, 2, 2);
    acb_mat_conjugate_transpose(Mh, M);
    acb_mat_mul(G, Mh, M, prec);
    rac_2x2_opnorm_herm_arb(nrm, G, prec);
    arb_sqrt(nrm, nrm, prec);
    acb_mat_clear(Mh); acb_mat_clear(G);
}

/* [P,Q] = PQ - QP as an acb_mat. */
static void acb_commutator(acb_mat_t out, const acb_mat_t P, const acb_mat_t Q,
                           slong prec)
{
    acb_mat_t PQ, QP;
    acb_mat_init(PQ, 2, 2); acb_mat_init(QP, 2, 2);
    acb_mat_mul(PQ, P, Q, prec);
    acb_mat_mul(QP, Q, P, prec);
    acb_mat_sub(out, PQ, QP, prec);
    acb_mat_clear(PQ); acb_mat_clear(QP);
}

/* CERTIFIED containment (mirrors test_pinch.c / test_qubit2x2.c FIX #3): the
 * prec=53 double value lies in the arb ball WIDENED by a small slack (catches a
 * biased midpoint), AND the original ball radius is tight (rejects junk-wide). */
#define RAC_ARB_SLACK  1e-12
#define RAC_ARB_RADMAX 1e-10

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

static void check_double_vs_arb(const double _Complex A[4],
                                const double _Complex B[4],
                                const double _Complex C[4], slong prec)
{
    double bound_d = rac_commutator_tri_bound_d(A, B, C);

    acb_mat_t Am, Bm, Cm, AC;
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    rac_2x2_d_to_acb_mat(Cm, C);
    acb_mat_init(AC, 2, 2);

    arb_t abound, alhs, slack;
    arb_init(abound); arb_init(alhs); arb_init(slack);

    /* (a) the arb bound contains the double bound, tight radius. */
    rac_commutator_tri_bound_arb(abound, Am, Bm, Cm, prec);
    assert_certified(abound, bound_d);

    /* (b) CERTIFY the paper inequality: bound - ||[A,C]|| >= 0 as an arb ball
     * whose LOWER bound is provably non-negative. */
    acb_commutator(AC, Am, Cm, prec);   /* [A,C] */
    acb_opnorm_general(alhs, AC, prec); /* ||[A,C]|| */
    arb_sub(slack, abound, alhs, prec); /* bound - ||[A,C]|| */
    assert(arb_is_nonnegative(slack) &&
           "arb: bound - ||[A,C]|| has a negative lower bound (inequality unproven)");

    arb_clear(abound); arb_clear(alhs); arb_clear(slack);
    acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Cm); acb_mat_clear(AC);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    for (int t = 0; t < 3000; t++) {
        double _Complex A[4], B[4], C[4];
        rand_general(A);
        rand_general(B);
        rand_general(C);
        check_double_vs_arb(A, B, C, prec);
    }

    /* the sharpness witness through both paths: here bound - ||[A,C]|| = 0
     * EXACTLY, the tightest possible certified case (the slack ball must still be
     * provably >= 0, i.e. arb must not under-report and emit a negative lower
     * bound). */
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex ZERO[4] = {0, 0, 0, 0};
    const double _Complex Y[4] = {0, -I, I, 0};
    check_double_vs_arb(X, ZERO, Y, prec);

    /* adversarial near-boundary B = A + tiny noise through both paths. */
    for (int t = 0; t < 500; t++) {
        double _Complex A[4], B[4], C[4];
        rand_general(A);
        rand_general(C);
        double scale = 1e-7;
        for (int k = 0; k < 4; k++)
            B[k] = A[k] + scale * (frand() + frand() * I);
        check_double_vs_arb(A, B, C, prec);
    }
}

/* ---- test 5: near-zero-norm arb regression (FINDINGS §C8) ----------------- */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* The arb general op-norm computes ||M|| = sqrt(lambda_max(M^dagger M)). When M is
 * (near) ZERO, M^dagger M has entries ~1e-30 whose CERTIFIED enclosure STRADDLES 0,
 * and the OLD code (rac_2x2_opnorm_herm_arb's internal r = arb_sqrt, plus the outer
 * arb_sqrt) returned nan +/- inf — a non-finite ball that made the bound
 * certification vacuous. The HARDENED code (arb_sqrtpos at both sqrt levels,
 * FINDINGS §C8) must return a FINITE, tight ball. This is the regression witness.
 *
 * Construction: B, C are EXACTLY-COMMUTING Hermitians built from an IRRATIONAL-angle
 * rank-1 projector, so [B,C] is mathematically 0 but its acb enclosure is ~1e-30
 * with a zero-straddling M^dagger M — the exact trigger. The bound's ||[B,C]|| term
 * is then the degenerate op-norm inside rac_commutator_tri_bound_arb. A is a generic
 * (non-degenerate) matrix so [A,C] is nicely nonzero and the test's OWN reference
 * helper acb_opnorm_general (which still uses plain arb_sqrt) stays finite — the
 * regression is isolated to the SOURCE's op-norm, not the test scaffold.
 *
 * MUTATION (Rule 7): reverting opnorm_general_arb in rac_commutator_tri_arb.c to the
 * frozen-rac_2x2_opnorm_herm_arb + arb_sqrt route makes rac_commutator_tri_bound_arb
 * return nan +/- inf here (the ||[B,C]|| term is non-finite, so the whole sum is) ->
 * the arb_is_finite assert below goes RED. Measured: OLD bound ball = nan +/- inf
 * (arb_is_finite=0); NEW bound ball is finite (arb_is_finite=1, radius < 1e-13). */
static void herm_commuting_pair_irrational(double _Complex B[4], double _Complex C[4])
{
    /* irrational-angle projector Pi0 = |v><v|; double->acb entries are inexact so
     * [B,C] enclosure is nonzero (~1e-30) and straddles 0, the §C8 trigger. */
    double t = 0.6, ph = 1.1;                 /* fixed irrational-ish angles */
    double _Complex v0 = cos(t);
    double _Complex v1 = sin(t) * (cos(ph) + sin(ph) * I);
    double _Complex Pi0[4] = {v0 * conj(v0), v0 * conj(v1),
                              v1 * conj(v0), v1 * conj(v1)};
    double b1 = 2.3, b2 = -1.7, c1 = 0.9, c2 = 3.1;
    for (int k = 0; k < 4; k++) {
        double _Complex ip = (k == 0 || k == 3) ? 1.0 - Pi0[k] : -Pi0[k];
        B[k] = b1 * Pi0[k] + b2 * ip;
        C[k] = c1 * Pi0[k] + c2 * ip;
    }
}

static void test_near_zero_norm_arb_finite(void)
{
    const slong prec = 53;
    double _Complex A[4], B[4], C[4];
    herm_commuting_pair_irrational(B, C);
    /* A generic, non-degenerate (a fixed Pauli mix) so [A,C] is comfortably
     * nonzero — the test's reference helper stays finite. */
    const double _Complex Agen[4] = {1.0, 0.5 - 0.3 * I, 0.5 + 0.3 * I, -0.4};
    for (int k = 0; k < 4; k++) A[k] = Agen[k];

    /* anti-vacuity: [B,C] is genuinely ~0 (the double path sees ~1e-15), so the
     * arb M^dagger M enclosure straddles 0 — the §C8 NaN trigger is live in the
     * bound's ||[B,C]|| term. */
    assert(rac_2x2_commutator_norm_d(B, C) < 1e-12 &&
           "regression fixture: [B,C] not ~0 (NaN trigger not exercised)");
    /* anti-vacuity the other way: [A,C] is genuinely nonzero (reference finite). */
    assert(rac_2x2_commutator_norm_d(A, C) > 1e-2 &&
           "regression fixture: [A,C] degenerate (reference would NaN)");

    acb_mat_t Am, Bm, Cm;
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    rac_2x2_d_to_acb_mat(Cm, C);

    arb_t abound;
    arb_init(abound);
    rac_commutator_tri_bound_arb(abound, Am, Bm, Cm, prec);

    /* THE REGRESSION ASSERT: the bound ball is FINITE (OLD code: nan +/- inf,
     * because its ||[B,C]|| term is non-finite on the commuting B,C). */
    assert(arb_is_finite(abound) &&
           "FINDINGS §C8: arb commutator-tri bound non-finite on near-zero norms");

    /* the paper inequality ||[A,C]|| <= bound still certifies. We reference
     * ||[A,C]|| via the DOUBLE path (rac_2x2_commutator_norm_d, never NaN) rather
     * than the test's acb_opnorm_general scaffold: [A,C] here happens to have
     * near-EQUAL singular values, so [A,C]^dag [A,C] is ~scalar and the scaffold's
     * own inner arb_sqrt would itself NaN (the §C8 pattern bites the test helper
     * too — the SOURCE bound is what we are certifying, not the scaffold). */
    double lac = rac_2x2_commutator_norm_d(A, C);
    arf_t lac_arf, blo;
    arf_init(lac_arf); arf_init(blo);
    arf_set_d(lac_arf, lac);
    arb_get_lbound_arf(blo, abound, prec);     /* certified lower bound of bound */
    assert(arf_cmp(blo, lac_arf) >= 0 &&
           "arb near-zero: certified bound lower-bound < ||[A,C]|| (inequality unproven)");

    arf_clear(lac_arf); arf_clear(blo);
    arb_clear(abound);
    acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Cm);
}

int main(void)
{
    srand(20260615u);
    test_inequality_random_and_adversarial();
    test_tight_B_equals_A();
    test_constant_two_sharpness();
    test_double_vs_arb();
    test_near_zero_norm_arb_finite();
    printf("test_commutator_tri: all assertions passed\n");
    return 0;
}
