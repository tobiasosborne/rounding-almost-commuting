/* test_adversarial.c — the adversarial corpus's own teeth (bead rac-a6m.1). For
 * each of the 5 generators in rac_adversarial.h, a self-test asserts the CLAIMED
 * adversarial property as a function of the KNOB, at a MILD and a LETHAL value, and
 * (where applicable) that the property strengthens toward the lethal end. CLAUDE.md
 * Rule 5: "runs without errors" is not a pass — every check asserts a VALUE or a
 * paper EQUALITY against the cited main.tex line. The point of the corpus is that a
 * generator which does NOT actually stress (a "test that can't fail" at the corpus
 * level) makes its self-test go RED.
 *
 * MUTATION-PROVEN (Rule 7). Each self-test was confirmed to go RED under a targeted
 * mutation of its generator, then the generator restored. The mutation per
 * generator is named in a comment above its self-test.
 *
 * Properties are checked on the DOUBLE path (these are double-path instances, the
 * prec=53 anchor) via rac_2x2_gap_d, rac_2x2_commutator_norm_d,
 * rac_local_pauli_decompose_d; the zero-straddler (d) ALSO gets an arb cross-check
 * that the certified commutator-norm ball does not return nan +/- inf as r -> 0
 * (FINDINGS §C8). Compiled WITHOUT -DNDEBUG so the generators' fail-loud asserts
 * (Rule 4) are live.
 */
#define LAPACK_COMPLEX_C99
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac_adversarial.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_pauli.h"

static int g_checks = 0;
#define CHECK(cond, msg)                                                        \
    do {                                                                        \
        g_checks++;                                                             \
        if (!(cond)) {                                                          \
            fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, msg);       \
            abort();                                                            \
        }                                                                       \
    } while (0)

/* ---- (a) rac_adv_gap_at: Delta(A) = eta + delta straddling the threshold ----
 * Mutation that goes RED: A[3] = half/2 instead of half (gap no longer eta+delta).
 */
static void test_gap_at(void)
{
    const double eta = 1e-3;
    /* MILD: delta = +1e-9 -> gap just ABOVE threshold (gapped arm). */
    double _Complex A[4];
    rac_adv_gap_at(A, eta, 1e-9);
    double gap_above = rac_2x2_gap_d(A);
    CHECK(fabs(gap_above - (eta + 1e-9)) < 1e-14,
          "(a) MILD: Delta(A) must equal eta + delta exactly");
    CHECK(gap_above > eta, "(a) MILD: delta>0 must put Delta(A) ABOVE eta");

    /* LETHAL: delta = -1e-9 -> gap just BELOW threshold (snap/identity arm). The
     * SIGN of (Delta - eta) flips vs the mild case: a wrong-branch bug at the
     * Delta >< eta comparison shows up here. */
    rac_adv_gap_at(A, eta, -1e-9);
    double gap_below = rac_2x2_gap_d(A);
    CHECK(fabs(gap_below - (eta - 1e-9)) < 1e-14,
          "(a) LETHAL: Delta(A) must equal eta + delta exactly");
    CHECK(gap_below < eta, "(a) LETHAL: delta<0 must put Delta(A) BELOW eta");

    /* the straddle is real: above-eta and below-eta bracket the threshold. */
    CHECK((gap_above - eta) * (gap_below - eta) < 0.0,
          "(a) the +-delta knob must STRADDLE eta (opposite signs of Delta-eta)");

    /* boundary: delta = 0 sits EXACTLY on the threshold. */
    rac_adv_gap_at(A, eta, 0.0);
    CHECK(fabs(rac_2x2_gap_d(A) - eta) < 1e-14,
          "(a) BOUNDARY: delta=0 -> Delta(A) = eta exactly");
    printf("  (a) gap_at: Delta-eta = %+.3e (above), %+.3e (below)\n",
           gap_above - eta, gap_below - eta);
}

/* ---- (b) rac_adv_small_gap: Delta(A) = g, A rotated AND shifted ----
 * Mutation that goes RED: drop the off-diagonal (A[1]=A[2]=0) -> A diagonal, the
 * §C7 rotation channel vanishes (off-diag == 0 check fails); or set s=0 -> trace 0,
 * the shift channel vanishes (trace != 0 check fails).
 */
static void test_small_gap(void)
{
    /* MILD: g = 1.0 (well-conditioned, 1/Delta = 1). */
    double _Complex A[4];
    rac_adv_small_gap(A, 1.0);
    CHECK(fabs(rac_2x2_gap_d(A) - 1.0) < 1e-14,
          "(b) MILD: Delta(A) must equal g = 1.0 exactly");

    /* LETHAL: g = sqrt(DBL_EPSILON) ~ 1.5e-8 (the §C7 operating-envelope floor;
     * 1/Delta(A) ~ 6.7e7). The gap is still EXACTLY g. */
    const double g_lethal = sqrt(2.220446049250313e-16); /* ~1.49e-8 */
    rac_adv_small_gap(A, g_lethal);
    double gap = rac_2x2_gap_d(A);
    CHECK(fabs(gap - g_lethal) / g_lethal < 1e-6,
          "(b) LETHAL: Delta(A) must equal g ~ 1.5e-8 to relative 1e-6");
    CHECK(1.0 / gap > 6.0e7, "(b) LETHAL: 1/Delta(A) must exceed 6e7 (ill-conditioned)");

    /* the two FINDINGS §C7 anti-vacuity channels are both present:
     *   rotation: off-diagonal A01 != 0,
     *   shift:    trace A00 + A11 = 2s = 1 != 0. */
    CHECK(cabs(A[1]) > 1e-12, "(b) ROTATION channel: A must be off-diagonal (A01 != 0)");
    CHECK(fabs(creal(A[0] + A[3]) - 1.0) < 1e-12,
          "(b) SHIFT channel: trace A = 2s = 1 (nonzero O(1) shift)");
    printf("  (b) small_gap: 1/Delta = %.3e at g = %.3e, |A01| = %.3e\n",
           1.0 / gap, g_lethal, cabs(A[1]));
}

/* ---- (c) rac_adv_maxcomm: ||[A,B]|| = eps EXACTLY ----
 * Mutation that goes RED: A = (eps/4) X instead of (eps/2) X -> ||[A,B]|| = eps/2,
 * the budget is no longer saturated.
 */
static void test_maxcomm(void)
{
    double _Complex A[4], B[4];

    /* MILD: eps = 1.0 -> ||[A,B]|| = 1.0 exactly. */
    rac_adv_maxcomm(A, B, 1.0);
    double c1 = rac_2x2_commutator_norm_d(A, B);
    CHECK(fabs(c1 - 1.0) < 1e-13, "(c) MILD: ||[A,B]|| must equal eps = 1.0 exactly");
    CHECK(fabs(rac_2x2_opnorm_herm_d(A) - 0.5) < 1e-13, "(c) ||A|| = eps/2 = 0.5");

    /* LETHAL: eps = 2.0 -> ||[A,B]|| = 2.0 = the maximal qubit commutator norm
     * (||X||=||Y||=1, [X,Y]=2iZ). The budget is SATURATED at the extreme. */
    rac_adv_maxcomm(A, B, 2.0);
    double c2 = rac_2x2_commutator_norm_d(A, B);
    CHECK(fabs(c2 - 2.0) < 1e-13, "(c) LETHAL: ||[A,B]|| must equal eps = 2.0 exactly");
    CHECK(c2 > c1, "(c) commutator norm must grow with eps");

    /* eps = 0 REDUCTION: A = 0, [A,B] = 0 exactly (the exact-commuting oracle). */
    rac_adv_maxcomm(A, B, 0.0);
    CHECK(rac_2x2_commutator_norm_d(A, B) < 1e-15,
          "(c) eps=0 REDUCTION: [A,B] = 0 exactly");
    printf("  (c) maxcomm: ||[A,B]|| = %.3e (eps=1), %.3e (eps=2)\n", c1, c2);
}

/* certified arb commutator op-norm ||[A,B]|| for 2x2 double buffers: C = [A,B] is
 * anti-Hermitian, so iC is Hermitian and ||C|| = ||iC|| via the closed-form
 * Hermitian op-norm (FINDINGS §C8: this is the path that must not nan as ||C||->0). */
static void arb_commutator_norm(arb_t nrm, const double _Complex A[4],
                                const double _Complex B[4], slong prec)
{
    acb_mat_t Am, Bm, AB, BA, C, iC;
    acb_mat_init(Am, 2, 2);
    acb_mat_init(Bm, 2, 2);
    acb_mat_init(AB, 2, 2);
    acb_mat_init(BA, 2, 2);
    acb_mat_init(C, 2, 2);
    acb_mat_init(iC, 2, 2);
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    acb_mat_mul(AB, Am, Bm, prec);
    acb_mat_mul(BA, Bm, Am, prec);
    acb_mat_sub(C, AB, BA, prec);              /* C = [A,B] */
    acb_t imag;
    acb_init(imag);
    acb_onei(imag);
    acb_mat_scalar_mul_acb(iC, C, imag, prec); /* iC (Hermitian) */
    rac_2x2_opnorm_herm_arb(nrm, iC, prec);
    acb_clear(imag);
    acb_mat_clear(iC);
    acb_mat_clear(C);
    acb_mat_clear(BA);
    acb_mat_clear(AB);
    acb_mat_clear(Bm);
    acb_mat_clear(Am);
}

/* ---- (d) rac_adv_near_commuting: ||[A,B]|| = 2r, zero-straddler ----
 * Mutation that goes RED: B = Z + r Y (still gives 2r) — NOT a good mutation;
 * instead B = Z (r dropped) -> ||[A,B]||=0 for all r, the knob is toothless and the
 * monotonicity check c_mild > c_lethal fails.
 */
static void test_near_commuting(void)
{
    double _Complex A[4], B[4];

    /* MILD: r = 0.5 -> ||[A,B]|| = 1.0 (a genuinely non-zero, well-separated norm). */
    rac_adv_near_commuting(A, B, 0.5);
    double c_mild = rac_2x2_commutator_norm_d(A, B);
    CHECK(fabs(c_mild - 1.0) < 1e-13, "(d) MILD: ||[A,B]|| = 2r = 1.0 exactly");

    /* LETHAL: r = 1e-12 -> ||[A,B]|| = 2e-12, the norm ball collapses onto 0. */
    rac_adv_near_commuting(A, B, 1e-12);
    double c_lethal = rac_2x2_commutator_norm_d(A, B);
    CHECK(fabs(c_lethal - 2e-12) < 1e-18, "(d) LETHAL: ||[A,B]|| = 2r = 2e-12");
    CHECK(c_mild > c_lethal, "(d) commutator norm must shrink with r (monotone)");

    /* the §C8 trigger: the CERTIFIED arb commutator op-norm must NOT be nan/inf as
     * r -> 0; with the arb_sqrtpos root fix it returns a finite tight ball. */
    arb_t nrm;
    arb_init(nrm);
    arb_commutator_norm(nrm, A, B, 64);
    CHECK(arb_is_finite(nrm), "(d) §C8: certified ||[A,B]|| must be FINITE (not nan/inf)");
    /* the ball must enclose 2r = 2e-12. */
    arb_t target, diff;
    arb_init(target);
    arb_init(diff);
    arb_set_d(target, 2e-12);
    arb_sub(diff, nrm, target, 64);
    arb_abs(diff, diff);
    arb_set_d(target, 1e-13);
    CHECK(arb_le(diff, target), "(d) §C8: certified ball must enclose 2r = 2e-12");
    arb_clear(diff);
    arb_clear(target);

    /* r = 0 REDUCTION: B = Z = A, [A,B] = 0 exactly; the certified norm is finite. */
    rac_adv_near_commuting(A, B, 0.0);
    CHECK(rac_2x2_commutator_norm_d(A, B) < 1e-15, "(d) r=0 REDUCTION: [A,B]=0");
    arb_commutator_norm(nrm, A, B, 64);
    CHECK(arb_is_finite(nrm), "(d) §C8: certified ||[A,B]|| finite at r=0 (exact zero)");
    printf("  (d) near_commuting: ||[A,B]|| = %.3e (r=0.5), %.3e (r=1e-12), arb finite\n",
           c_mild, c_lethal);
    arb_clear(nrm);
}

/* ---- (e) rac_adv_almost_1local: 2nd-factor gap = eta, h = A(x)B, ||h|| <= 1 ----
 * Mutation that goes RED: B = diag(1-eta, 1+eta) -> gap 2*eta, the eta-boundary
 * quantity is off by 2x; the gap check fails.
 */
static void test_almost_1local(void)
{
    /* MILD: eta = 0.1 (well above any small eta_1). */
    double _Complex h[16];
    rac_adv_almost_1local(h, 0.1);
    double _Complex As[4][4];
    rac_local_pauli_decompose_d(As, h);
    /* recover the two factors: h = A (x) B with A = diag(1,0). The second factor
     * gap is read off the (i_s = 0) diagonal block h[0..],h[5] (= A00 * B). Since
     * A = diag(1,0), the top-left 2x2 block of h IS B; the gap of B = eta. */
    double _Complex B_top[4] = {h[0], h[1], h[4], h[5]};
    double gap_mild = rac_2x2_gap_d(B_top);
    CHECK(fabs(gap_mild - 0.1) < 1e-13,
          "(e) MILD: second-factor gap must equal eta = 0.1 exactly");
    /* Hermitian + ||h|| <= 1: top eigenvalue of B is 1+eta/2 = 1.05, times A's 1. */
    CHECK(fabs(rac_2x2_opnorm_herm_d(B_top) - 1.05) < 1e-13,
          "(e) ||B|| = 1 + eta/2 = 1.05");

    /* LETHAL: eta = sqrt(eps + 16 eps^{1/3}) at eps = 1e-6 (the eta_1 boundary,
     * main.tex:1788). eta_1 = sqrt(1e-6 + 16*1e-2) = sqrt(0.160001) ~ 0.4. */
    const double eps = 1e-6;
    const double eta_2 = cbrt(eps);                 /* eps^{1/3} = 1e-2 */
    const double eta_1 = sqrt(eps + 16.0 * eta_2);  /* ~0.4 */
    rac_adv_almost_1local(h, eta_1);
    double _Complex B2[4] = {h[0], h[1], h[4], h[5]};
    double gap_lethal = rac_2x2_gap_d(B2);
    CHECK(fabs(gap_lethal - eta_1) < 1e-13,
          "(e) LETHAL: second-factor gap must equal eta_1 exactly");
    CHECK(eta_1 <= 5.0 * pow(eps, 1.0 / 6.0) + 1e-12,
          "(e) eta_1 = sqrt(eps + 16 eps^{1/3}) <= 5 eps^{1/6} (main.tex:1788)");

    /* eta = 0 REDUCTION: B = I, h = A (x) I exactly 1-local on the first qubit. */
    rac_adv_almost_1local(h, 0.0);
    double _Complex B0[4] = {h[0], h[1], h[4], h[5]};
    CHECK(rac_2x2_gap_d(B0) < 1e-15, "(e) eta=0 REDUCTION: second factor B = I (gap 0)");
    /* the Pauli decomposition of h = A (x) I has only I,Z on the second factor: the
     * X and Y components vanish (h is diagonal). */
    double offdiag = cabs(h[1]) + cabs(h[2]) + cabs(h[6]) + cabs(h[9]);
    CHECK(offdiag < 1e-15, "(e) eta=0: h = A (x) I is diagonal (exactly 1-local)");
    printf("  (e) almost_1local: gap = %.3e (eta=0.1), %.3e (eta_1 boundary)\n",
           gap_mild, gap_lethal);
}

int main(void)
{
    printf("test_adversarial: corpus self-tests (rac_adversarial.h)\n");
    test_gap_at();
    test_small_gap();
    test_maxcomm();
    test_near_commuting();
    test_almost_1local();
    printf("test_adversarial: all %d checks passed\n", g_checks);
    return 0;
}
