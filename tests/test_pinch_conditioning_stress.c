/* test_pinch_conditioning_stress.c — STANDALONE finite-precision conditioning
 * sweep for the thm:pinch exact equality (FINDINGS §C7, rac_pinch.h operating-
 * envelope). Bead rac-a6m.5. This is the dedicated scaling-sweep companion to the
 * single near-threshold POINT inside test_pinch.c (test_near_threshold_*): there
 * the residual is checked at a handful of gaps as part of the pinch oracle; HERE it
 * is driven as a continuous >=6-decade sweep of Delta(A) so the GROWTH LAW itself —
 * not just a single residual value — is the asserted invariant.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096). thm:pinch (main.tex:1229-
 * 1234) is the EXACT EQUALITY
 *     "||B - P_A(B)|| = ||[B,A]|| / Delta(A)"        (main.tex:1232)
 * (an equality, not an inequality — paper/FINDINGS.md §A2). In exact arithmetic the
 * double-path residual
 *     R(Delta) = | ||B - P_A(B)|| - ||[B,A]||/Delta(A) |
 * is identically 0. In IEEE double it is NOT: it is conditioned by 1/Delta(A) (the
 * denominator of the equality), so R(Delta) ~ DBL_EPSILON/Delta. The point of this
 * file is to certify, as a standalone scaling experiment, that the growth is the
 * BENIGN LINEAR law ~DBL_EPSILON/Delta and NOT the quadratic ~DBL_EPSILON/Delta^2
 * a naive squared-conditioning would give — i.e. that the §C7 operating envelope
 * Delta(A) >> sqrt(DBL_EPSILON) ~ 1.5e-8 keeps the equality to ~half machine
 * precision (main.tex:1232; rac_pinch.h "QUANTITATIVE OPERATING ENVELOPE";
 * paper/FINDINGS.md §C7 L146-151).
 *
 * TWO ERROR CHANNELS (FINDINGS §C7 L137-145), isolated here. The single ~eps/Delta
 * conditioning is fed by two independent channels; this file drives them both
 * together (the headline sweep, on the DETERMINISTIC corpus pivot rac_adv_small_gap
 * which carries BOTH an O(1) shift and a rotation) and isolated (test_channel_*):
 *   - RHS division channel (the O(1) diagonal SHIFT s). Forming [B,A] = BA - AB
 *     cancels the O(1) s-terms to an O(Delta) result carrying O(eps_mach) absolute
 *     cancellation error; dividing the closed equality by Delta amplifies it to
 *     ~eps/Delta. ACTIVE even for a DIAGONAL pivot (where the LHS pinch is exact).
 *     This is the LOAD-BEARING channel: a diagonal+shift pivot shows the FULL
 *     blow-up (test_channel_rhs_division).
 *   - LHS rotation channel (the closed-form projector Pi=(lambda_max I - A)/Delta,
 *     src/rac_qubit2x2.c, derived from main.tex:980-985). When A is ROTATED its
 *     O(Delta) off-diagonal numerator, formed from an O(1)-scaled b, carries
 *     O(eps_mach) error /Delta. But for a SHIFT-FREE rotated pivot (all entries
 *     O(Delta)) the residual stays at the ~eps FLOOR: rotation ALONE does not blow
 *     up (test_channel_lhs_rotation). So the load-bearing anti-vacuity element is
 *     the O(1) SHIFT, not the rotation — exactly FINDINGS §C7 L146-148. The bead's
 *     "LHS rotation / RHS division" framing is reconciled to this measured fact.
 *
 * ARB PATH. The certified (arb) path does not silently lie under a small gap: its
 * ball WIDENS as ~2^{-prec}/Delta (the same 1/Delta conditioning, honestly
 * reported) and REMAINS A VALID ENCLOSURE (the two sides' balls overlap, each
 * contains the double value). test_arb_ball_widening certifies the widening law and
 * the enclosure validity across the sweep.
 *
 * SUB-ENVELOPE FAIL-LOUD (CLAUDE.md Rule 4). Below the envelope the routine must
 * FAIL LOUD, never return a silently-corrupt value. The extreme below-envelope case
 * is a DEGENERATE pivot Delta(A) = 0: rac_2x2_pinch_d aborts forming Pi
 * (rac_2x2_herm_eig_d asserts Delta(A) > 0, paper/FINDINGS.md §C1), and the corpus
 * generator rac_adv_small_gap refuses g <= 0. Both aborts are asserted via the
 * fork+SIGALRM watchdog (tests/rac_watchdog.h), pinning the abort REASON by needle.
 *
 * Compiled WITHOUT -DNDEBUG so the fail-loud asserts (Rule 4) are live. The C11/no-
 * extensions build => -ffp-contract=off, the regime in which the ~eps/Delta (NOT
 * eps/Delta^2) law is clean (FINDINGS §C7 L393-397). Fixed seed for reproducibility.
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
#include "rac_adversarial.h" /* rac_adv_small_gap: the deterministic §C7 pivot */
#include "rac_test.h"        /* RAC_CHECK*, rac_test_report */
#include "rac_watchdog.h"    /* fork+SIGALRM fail-loud oracle for the sub-envelope */

/* ---- fitted scaling constants (calibrated, with the evidence) -------------- */

/* Linear-law ceiling: R(Delta) < RAC_STRESS_CR * DBL_EPSILON / Delta. The fitted C
 * is the worst observed R*Delta/DBL_EPSILON over a 60-seed x 8000-trial x 9-gap
 * probe of rac_adv_small_gap: cross-seed worst ratio = 3.0 (flat across 8 decades,
 * the clean 1/Delta law). C = 8 leaves ~2.7x margin over that worst ratio while
 * staying FAR below the vacuous bound (a flat DBL_EPSILON floor would need
 * C ~ 4.5e6 at Delta=1e-3 to pass, so the bound has real teeth). Matches the
 * RAC_NT_C = 8.0 already used by test_pinch.c::test_near_threshold_double. */
#define RAC_STRESS_CR 8.0

/* Quadratic-law REJECTION ceiling: at the small-gap end, R(Delta)*Delta^2/eps must
 * be TINY (< this), which a genuine ~1/Delta^2 conditioning (flat R*Delta^2/eps ~
 * O(1), like the linear ratio is flat ~1-3) could NEVER satisfy. Cross-seed worst
 * R*Delta^2/eps for Delta <= 1e-2 = 7e-3; 0.05 leaves ~7x margin yet is >40x below
 * the O(1) a quadratic law would show. This is the assertion that the growth is NOT
 * 1/Delta^2 (FINDINGS §C7 L132-133). */
#define RAC_STRESS_QUAD_MAX 0.05

/* arb ball-widening ceiling: rad(Delta) < RAC_STRESS_CARB * 2^{-prec} / Delta. The
 * fitted C is the worst observed rad*Delta/2^{-prec} over the sweep (~9-79; the
 * Delta=1 well-conditioned end is largest, the small-gap end ~9-19). C = 128 covers
 * it with margin while still asserting the ~1/Delta widening law (not a junk-wide
 * ball). */
#define RAC_STRESS_CARB 128.0

/* The sweep gaps: 1 down to sqrt(DBL_EPSILON) ~ 1.49e-8, the §C7 envelope floor
 * (rac_pinch.h L73). NGAPS-1 = 8 decades of Delta (>= 6 as the bead requires). */
static const double STRESS_GAPS[] = {
    1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1.49011611938476562e-8
};
#define NGAPS ((int)(sizeof STRESS_GAPS / sizeof STRESS_GAPS[0]))

/* ---- helpers -------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random GENERAL (non-Hermitian) 2x2 complex probe B. */
static void rand_general(double _Complex B[4])
{
    for (int k = 0; k < 4; k++) B[k] = frand() + frand() * I;
}

/* the thm:pinch residual R(Delta) = | ||B-P_A(B)|| - ||[B,A]||/Delta(A) | for one
 * pivot A and probe B (main.tex:1232). */
static double pinch_residual(const double _Complex A[4], const double _Complex B[4])
{
    double _Complex P[4], diff[4];
    rac_2x2_pinch_d(P, A, B);
    for (int k = 0; k < 4; k++) diff[k] = B[k] - P[k];
    double lhs = rac_2x2_opnorm_d(diff);                       /* ||B - P_A(B)|| */
    double rhs = rac_2x2_commutator_norm_d(B, A) / rac_2x2_gap_d(A); /* ||[B,A]||/Delta */
    return fabs(lhs - rhs);
}

/* worst residual over `trials` random B for pivots of gap Delta built by mk. */
static double worst_residual(double Delta, int trials,
                             void (*mk)(double _Complex[4], double))
{
    double worst = 0.0;
    for (int t = 0; t < trials; t++) {
        double _Complex A[4], B[4];
        mk(A, Delta);
        /* anti-vacuity guarantee: the pivot gap is EXACTLY Delta. */
        assert(fabs(rac_2x2_gap_d(A) - Delta) < 1e-12 * (Delta + 1.0) &&
               "stress pivot gap != Delta");
        rand_general(B);
        double r = pinch_residual(A, B);
        if (r > worst) worst = r;
    }
    return worst;
}

/* deterministic DIAG + O(1) shift pivot (A01 = 0 so the LHS pinch is exact): the
 * RHS DIVISION channel in isolation. A = diag(s+Delta/2, s-Delta/2), s = 1/2. */
static void diag_shift_pivot(double _Complex A[4], double Delta)
{
    const double s = 0.5, h = Delta / 2.0;
    A[0] = s + h; A[1] = 0; A[2] = 0; A[3] = s - h;
}

/* deterministic ROTATED + ZERO-shift pivot (all entries O(Delta)): the LHS ROTATION
 * channel in isolation. A = (Delta/2)(cos2t Z + sin2t X), 2t = pi/4. */
static void rot_noshift_pivot(double _Complex A[4], double Delta)
{
    const double h = Delta / 2.0, c = sqrt(0.5);  /* cos(pi/4) = sin(pi/4) */
    A[0] = h * c; A[1] = h * c; A[2] = h * c; A[3] = -h * c;
}

/* ---- test 1: the double residual scaling sweep (the headline) ------------- */

/* Drives rac_adv_small_gap (the deterministic §C7 corpus pivot: O(1) shift s=1/2
 * AND a rotation, so BOTH channels fire) across NGAPS decades of Delta. Asserts:
 *  (a) LINEAR LAW: R(Delta) < RAC_STRESS_CR * DBL_EPSILON / Delta at every gap.
 *  (b) NOT QUADRATIC: at the small-gap end R*Delta^2/eps < RAC_STRESS_QUAD_MAX,
 *      AND the cross-decade contrast (R*Delta is FLAT while R*Delta^2 COLLAPSES) —
 *      a 1/Delta^2 law would make R*Delta GROW ~1/Delta across the sweep instead.
 *  (c) ANTI-VACUITY: the blow-up is REAL — worst residual at the smallest gap
 *      exceeds that at Delta=1 by a large factor (the ~1/Delta slope, not a floor).
 */
static void test_double_residual_sweep(void)
{
    const int trials = 12000;
    double worst[NGAPS], lin[NGAPS], quad[NGAPS];

    for (int g = 0; g < NGAPS; g++) {
        double D = STRESS_GAPS[g];
        worst[g] = worst_residual(D, trials, rac_adv_small_gap);
        lin[g] = worst[g] * D / DBL_EPSILON;        /* R*Delta/eps (flat if linear) */
        quad[g] = worst[g] * D * D / DBL_EPSILON;   /* R*Delta^2/eps (flat if quadr.) */

        /* (a) linear-law ceiling: residual under C * eps / Delta. */
        RAC_CHECK_MSG(worst[g] < RAC_STRESS_CR * DBL_EPSILON / D,
                      "sweep: R(%.3e) = %.3e exceeds C*eps/Delta = %.3e",
                      D, worst[g], RAC_STRESS_CR * DBL_EPSILON / D);
    }

    /* (b1) NOT quadratic at the small-gap end: R*Delta^2/eps is tiny. */
    RAC_CHECK_MSG(quad[NGAPS - 1] < RAC_STRESS_QUAD_MAX,
                  "sweep: R*Delta^2/eps = %.3e at Delta=%.3e is NOT tiny "
                  "(consistent with a 1/Delta^2 law)", quad[NGAPS - 1],
                  STRESS_GAPS[NGAPS - 1]);

    /* (b2) cross-decade contrast: the LINEAR ratio R*Delta/eps stays bounded across
     * the WHOLE sweep (a 1/Delta^2 law would make it grow ~1/Delta, i.e. ~1e8x from
     * Delta=1 to Delta=1.5e-8). We require every decade's linear ratio under the
     * fitted C; that any of them does NOT explode is the "not quadratic" witness. */
    double maxlin = 0.0;
    for (int g = 0; g < NGAPS; g++) if (lin[g] > maxlin) maxlin = lin[g];
    RAC_CHECK_MSG(maxlin < RAC_STRESS_CR,
                  "sweep: max R*Delta/eps = %.3f over the sweep is not bounded by C "
                  "(growth is super-linear in 1/Delta)", maxlin);
    /* and the QUADRATIC ratio R*Delta^2/eps must COLLAPSE from the largest gap to
     * the smallest by >= 6 decades (it is ~flat O(1) under a 1/Delta^2 law). */
    double quad_drop = quad[0] / quad[NGAPS - 1];
    RAC_CHECK_MSG(quad_drop > 1e6,
                  "sweep: R*Delta^2/eps dropped only %.3ex from Delta=1 to the floor "
                  "(a 1/Delta^2 law would keep it ~flat)", quad_drop);

    /* (c) anti-vacuity: the ~1/Delta blow-up is REAL (smallest gap >> Delta=1). */
    double blowup = worst[NGAPS - 1] / worst[0];
    RAC_CHECK_MSG(blowup > 1e5,
                  "sweep: residual grew only %.3ex (1/Delta blow-up absent / vacuous)",
                  blowup);

    printf("  sweep R*Delta/eps: ");
    for (int g = 0; g < NGAPS; g++) printf("%.2f ", lin[g]);
    printf("\n  sweep R*Delta^2/eps: %.2e (Delta=1) -> %.2e (floor); blow-up %.1ex\n",
           quad[0], quad[NGAPS - 1], blowup);
}

/* ---- test 2: channel isolation (RHS division vs LHS rotation) ------------- */

/* Pins WHICH channel carries the blow-up (FINDINGS §C7 L137-148), so a future
 * "simplification" of the corpus pivot cannot silently make the sweep vacuous:
 *  - RHS DIVISION (diag + O(1) shift, pinch exact): FULL ~1/Delta blow-up.
 *  - LHS ROTATION (rotated, zero shift, all entries O(Delta)): stays at the ~eps
 *    FLOOR — rotation ALONE does not blow up. So the O(1) shift, not the rotation,
 *    is the load-bearing anti-vacuity element. */
static void test_channel_isolation(void)
{
    const int trials = 12000;
    const double Dhi = 1e-2, Dlo = 1e-7;   /* 1e5x gap range, 5 decades */

    /* RHS division channel: diag+shift, must show the FULL ~1/Delta growth. */
    double rhs_hi = worst_residual(Dhi, trials, diag_shift_pivot);
    double rhs_lo = worst_residual(Dlo, trials, diag_shift_pivot);
    RAC_CHECK_MSG(rhs_lo > rhs_hi * 1e4,
                  "channel(RHS): diag+shift residual did not grow ~1/Delta "
                  "(%.3e -> %.3e over 1e5x gap)", rhs_hi, rhs_lo);
    RAC_CHECK_MSG(rhs_lo < RAC_STRESS_CR * DBL_EPSILON / Dlo,
                  "channel(RHS): diag+shift residual exceeds C*eps/Delta");
    /* the blow-up is REAL even though the pinch (LHS) is EXACT for a diagonal A. */
    RAC_CHECK_MSG(rhs_lo > 4.0 * DBL_EPSILON,
                  "channel(RHS): residual collapsed to the eps floor (channel dead)");

    /* LHS rotation channel: rotated+noshift, must STAY at the eps floor. */
    double lhs_hi = worst_residual(Dhi, trials, rot_noshift_pivot);
    double lhs_lo = worst_residual(Dlo, trials, rot_noshift_pivot);
    RAC_CHECK_MSG(lhs_lo < 16.0 * DBL_EPSILON,
                  "channel(LHS): rotation-only residual left the eps floor (%.3e) — "
                  "rotation should NOT blow up without an O(1) shift", lhs_lo);
    RAC_CHECK_MSG(lhs_lo < 4.0 * lhs_hi + 16.0 * DBL_EPSILON,
                  "channel(LHS): rotation-only residual grew with 1/Delta (should be flat)");

    /* the contrast: at the small gap the RHS channel is orders of magnitude above
     * the LHS floor — the O(1) shift, not the rotation, is load-bearing (§C7). */
    RAC_CHECK_MSG(rhs_lo > 1e4 * lhs_lo,
                  "channel: the O(1) shift (RHS) is not the dominant anti-vacuity "
                  "feature (RHS %.3e vs LHS %.3e at Delta=%.0e)", rhs_lo, lhs_lo, Dlo);

    printf("  channels @ Delta=%.0e: RHS(diag+shift) %.3e (blows up) | "
           "LHS(rot,noshift) %.3e (eps floor)\n", Dlo, rhs_lo, lhs_lo);
}

/* ---- test 3: arb certified ball widening + enclosure validity ------------- */

/* General singular-value op-norm of a 2x2 acb_mat as a certified arb ball, via the
 * frozen arb API only: ||M|| = sqrt(lambda_max(M^dag M)). */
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

/* worst certified ball radius (of the two equality sides) at gap Delta, while
 * asserting the ball REMAINS A VALID ENCLOSURE: the two sides' balls overlap (the
 * certified equality survives the gap) and each contains the double-path value. */
static double arb_worst_radius_at_gap(double Delta, int trials, slong prec)
{
    double worst = 0.0;
    for (int t = 0; t < trials; t++) {
        double _Complex A[4], B[4];
        rac_adv_small_gap(A, Delta);
        rand_general(B);

        /* double-path values (must lie in the certified balls). */
        double _Complex Pd[4], diff[4];
        rac_2x2_pinch_d(Pd, A, B);
        for (int k = 0; k < 4; k++) diff[k] = B[k] - Pd[k];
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
        acb_opnorm_general(alhs, Dm, prec);     /* ||B - P_A(B)|| ball */
        acb_opnorm_general(anum, Cm, prec);     /* ||[B,A]||       ball */
        rac_2x2_gap_arb(agap, Am, prec);        /* Delta(A)        ball */
        arb_div(arhs, anum, agap, prec);        /* ||[B,A]||/Delta ball */

        /* VALID ENCLOSURE: the certified equality holds (balls overlap), and each
         * ball contains the corresponding double value. */
        RAC_CHECK_MSG(arb_overlaps(alhs, arhs),
                      "arb: ||B-P_A(B)|| ball and ||[B,A]||/Delta ball do not overlap "
                      "at Delta=%.3e (certified equality lost)", Delta);
        arf_t y; arf_init(y);
        arf_set_d(y, lhs_d);
        RAC_CHECK_MSG(arb_contains_arf(alhs, y),
                      "arb: double ||B-P_A(B)|| escapes its certified ball");
        arf_set_d(y, rhs_d);
        RAC_CHECK_MSG(arb_contains_arf(arhs, y),
                      "arb: double ||[B,A]||/Delta escapes its certified ball");
        arf_clear(y);

        double radl = mag_get_d(arb_radref(alhs));
        double radr = mag_get_d(arb_radref(arhs));
        double rad = radl > radr ? radl : radr;
        if (rad > worst) worst = rad;

        arb_clear(alhs); arb_clear(anum); arb_clear(agap); arb_clear(arhs);
        acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Pm);
        acb_mat_clear(Dm); acb_mat_clear(Cm);
    }
    return worst;
}

static void test_arb_ball_widening(void)
{
    const slong prec = 53;
    const int trials = 150;
    double rad[NGAPS];

    for (int g = 0; g < NGAPS; g++) {
        double D = STRESS_GAPS[g];
        rad[g] = arb_worst_radius_at_gap(D, trials, prec);
        /* the ball widens ~ 2^{-prec}/Delta, bounded by C_arb * that unit. */
        double unit = exp2(-(double)prec) / D;
        RAC_CHECK_MSG(rad[g] < RAC_STRESS_CARB * unit,
                      "arb: ball radius %.3e at Delta=%.3e exceeds C_arb*2^{-prec}/Delta "
                      "= %.3e", rad[g], D, RAC_STRESS_CARB * unit);
    }

    /* the widening is REAL ~1/Delta: radius at the smallest gap >> at Delta=1 (a
     * fixed-precision ball with NO 1/Delta conditioning would stay ~constant). */
    double widen = rad[NGAPS - 1] / rad[0];
    RAC_CHECK_MSG(widen > 1e5,
                  "arb: ball radius widened only %.3ex over the sweep (1/Delta "
                  "widening absent)", widen);

    printf("  arb radius: %.2e (Delta=1) -> %.2e (Delta=%.2e); widening %.1ex\n",
           rad[0], rad[NGAPS - 1], STRESS_GAPS[NGAPS - 1], widen);
}

/* ---- test 4: sub-envelope fail-loud (CLAUDE.md Rule 4, watchdog) ---------- */

/* CHILD: pinch by a DEGENERATE pivot Delta(A) = 0 — the extreme below-envelope case.
 * rac_2x2_pinch_d requests Pi from rac_2x2_herm_eig_d, which asserts Delta(A) > 0
 * (paper/FINDINGS.md §C1) and aborts. This is THE ROUTINE failing loud, not a
 * silent divide-by-near-zero. */
static void child_degenerate_pinch(void)
{
    const double _Complex Adeg[4] = {0.5, 0, 0, 0.5}; /* (1/2) I : Delta = 0 */
    const double _Complex B[4] = {0, 1, 1, 0};        /* X : a non-commuting probe */
    double _Complex P[4];
    rac_2x2_pinch_d(P, Adeg, B);   /* must abort (Delta(A) = 0) */
    (void) P;
}

/* CHILD: ask the corpus pivot generator for a g = 0 (sub-envelope, degenerate) gap;
 * rac_adv_small_gap asserts g > 0 and aborts — the generator refuses to construct a
 * pivot the pinch routine could not handle. */
static void child_subenvelope_generate(void)
{
    double _Complex A[4];
    rac_adv_small_gap(A, 0.0);     /* must abort (g must be > 0) */
    (void) A;
}

static void test_subenvelope_failloud(void)
{
    /* the routine aborts on Delta = 0 (the limit of the sub-envelope sweep). */
    rac_watchdog_assert_failloud(child_degenerate_pinch, 20,
                                 "rac_2x2_pinch_d(degenerate)",
                                 "Delta(A) > 0");
    /* and the corpus generator refuses a sub-envelope (g <= 0) gap. */
    rac_watchdog_assert_failloud(child_subenvelope_generate, 20,
                                 "rac_adv_small_gap(g=0)",
                                 "g (the gap) must be > 0");
    printf("  sub-envelope: degenerate pinch and g=0 generator both FAIL LOUD "
           "(SIGABRT, right reason)\n");
}

int main(void)
{
    srand(20260616u);
    printf("test_pinch_conditioning_stress: thm:pinch §C7 scaling sweep "
           "(>= %d decades of Delta)\n", NGAPS - 1);
    test_double_residual_sweep();
    test_channel_isolation();
    test_arb_ball_widening();
    test_subenvelope_failloud();
    printf("test_pinch_conditioning_stress: all assertions passed\n");
    rac_test_report("test_pinch_conditioning_stress");
    return 0;
}
