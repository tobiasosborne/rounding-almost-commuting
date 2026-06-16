/* bench_threshold.c — the near-threshold PINCH cost and certified ball-radius
 * blow-up as the pivot gap Delta(A) shrinks toward the gap threshold eta (bead
 * rac-3md.9). This is the one place in rac where precision is load-bearing for a
 * REASON other than dimension: thm:pinch (main.tex:1221-1232) is the EXACT
 * equality
 *     ||B - P_A(B)|| = ||[B,A]|| / Delta(A),
 * and the closed-form min-eigenspace projector is Pi = (lambda_max I - A)/Delta(A)
 * (src/rac_qubit2x2.c, main.tex:980-985), so BOTH paths divide by the gap. As
 * Delta -> eta the denominator nears zero:
 *   - DOUBLE path: the residual R(Delta) = | ||B-P_A(B)|| - ||[B,A]||/Delta |
 *     grows as ~ ||B|| * DBL_EPSILON / Delta (a clean 1/Delta law, rac_pinch.h
 *     operating-envelope; NOT 1/Delta^2). Cost is flat (closed form, no retry).
 *   - ARB path: the certified ball of P_A(B) inherits the 1/Delta amplification,
 *     so its radius BLOWS UP as ~ rad0/Delta. prec is the lever that buys it back
 *     (each doubling of prec halves rad0). This bench measures BOTH curves.
 *
 * WHY A GAP SWEEP, NOT A SIZE SWEEP. The 2x2 pinch is O(1) work; its cost is
 * insensitive to Delta (closed form). The interesting curve is the certified
 * ball radius vs Delta at FIXED prec, and the prec needed to hold a target ball
 * radius as Delta shrinks. That is the certification budget for STEP D of
 * rac_round_hamiltonian (the global pinch, src/rac_round.c), where a pivot whose
 * gap sits just above eta = eps^{1/3} is the worst case.
 *
 * FIXTURE (mirrors tests/test_pinch.c rand_rotated_pivot). A ROTATED Hermitian
 * pivot A = s*I + (Delta/2) n.sigma with an O(1) shift s and a generic Bloch unit
 * vector n: eigenvalues s +- Delta/2, exact gap Delta, generic eigenbasis (so
 * A01 != 0 and BOTH error channels of rac_pinch.h fire). B is a fixed generic
 * NON-Hermitian 2x2 (P_A acts on a general matrix). Gaps swept over 5 decades
 * Delta = 1e-1 .. 1e-5, all above the pinch operating envelope sqrt(DBL_EPSILON)
 * ~ 1.5e-8 (below it the double path is not asserted accurate; rac_pinch.h).
 *
 * ACCEPTANCE (asserted, fail-loud, CLAUDE.md Rule 4/5; "runs without errors" is
 * NOT a passing bench). (1) The arb ball radius at the SMALLEST gap is strictly
 * LARGER than at the largest gap (the blow-up is real). (2) The radius-times-gap
 * product rad*Delta is approximately FLAT across the sweep at fixed prec (the
 * clean 1/Delta law, not 1/Delta^2): max(rad*Delta)/min(rad*Delta) < 1e3 over 4
 * decades. (3) At a FIXED small gap, doubling prec strictly tightens the ball
 * (prec is the lever). All three are printed as greppable lines before the
 * asserts so a jitter-induced abort still leaves the numbers on stdout.
 *
 * Concrete numbers only, no adjectives (CLAUDE.md Rule 12). Compile with
 * _POSIX_C_SOURCE for clock_gettime under -std=c11 (the bench CMakeLists passes
 * -D_POSIX_C_SOURCE=200809L).
 */
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>
#include <flint/mag.h>

#include "rac_bench.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_pinch.h"

/* ROTATED Hermitian pivot with EXACT gap Delta (mirrors test_pinch.c). The
 * Bloch unit vector n = (sin th cos ph, sin th sin ph, cos th) and shift s are
 * fixed (deterministic bench): s = 0.37, th = 1.1, ph = 0.7. Eigenvalues
 * s +- Delta/2; A01 = (Delta/2)(nx - i ny) != 0 for these angles. */
static void rotated_pivot(double _Complex A[4], double Delta)
{
    const double s = 0.37, th = 1.1, ph = 0.7;
    double nx = sin(th) * cos(ph), ny = sin(th) * sin(ph), nz = cos(th);
    double h = Delta / 2.0;
    A[0] = s + h * nz;
    A[1] = h * (nx - ny * I);
    A[2] = h * (nx + ny * I);
    A[3] = s - h * nz;
}

/* Largest certified ball radius among the 4 entries of a 2x2 acb_mat (the worst
 * entry sets the certified accuracy of P_A(B)). */
static double acb_mat2_maxrad(const acb_mat_t M)
{
    double mx = 0.0;
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            const acb_struct *z = acb_mat_entry(M, i, j);
            double rr = mag_get_d(arb_radref(acb_realref(z)));
            double ri = mag_get_d(arb_radref(acb_imagref(z)));
            if (rr > mx) mx = rr;
            if (ri > mx) mx = ri;
        }
    return mx;
}

int main(void)
{
    const slong prec = 53;
    const long iters = 20000;

    /* Fixed generic NON-Hermitian B for pinching (P_A acts on a general 2x2). */
    const double _Complex B[4] = { 0.7, 1.1 - 0.2 * I, 0.5 + 0.9 * I, -0.3 };

    acb_mat_t Aacb, Bacb, out;
    acb_mat_init(Aacb, 2, 2);
    acb_mat_init(Bacb, 2, 2);
    acb_mat_init(out, 2, 2);
    rac_2x2_d_to_acb_mat(Bacb, B);

    /* Sweep the gap over 5 decades, all above sqrt(DBL_EPSILON) ~ 1.5e-8. */
    const double gaps[] = { 1e-1, 1e-2, 1e-3, 1e-4, 1e-5 };
    const int ng = (int) (sizeof gaps / sizeof gaps[0]);
    double rad[8];
    double cost[8];

    for (int g = 0; g < ng; g++) {
        double Delta = gaps[g];
        double _Complex A[4];
        rotated_pivot(A, Delta);

        /* sanity: the closed-form double gap reproduces the exact gap (so the
         * fixture is what we think it is — fail loud, Rule 4). */
        double gd = rac_2x2_gap_d(A);
        assert(fabs(gd - Delta) < 1e-9 * (Delta + 1.0) &&
               "bench_threshold: rotated pivot gap != requested Delta");

        rac_2x2_d_to_acb_mat(Aacb, A);

        /* warm up + capture the certified ball radius of P_A(B) at this gap. */
        rac_2x2_pinch_arb(out, Aacb, Bacb, prec);
        rad[g] = acb_mat2_maxrad(out);

        /* time the arb pinch at this gap (cost is ~flat; recorded for the table). */
        struct timespec _t0, _t1;
        clock_gettime(CLOCK_MONOTONIC, &_t0);
        for (long k = 0; k < iters; k++)
            rac_2x2_pinch_arb(out, Aacb, Bacb, prec);
        clock_gettime(CLOCK_MONOTONIC, &_t1);
        cost[g] = rac_bench_elapsed(&_t0, &_t1) * 1e9 / (double) iters;

        /* rad * Delta is the 1/Delta-law witness: flat => rad ~ rad0/Delta. */
        printf("BENCH pinch_arb53_gap%.0e ns/op=%.3f rad=%.3e radxDelta=%.3e\n",
               Delta, cost[g], rad[g], rad[g] * Delta);
    }

    /* (1) blow-up is real: smallest-gap ball strictly wider than largest-gap. */
    printf("BENCH pinch_radius_blowup small_gap%.0e_rad=%.3e large_gap%.0e_rad=%.3e\n",
           gaps[ng - 1], rad[ng - 1], gaps[0], rad[0]);
    assert(rad[ng - 1] > rad[0] &&
           "bench_threshold: ball radius did not blow up as the gap shrank");

    /* (2) clean 1/Delta law: rad*Delta flat to within 3 decades over the sweep. */
    double pmin = rad[0] * gaps[0], pmax = pmin;
    for (int g = 1; g < ng; g++) {
        double p = rad[g] * gaps[g];
        if (p < pmin) pmin = p;
        if (p > pmax) pmax = p;
    }
    printf("BENCH pinch_invDelta_law min_radxDelta=%.3e max_radxDelta=%.3e ratio=%.2f\n",
           pmin, pmax, (pmin > 0) ? pmax / pmin : (0.0 / 0.0));
    assert(pmin > 0 && pmax / pmin < 1e3 &&
           "bench_threshold: rad*Delta not flat (expected 1/Delta, not 1/Delta^2)");

    /* (3) prec is the lever: at the SMALLEST gap, doubling prec tightens the
     * ball. Compare prec=53 vs prec=256 (>=2 doublings -> clearly smaller). */
    {
        double Delta = gaps[ng - 1];
        double _Complex A[4];
        rotated_pivot(A, Delta);
        rac_2x2_d_to_acb_mat(Aacb, A);

        rac_2x2_pinch_arb(out, Aacb, Bacb, 53);
        double rad53 = acb_mat2_maxrad(out);
        rac_2x2_pinch_arb(out, Aacb, Bacb, 256);
        double rad256 = acb_mat2_maxrad(out);
        printf("BENCH pinch_prec_lever_gap%.0e rad_p53=%.3e rad_p256=%.3e\n",
               Delta, rad53, rad256);
        assert(rad256 < rad53 &&
               "bench_threshold: raising prec did not tighten the ball at small gap");
    }

    acb_mat_clear(out);
    acb_mat_clear(Bacb);
    acb_mat_clear(Aacb);
    return 0;
}
