/* bench_opnorm.c — head-to-head double(LAPACKE_zheev) vs arb@prec=53 for the
 * heaviest dense op in rac, the Hermitian operator norm (bead rac-3md.5). The
 * direct analogue of the sibling's flagship bench/bench_latd.c. Performance is a
 * first-class audition gate (CLAUDE.md Law 4): these BENCH lines are the SPEED
 * dimension of the double-vs-arb Pareto comparison. The OTHER dimensions
 * (certification: arb yes / double no; degeneracy: both paths handle it, the arb
 * path via the global-enclosure route, not the simple-eig route) are properties,
 * not timings, and live in tests/test_opnxn.c and tests/test_op4x4.c — not here.
 *
 * WHY THIS OP. rac_opnxn_opnorm_herm_d/_arb (||H|| = max_i |lambda_i(H)| for an
 * n x n Hermitian H, main.tex:970-973, 1364-1366) is the densest primitive in
 * the library: the 8x8 (3-qubit) case drives the i*C commutator op-norm in
 * thm:comm-propagates-down (main.tex:1534) and the per-pair commutator scan in
 * rac_round_max_pair_comm_d. The 4x4 special case rac_op4x4_opnorm_herm_d/_arb
 * (2-qubit; fact:op-norm-ptrace main.tex:1055, lem:opnorm-orthog-components
 * main.tex:1483) is the frozen oracle the general-n arb path is validated
 * against, so it is benched at n=4 and ALSO used here as the in-bench cross-check.
 *
 * NUMBER PATHS (CLAUDE.md "Implementation stack"). double path = LAPACKE_zheev
 * (eigenvalues only); arb path = acb_mat_approx_eig_qr seed +
 * acb_mat_eig_global_enclosure certification (the route that never aborts on a
 * degenerate spectrum). At prec=53 the arb ball must contain the double value;
 * the timing gap between the two is what sets the certification budget. The
 * sibling (bench_latd.c) measured the arb/double op-norm ratio widening from
 * ~58x (n=4) to ~149x (n=32); rac's table is unknown and load-bearing.
 *
 * INPUT. A Hermitian matrix with a WELL-SEPARATED spectrum (distinct dominant
 * integer diagonal + small conjugate-symmetric off-diagonals), exactly as
 * bench_latd.c builds it. Separation lets the arb global-enclosure isolate at
 * prec=53 so the timing reflects the converged path, not a precision-starved
 * retry. The double-path row-major buffer is built from the acb input ONCE
 * outside the timed loop (it is part of neither solver's cost), mirroring
 * bench_latd.c's aic_latd_from_acb_mat conversion.
 *
 * Sizes n = 2, 4, 8, 16, 32. Concrete numbers only, no adjectives (Rule 12).
 */
#include <assert.h>
#include <complex.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac_bench.h"
#include "rac/rac_op4x4.h"
#include "rac/rac_opnxn.h"

/* n x n Hermitian, well-separated spectrum: diagonal 10*(i+1), small generic
 * conjugate-symmetric off-diagonals (identical recipe to bench_latd.c). */
static void build_herm(acb_mat_t H, slong n)
{
    for (slong i = 0; i < n; i++) {
        acb_set_si(acb_mat_entry(H, i, i), 10 * (i + 1));
        for (slong j = i + 1; j < n; j++) {
            slong re = (i + 2 * j) % 5 - 2;
            slong im = (3 * i + j) % 5 - 2;
            acb_set_si_si(acb_mat_entry(H, i, j), re, im);
            acb_set_si_si(acb_mat_entry(H, j, i), re, -im);
        }
    }
}

/* acb_mat midpoints -> row-major double _Complex buffer (the _d path's storage
 * convention, rac.h). Done ONCE per size outside the timed loop; not part of
 * either solver. Mirrors aic_latd_from_acb_mat (the sibling has the helper in a
 * core; rac has none, so it is inlined here, the same as tests/test_opnxn.c). */
static void acb_mat_to_d(double _Complex *Hd, const acb_mat_t H, slong n)
{
    for (slong i = 0; i < n; i++)
        for (slong j = 0; j < n; j++) {
            const acb_struct *z = acb_mat_entry(H, i, j);
            double re = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
            double im = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
            Hd[i * (int) n + j] = re + im * I;
        }
}

/* Run one size: warm up both paths, then bench double vs arb@53. Returns the
 * double/arb ns/op ratio for the across-size monotonicity check (the larger the
 * matrix, the heavier the certified path relative to LAPACKE). */
static double bench_size(slong n, long iters)
{
    const slong prec = 53;
    char name[80];

    acb_mat_t H;
    acb_mat_init(H, n, n);
    build_herm(H, n);

    /* double-path input: convert once (cost of neither solver). */
    double _Complex *Hd = malloc((size_t) (n * n) * sizeof(double _Complex));
    acb_mat_to_d(Hd, H, n);

    /* arb-path output ball. */
    arb_t op_arb;
    arb_init(op_arb);

    /* Warm up both paths outside the timers (page-in, converge the QR seed). */
    double op_d = rac_opnxn_opnorm_herm_d(Hd, (int) n);
    rac_opnxn_opnorm_herm_arb(op_arb, H, prec);

    /* The arb ball must contain the double value at prec=53 (sanity: the two
     * paths agree on the well-separated spectrum, else the timings are of two
     * different computations). Fail loud (Rule 4 / 5: not "runs without errors"). */
    {
        arf_t y;
        arf_init(y);
        arf_set_d(y, op_d);
        assert(arb_contains_arf(op_arb, y) &&
               "bench_opnorm: arb ball does not contain the double op-norm");
        arf_clear(y);
    }

    /* measure: rac_opnxn double vs arb@53. */
    double t_d, t_a;
    {
        struct timespec _t0, _t1;
        clock_gettime(CLOCK_MONOTONIC, &_t0);
        for (long k = 0; k < iters; k++)
            op_d = rac_opnxn_opnorm_herm_d(Hd, (int) n);
        clock_gettime(CLOCK_MONOTONIC, &_t1);
        t_d = rac_bench_elapsed(&_t0, &_t1) * 1e9 / (double) iters;
    }
    snprintf(name, sizeof name, "opnorm_double_n%ld", (long) n);
    printf("BENCH %s n=%ld ns/op=%.3f ops/s=%.3f\n",
           name, iters, t_d, (t_d > 0) ? 1e9 / t_d : (0.0 / 0.0));

    {
        struct timespec _t0, _t1;
        clock_gettime(CLOCK_MONOTONIC, &_t0);
        for (long k = 0; k < iters; k++)
            rac_opnxn_opnorm_herm_arb(op_arb, H, prec);
        clock_gettime(CLOCK_MONOTONIC, &_t1);
        t_a = rac_bench_elapsed(&_t0, &_t1) * 1e9 / (double) iters;
    }
    snprintf(name, sizeof name, "opnorm_arb53_n%ld", (long) n);
    printf("BENCH %s n=%ld ns/op=%.3f ops/s=%.3f\n",
           name, iters, t_a, (t_a > 0) ? 1e9 / t_a : (0.0 / 0.0));

    /* The double/arb ns/op ratio: how many times slower the certified path is at
     * this size. Reported as its own greppable line (Rule 12: concrete number). */
    double ratio = (t_d > 0) ? t_a / t_d : (0.0 / 0.0);
    printf("BENCH opnorm_arb_over_double_n%ld n=%ld ratio=%.3f\n",
           (long) n, iters, ratio);

    /* n=4 ORACLE CROSS-CHECK: the general-n arb path must agree with the frozen
     * 4x4 primitive rac_op4x4_opnorm_herm_arb on the SAME input. arb_overlaps is
     * the certified-ball oracle used in tests/test_opnxn.c:126. */
    if (n == 4) {
        arb_t op4;
        arb_init(op4);
        rac_op4x4_opnorm_herm_arb(op4, H, prec);
        assert(arb_overlaps(op_arb, op4) &&
               "bench_opnorm: n=4 opnxn arb ball disjoint from rac_op4x4 oracle");
        arb_clear(op4);
    }

    arb_clear(op_arb);
    free(Hd);
    acb_mat_clear(H);
    return ratio;
}

/* Precision sweep at a FIXED size: time the certified arb op-norm at
 * prec = 53, 128, 256, 512 (the rac analogue of the sibling PROFILING.md §3c
 * "opnorm n=16, 1 thread" table). prec is the central arb-path cost knob — the
 * arb path is BLAS-independent (pure FLINT ball arithmetic over GMP/MPFR limbs),
 * so its cost is set by mantissa width, not the dimension constant. Two greppable
 * facts per rung: the ns/op (cost climbs with prec) AND the ball radius of the
 * result (mag_get_d(arb_radref), the certified tightness — it must SHRINK as prec
 * grows, the bound-is-the-spec invariant of CLAUDE.md Law 3). n=16 is the largest
 * size where 600 iterations at prec=512 stays well under the per-loop budget. */
static void bench_precision_sweep(slong n, long iters)
{
    acb_mat_t H;
    acb_mat_init(H, n, n);
    build_herm(H, n);

    arb_t op_arb;
    arb_init(op_arb);

    const slong precs[] = { 53, 128, 256, 512 };
    const int np = (int) (sizeof precs / sizeof precs[0]);
    double nsop[4];
    double rad[4];

    for (int p = 0; p < np; p++) {
        slong prec = precs[p];
        /* warm up at this prec (page-in, converge the QR seed) outside the timer. */
        rac_opnxn_opnorm_herm_arb(op_arb, H, prec);
        rad[p] = mag_get_d(arb_radref(op_arb));

        struct timespec _t0, _t1;
        clock_gettime(CLOCK_MONOTONIC, &_t0);
        for (long k = 0; k < iters; k++)
            rac_opnxn_opnorm_herm_arb(op_arb, H, prec);
        clock_gettime(CLOCK_MONOTONIC, &_t1);
        nsop[p] = rac_bench_elapsed(&_t0, &_t1) * 1e9 / (double) iters;

        printf("BENCH opnorm_arb_prec%ld_n%ld n=%ld ns/op=%.3f rad=%.3e\n",
               (long) prec, (long) n, iters, nsop[p], rad[p]);
    }

    /* ACCEPTANCE (Rule 4/5): cost is monotone in precision (prec=512 strictly
     * dearer than prec=53) AND the certified ball is monotone TIGHTER (the
     * prec=512 radius is strictly below the prec=53 radius). Endpoints only —
     * single-machine timings jitter — and after the BENCH lines are printed. */
    printf("BENCH opnorm_prec_sweep_n%ld low_p%ld=%.3fns/%.3e high_p%ld=%.3fns/%.3e\n",
           (long) n, (long) precs[0], nsop[0], rad[0],
           (long) precs[np - 1], nsop[np - 1], rad[np - 1]);
    assert(nsop[np - 1] > nsop[0] &&
           "bench_opnorm: arb op-norm cost did not grow from prec=53 to prec=512");
    assert(rad[np - 1] < rad[0] &&
           "bench_opnorm: certified ball did not tighten from prec=53 to prec=512");

    arb_clear(op_arb);
    acb_mat_clear(H);
}

int main(void)
{
    /* iteration counts shrink with n so each measured loop stays sub-second; the
     * arb side dominates wall time, so the counts are sized for it (as in
     * bench_latd.c). */
    struct { slong n; long iters; } sizes[] = {
        { 2, 20000 }, { 4, 8000 }, { 8, 3000 }, { 16, 800 }, { 32, 200 },
    };
    const int ns = (int) (sizeof sizes / sizeof sizes[0]);

    double ratio[8];
    for (int s = 0; s < ns; s++)
        ratio[s] = bench_size(sizes[s].n, sizes[s].iters);

    /* Precision sweep at n=16 (the sibling's chosen sweep size): ns/op and
     * certified ball radius at prec=53/128/256/512. 600 iters keeps prec=512
     * (the dearest rung) sub-second. */
    bench_precision_sweep(16, 600);

    /* ACCEPTANCE: the certified-path penalty grows with n (the AIC table widened
     * 58x -> 149x; rac's is unknown but the trend is the load-bearing fact for
     * the certification budget). Assert the ratio at the largest size strictly
     * exceeds the ratio at the smallest. Single-machine timings jitter, so we
     * compare only the endpoints, not every adjacent pair, and only after the
     * BENCH lines are already printed (so a jitter-induced abort still leaves the
     * numbers on stdout for inspection). Fail loud (Rule 4/5). */
    printf("BENCH opnorm_ratio_growth n=%d small_n%ld=%.3f large_n%ld=%.3f\n",
           ns, (long) sizes[0].n, ratio[0],
           (long) sizes[ns - 1].n, ratio[ns - 1]);
    assert(ratio[ns - 1] > ratio[0] &&
           "bench_opnorm: arb/double ratio did not grow from smallest to "
           "largest n (certified-path penalty should widen with dimension)");

    return 0;
}
