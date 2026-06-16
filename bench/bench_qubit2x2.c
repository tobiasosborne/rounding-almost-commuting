/* bench_qubit2x2.c — double vs arb timings for the Layer-0/1 hot primitives
 * (bead rac-3md.4). These are the LEAVES every later core reduces to: the 2x2
 * Hermitian spectral primitive (rac_qubit2x2.h), pinching (rac_pinch.h), and
 * snapping (rac_snap.h). They are called O(m) times per thm:transforming-
 * hamiltonian run (one per Hamiltonian term, two snapping rounds), so their
 * per-op cost sets the pipeline's hot-loop floor. Performance is a first-class
 * audition gate (CLAUDE.md Law 4); these BENCH lines are the baseline against
 * which any future route (e.g. zheev instead of the closed form, a fused
 * pinch+snap) is measured.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096). The primitives realize:
 *  - 2x2 Hermitian eigendecomposition + min-eigenspace projector Pi
 *    "A = lambda_1 Pi + lambda_2 (I - Pi)" (main.tex:980); the gap
 *    "Delta(A) := |lambda_1 - lambda_2|" (main.tex:983); the Hermitian operator
 *    norm max(|lambda_min|,|lambda_max|) (main.tex:970-973, 1364-1366).
 *  - pinching P_A(B) = Pi B Pi + (I-Pi) B (I-Pi) (def:pinching-operator,
 *    main.tex:1213-1214).
 *  - snapping S(B) = lambda_max(B) I (def:snapping-operator, main.tex:1322).
 *
 * THE MEASUREMENT (AIC's central PROFILING.md finding, carried forward). For
 * each primitive that exists in both number paths we time the double path
 * (suffix _d, the fast prec=53 anchor) AGAINST the arb path (suffix _arb, the
 * certified-but-slower FLINT enclosure at prec=53). The arb/double ns/op RATIO
 * is the per-primitive cost of certification — the single number the audition
 * cares about. The double path runs at a HIGH iteration count; the arb path at
 * a LOWER one (it is ~10^2-10^3x slower, so fewer iterations still dominate the
 * timer granularity). Concrete numbers only, no adjectives (CLAUDE.md Rule 12).
 *
 * THE FIXTURE. A FIXED, well-gapped Hermitian pivot A (a large distinct diagonal
 * a=2, d=-1 plus a generic complex off-diagonal b = 0.3 + 0.4i, so
 * Delta(A) = sqrt(9 + 4*0.25) = sqrt(10) ~ 3.16, far above the pinch operating
 * envelope sqrt(DBL_EPSILON) ~ 1.5e-8 of rac_pinch.h) and a generic, NON-
 * Hermitian B for pinching (pinch acts on a general 2x2). Snapping needs a
 * Hermitian argument, so it snaps A. All inputs built once; the acb mirrors come
 * from rac_2x2_d_to_acb_mat (rac_qubit2x2.h), the exact double->acb bridge.
 *
 * ACCEPTANCE (asserted, fail-loud — CLAUDE.md Rule 4/5: "runs without errors" is
 * NOT a passing bench). For each primitive present in both paths the printed
 * arb/double ns/op ratio must be FINITE and > 1 (arb is the certified, slower
 * path). A ratio <= 1, NaN, or Inf aborts non-zero. The double-only primitives
 * (gap, Hermitian op-norm) are timed for the baseline but have no arb pair here,
 * so they carry no ratio assertion.
 *
 * Compile with _POSIX_C_SOURCE for clock_gettime under -std=c11 (the bench
 * CMakeLists passes -D_POSIX_C_SOURCE=200809L).
 */
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>

#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac_bench.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_pinch.h"
#include "rac/rac_snap.h"

/* Captured-timing variant of RAC_BENCH: runs `body` n times, prints the same
 * greppable "BENCH <name> ..." line, and STORES ns/op into `out` so the caller
 * can form the arb/double ratio and assert on it. Kept local to this bench (not
 * in rac_bench.h) because only the double-vs-arb audition needs the value back;
 * rac_bench.h stays minimal (CLAUDE.md "no over-build"). Same CLOCK_MONOTONIC
 * bracketing and BENCH line format as the RAC_BENCH macro. */
#define BENCH_CAPTURE(name, n, out, body)                                     \
    do {                                                                      \
        const long _bn = (long) (n);                                          \
        struct timespec _bt0, _bt1;                                           \
        clock_gettime(CLOCK_MONOTONIC, &_bt0);                                \
        for (long _bi = 0; _bi < _bn; _bi++) { body; }                        \
        clock_gettime(CLOCK_MONOTONIC, &_bt1);                                \
        double _bsec = rac_bench_elapsed(&_bt0, &_bt1);                       \
        double _bnsop = (_bn > 0) ? (_bsec * 1e9 / (double) _bn) : (0.0/0.0); \
        double _bops = (_bsec > 0) ? ((double) _bn / _bsec) : (0.0/0.0);      \
        printf("BENCH %s n=%ld ns/op=%.3f ops/s=%.3f\n",                      \
               (name), _bn, _bnsop, _bops);                                   \
        (out) = _bnsop;                                                       \
    } while (0)

/* Assert arb is the certified, slower path: ratio = arb_nsop / double_nsop must
 * be finite and > 1, else fail loud (Rule 4). Prints the ratio line. */
static void assert_arb_slower(const char *prim, double d_nsop, double a_nsop)
{
    double ratio = a_nsop / d_nsop;
    printf("RATIO %s arb/double=%.2f\n", prim, ratio);
    assert(isfinite(ratio) && "arb/double ratio must be finite");
    assert(ratio > 1.0 && "arb path must be slower than the double path");
}

int main(void)
{
    const slong prec = 53;

    /* High iteration count for the double path, lower for the ~10^2-10^3x slower
     * arb path; both keep the measured loop above timer granularity. */
    const long iters_d = 2000000;
    const long iters_a = 20000;

    /* Fixed, well-gapped Hermitian pivot A: a=2, d=-1, b=0.3+0.4i, row-major
     * [A00,A01,A10,A11] with A10 = conj(A01) (rac.h storage). Delta(A)=sqrt(10). */
    const double _Complex A[4] = { 2.0, 0.3 + 0.4 * I, 0.3 - 0.4 * I, -1.0 };
    /* Generic NON-Hermitian B for pinching (P_A acts on a general 2x2). */
    const double _Complex B[4] = { 0.7, 1.1 - 0.2 * I, 0.5 + 0.9 * I, -0.3 };

    /* Sanity: the gap must clear the pinch operating envelope so the closed-form
     * projector is accurate (rac_pinch.h: Delta >> sqrt(DBL_EPSILON) ~ 1.5e-8). */
    double gap = rac_2x2_gap_d(A);
    assert(gap > 1e-6 && "fixture pivot must be well gapped");

    /* acb mirrors (exact, zero-radius), built once via the rac_qubit2x2 bridge. */
    acb_mat_t Aacb, Bacb, Pi_acb, out_acb;
    acb_mat_init(Aacb, 2, 2);
    acb_mat_init(Bacb, 2, 2);
    acb_mat_init(Pi_acb, 2, 2);
    acb_mat_init(out_acb, 2, 2);
    rac_2x2_d_to_acb_mat(Aacb, A);
    rac_2x2_d_to_acb_mat(Bacb, B);

    arb_t lmin_a, lmax_a;
    arb_init(lmin_a);
    arb_init(lmax_a);

    /* double-path scratch outputs. */
    double lmin_d, lmax_d;
    double _Complex Pi_d[4], out_d[4];

    /* Warm up every primitive (page-in, branch predictor) outside the timers. */
    rac_2x2_herm_eig_d(A, &lmin_d, &lmax_d, Pi_d);
    (void) rac_2x2_gap_d(A);
    (void) rac_2x2_opnorm_herm_d(A);
    rac_2x2_pinch_d(out_d, A, B);
    (void) rac_2x2_snap_d(out_d, A);
    rac_2x2_herm_eig_arb(lmin_a, lmax_a, Pi_acb, Aacb, prec);
    rac_2x2_pinch_arb(out_acb, Aacb, Bacb, prec);
    rac_2x2_snap_arb(out_acb, Aacb, prec);

    double d_eig, a_eig, d_pinch, a_pinch, d_snap, a_snap, d_gap, d_opn;

    /* --- eig (with Pi_min): the 2x2 Hermitian spectral leaf ----------------- */
    BENCH_CAPTURE("rac_2x2_herm_eig_d", iters_d, d_eig,
                  rac_2x2_herm_eig_d(A, &lmin_d, &lmax_d, Pi_d));
    BENCH_CAPTURE("rac_2x2_herm_eig_arb53", iters_a, a_eig,
                  rac_2x2_herm_eig_arb(lmin_a, lmax_a, Pi_acb, Aacb, prec));

    /* --- gap and Hermitian op-norm (double-only here; baseline only) -------- */
    BENCH_CAPTURE("rac_2x2_gap_d", iters_d, d_gap, (void) rac_2x2_gap_d(A));
    BENCH_CAPTURE("rac_2x2_opnorm_herm_d", iters_d, d_opn,
                  (void) rac_2x2_opnorm_herm_d(A));

    /* --- pinch P_A(B) ------------------------------------------------------- */
    BENCH_CAPTURE("rac_2x2_pinch_d", iters_d, d_pinch,
                  rac_2x2_pinch_d(out_d, A, B));
    BENCH_CAPTURE("rac_2x2_pinch_arb53", iters_a, a_pinch,
                  rac_2x2_pinch_arb(out_acb, Aacb, Bacb, prec));

    /* --- snap S(A) = lambda_max(A) I ---------------------------------------- */
    BENCH_CAPTURE("rac_2x2_snap_d", iters_d, d_snap,
                  (void) rac_2x2_snap_d(out_d, A));
    BENCH_CAPTURE("rac_2x2_snap_arb53", iters_a, a_snap,
                  rac_2x2_snap_arb(out_acb, Aacb, prec));

    /* Silence unused-warning for the double-only baselines (no arb pair). */
    (void) d_gap;
    (void) d_opn;

    /* Acceptance: each paired primitive's arb/double ratio is finite and > 1. */
    assert_arb_slower("herm_eig", d_eig, a_eig);
    assert_arb_slower("pinch", d_pinch, a_pinch);
    assert_arb_slower("snap", d_snap, a_snap);

    arb_clear(lmax_a);
    arb_clear(lmin_a);
    acb_mat_clear(out_acb);
    acb_mat_clear(Pi_acb);
    acb_mat_clear(Bacb);
    acb_mat_clear(Aacb);
    return 0;
}
