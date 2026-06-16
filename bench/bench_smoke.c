/* bench_smoke.c — one harness-proof benchmark (bead rac-3md.3, mirrors the
 * sibling ../almost-idempotent-channels/bench/bench_smoke.c).
 *
 * Proves the benchmark harness works end to end by timing a small REAL rac op:
 * the FROZEN Layer-0 closed-form 2x2 Hermitian eigendecomposition
 * rac_2x2_herm_eig_d (eigenvalues + min-eigenspace projector) at the double-path
 * prec=53 anchor. This is not a math result — it carries no paper provenance —
 * it exists so `make bench` produces an actual measurement and the RAC_BENCH
 * line format is real, not hypothetical, and so the rac-3md.2 CMake wiring
 * (RAC_BUILD_BENCH guard + `bench` CTest label + TIMEOUT 300) has a target to
 * compile, register, and run.
 *
 * Real later benchmarks (gap-or-snap branch costs, closed-form 2x2 vs zheev,
 * pinch/snap per-term timings) will follow this exact shape: set up the input
 * once, warm up, then call RAC_BENCH on the hot loop. Output is one greppable
 * BENCH line (CLAUDE.md Rule 12: concrete numbers, no adjectives).
 *
 * Fixed input. A is a deterministic, hand-chosen 2x2 Hermitian (row-major
 * [A00,A01,A10,A11]) that is FAR from degenerate so rac_2x2_herm_eig_d's
 * Delta(A) > 0 projector precondition (CLAUDE.md Rule 4, paper/FINDINGS.md §C1)
 * holds with margin and the same gapped branch fires every iteration:
 *     A = [[ 2,  1-i], [1+i, -1]],
 *   a = 2, d = -1, b = 1-i -> |b|^2 = 2, so the gap is
 *     Delta(A) = sqrt((a-d)^2 + 4|b|^2) = sqrt(9 + 8) = sqrt(17) ~= 4.123,
 *   which dwarfs sqrt(DBL_EPSILON) ~= 1.49e-8 (the gapped/degenerate decision is
 *   nowhere near the threshold). n = 1e6 keeps the per-op cost well above
 *   CLOCK_MONOTONIC's ~1-100ns granularity (rac_bench.h caller contract).
 */
#include <complex.h>

#include "rac/rac_qubit2x2.h"

#include "rac_bench.h"

int main(void)
{
    const long n = 1000000; /* 1e6: per-op cost >> timer granularity */

    /* A = [[2, 1-i],[1+i, -1]], row-major. Hermitian (A01 == conj(A10)),
     * Delta(A) = sqrt(17) ~= 4.123 >> sqrt(DBL_EPSILON). */
    const double _Complex A[4] = {
        2.0 + 0.0 * I, 1.0 - 1.0 * I,
        1.0 + 1.0 * I, -1.0 + 0.0 * I,
    };

    /* Outputs of the measured op. Kept live across iterations so the compiler
     * cannot hoist the call out of the loop. */
    double lmin = 0.0, lmax = 0.0;
    double _Complex Pi[4] = { 0 };

    /* Warm up (page-in, branch predictor) outside the measured loop. */
    rac_2x2_herm_eig_d(A, &lmin, &lmax, Pi);

    RAC_BENCH("rac_2x2_herm_eig_d_p53", n,
              rac_2x2_herm_eig_d(A, &lmin, &lmax, Pi));

    /* Consume the results so -O2 cannot dead-code-eliminate the loop body.
     * lmin = (1 - sqrt(17))/2 ~= -1.56, lmax = (1 + sqrt(17))/2 ~= 2.56. */
    if (!(lmax > lmin) || Pi[0] == 0.0) {
        printf("bench_smoke: unexpected eig result (lmin=%g lmax=%g)\n",
               lmin, lmax);
        return 1;
    }
    return 0;
}
