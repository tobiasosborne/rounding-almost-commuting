/* bench_pauli.c — timings for the per-term LOCAL Pauli decompose/recompose
 * bridge (bead rac-3md.6), mirroring the sibling
 * ../almost-idempotent-channels/bench/bench_mat.c.
 *
 * WHAT THIS MEASURES. rac_local_pauli_decompose_{d,arb} and
 * rac_local_pauli_recompose_{d,arb} (include/rac/rac_pauli.h, realizing
 * algebra-fact-pauli-decomposition main.tex:1437-1467) are the per-term
 * linear-algebra bridge invoked inside rac_double_cheese and rac_gapped_pauli
 * on EVERY 2-local term, so their cost is O(m)-multiplied across an m-term
 * Hamiltonian. These BENCH lines are the fixed-cost baseline for that bridge.
 *
 * WHY IT IS A CLEAN BASELINE. Unlike the gap-or-snap path (bench_mat.c's
 * eig/opnorm), these are EXACT linear maps with no degeneracy branch and no
 * spectral precondition (rac_pauli.h docstring: "no degeneracy branch"). There
 * is no precision-starved retry, no converged-vs-not ambiguity: the timing is
 * the same regardless of input. So the double-vs-arb ratio here isolates pure
 * ball-arithmetic (acb) overhead from the eig cost that dominates bench_mat.c.
 *
 * INPUT. A single fixed 4x4 Hermitian two-qubit term in the |i_s i_r> basis
 * (qubit s = high bit, per the rac_pauli.h STORAGE CONVENTION): the 2-qubit
 * triangle slice h = X (x) |0><0| + (1/100) Z (x) |1><1| of main.tex:826,
 * the same fixture tests/test_pauli.c pins. Measured at prec=53 (the
 * cross-check ladder's low rung, where the arb path must agree with the double
 * path). Concrete numbers only (CLAUDE.md Rule 12).
 *
 * The recompose benches feed each path the components produced by its own
 * decompose (As_d for the double path, As_arb for the arb path), so the timed
 * call sees a representative, non-degenerate input.
 */
#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>

#include "rac_bench.h"
#include "rac/rac_pauli.h"

/* Fixed 4x4 Hermitian fixture h = X (x) |0><0| + (1/100) Z (x) |1><1|, 4x4
 * row-major in the |i_s i_r> basis (qubit s = high bit), per main.tex:826 and
 * the rac_pauli.h tensor-index convention
 *   (P (x) Q)[(2 i_s + i_r)*4 + (2 j_s + j_r)] = P_{i_s j_s} Q_{i_r j_r}. */
static void build_fixture(double _Complex h[16])
{
    const double _Complex X[4]  = {0, 1, 1, 0};
    const double _Complex Z[4]  = {1, 0, 0, -1};
    const double _Complex p0[4] = {1, 0, 0, 0}; /* |0><0| */
    const double _Complex p1[4] = {0, 0, 0, 1}; /* |1><1| */
    for (int k = 0; k < 16; k++) h[k] = 0.0;
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++) {
                    int idx = (2 * is + ir) * 4 + (2 * js + jr);
                    h[idx] += X[is * 2 + js] * p0[ir * 2 + jr];
                    h[idx] += 0.01 * Z[is * 2 + js] * p1[ir * 2 + jr];
                }
}

static void d16_to_acb_mat(acb_mat_t out, const double _Complex h[16])
{
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(h[i * 4 + j]), cimag(h[i * 4 + j]));
}

int main(void)
{
    const slong prec = 53;
    const long n = 1000000; /* decompose/recompose are cheap fixed-cost ops */
    const long n_arb = 200000; /* acb arithmetic is ~10-100x the double path */

    /* ---- double path inputs ---- */
    double _Complex h[16], r[16];
    double _Complex As_d[4][4];
    build_fixture(h);

    /* ---- arb path inputs ---- */
    acb_mat_t H, R, As_arb[4];
    acb_mat_init(H, 4, 4);
    acb_mat_init(R, 4, 4);
    for (int a = 0; a < 4; a++) acb_mat_init(As_arb[a], 2, 2);
    d16_to_acb_mat(H, h);

    /* Warm up every op (page-in, branch predictor) outside the timed loops, and
     * populate the components the recompose benches will consume. */
    rac_local_pauli_decompose_d(As_d, h);
    rac_local_pauli_recompose_d(r, As_d);
    rac_local_pauli_decompose_arb(As_arb, H, prec);
    rac_local_pauli_recompose_arb(R, As_arb, prec);

    /* Paired decompose/recompose, double then arb (CLAUDE.md Rule 12: one
     * greppable BENCH line per op). The double-vs-arb ns/op ratio is the
     * ball-arithmetic overhead on this branch-free fixed-cost bridge. */
    RAC_BENCH("local_pauli_decompose_d_4x4_p53", n,
              rac_local_pauli_decompose_d(As_d, h));
    RAC_BENCH("local_pauli_decompose_arb_4x4_p53", n_arb,
              rac_local_pauli_decompose_arb(As_arb, H, prec));

    RAC_BENCH("local_pauli_recompose_d_4x4_p53", n,
              rac_local_pauli_recompose_d(r, As_d));
    RAC_BENCH("local_pauli_recompose_arb_4x4_p53", n_arb,
              rac_local_pauli_recompose_arb(R, As_arb, prec));

    for (int a = 0; a < 4; a++) acb_mat_clear(As_arb[a]);
    acb_mat_clear(R);
    acb_mat_clear(H);
    return 0;
}
