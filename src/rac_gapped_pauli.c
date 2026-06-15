/* rac_gapped_pauli.c — double-path (s,eta)-gapped / (r,eta)-gapped DECISION on a
 * 2-qubit Hermitian operator (Layer "rac-iu1.7"). Realizes def:gapped-pauli-decomp
 * (main.tex:1470-1477). The arb (certified) path lives in rac_gapped_pauli_arb.c
 * so each file stays under the ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * DEFINITION (def:gapped-pauli-decomp, main.tex:1470-1477, VERBATIM in the header).
 * h_{s,r} in Herm(H_s (x) H_r) is (s, eta)-gapped iff some local component
 * A_s^(alpha) of h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha) (main.tex:1473) is
 * eta-gapped, i.e. there is an alpha* with Delta(A_s^(alpha*)) >= eta
 * (main.tex:1475). Equivalently max_{alpha=0..3} Delta(A_s^(alpha)) >= eta.
 *
 * REALIZATION (CLAUDE.md Law 2). The four A_s^(alpha) come from the FROZEN
 * rac_local_pauli_decompose_d (algebra-fact-pauli-decomposition, main.tex:1437);
 * each Delta(A_s^(alpha)) from rac_2x2_gap_d (main.tex:983-985). We take the max
 * over alpha and compare against eta. The (r, eta)-gapped property uses Paulis on
 * s, h = sum_alpha sigma_s^(alpha) (x) B_r^(alpha); we get {B_r^(alpha)} by
 * SWAPPING h's two tensor factors and reusing the SAME s-decomposition (the swap
 * exchanges the high/low qubit index, turning "components on r" into "components
 * on s of the swapped operator").
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): assert h Hermitian (def is on Herm); then the
 * components A_s^(alpha) are Hermitian (main.tex:1442) and rac_2x2_gap_d's own
 * Hermiticity assert holds — a cross-check, not a free pass.
 */
#include "rac/rac_gapped_pauli.h"

#include <assert.h>
#include <complex.h>
#include <math.h>

#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"

/* tolerance for the Hermiticity invariant on the 4x4 input, scaled by the largest
 * entry magnitude (mirrors rac_qubit2x2.c's RAC_HERM_TOL convention). */
#define RAC_HERM_TOL 1e-9

static void assert_hermitian16(const double _Complex h[16])
{
    double scale = 0.0;
    for (int k = 0; k < 16; k++) {
        double v = cabs(h[k]);
        if (v > scale) scale = v;
    }
    double tol = RAC_HERM_TOL * (scale > 1.0 ? scale : 1.0);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            assert(cabs(h[i * 4 + j] - conj(h[j * 4 + i])) <= tol &&
                   "rac_gapped_pauli: h not Hermitian");
}

/* Swap the two tensor factors of a 4x4 row-major 2-qubit operator (qubit s <-> r):
 * out[(2 i_r + i_s)*4 + (2 j_r + j_s)] = h[(2 i_s + i_r)*4 + (2 j_s + j_r)].
 * So the "s-components of out" are exactly the r-components {B_r^(alpha)} of h. */
static void swap_factors16(double _Complex out[16], const double _Complex h[16])
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++)
                    out[(2 * ir + is) * 4 + (2 * jr + js)] =
                        h[(2 * is + ir) * 4 + (2 * js + jr)];
}

/* Core: g* = max_alpha Delta(component_alpha) over the four s-components of `h4`,
 * with argmax. The caller passes the (possibly swapped) operator. */
static int gapped_core(const double _Complex h4[16], double eta,
                       double *max_gap, int *argmax)
{
    double _Complex As[4][4];
    rac_local_pauli_decompose_d(As, h4);   /* algebra-fact-pauli-decomposition */

    double best = -1.0;   /* gaps are >= 0, so any real gap wins the seed */
    int best_a = 0;
    for (int a = 0; a < 4; a++) {
        double g = rac_2x2_gap_d(As[a]);   /* Delta(A_s^(a)) (main.tex:983-985) */
        if (g > best) { best = g; best_a = a; }
    }
    if (max_gap) *max_gap = best;
    if (argmax) *argmax = best_a;
    return best >= eta ? 1 : 0;   /* (s, eta)-gapped <=> g* >= eta (main.tex:1475) */
}

int rac_2x2_s_gapped_d(const double _Complex h[16], double eta,
                       double *max_gap, int *argmax)
{
    assert_hermitian16(h);
    return gapped_core(h, eta, max_gap, argmax);
}

int rac_2x2_r_gapped_d(const double _Complex h[16], double eta,
                       double *max_gap, int *argmax)
{
    assert_hermitian16(h);
    double _Complex hsw[16];
    swap_factors16(hsw, h);       /* s<->r: s-components of hsw == B_r^(alpha) */
    return gapped_core(hsw, eta, max_gap, argmax);
}
