/* rac_hamsim.c — double-path of sketch:ham-sim (main.tex:1975), the faster-
 * Hamiltonian-simulation sketch. An APPLICATION layer: it composes THE HEADLINE
 * rounding (rac_round_hamiltonian_d, thm:transforming-hamiltonian) with the FROZEN
 * full-assembly + operator-norm primitives (rac_aclh_assemble_full_d,
 * rac_opnxn_opnorm_herm_d). No new linear algebra. DEPTH: SKETCH / LIGHT — the
 * simulation circuit itself (Low-Wiebe) is EXTERNAL; this file realizes the
 * CERTIFIABLE decomposition H = Hat-H + Delta and its two operator-norm bounds.
 *
 * GROUND TRUTH (main.tex:1977-1989, VERBATIM core):
 *   "H = H' + Delta, where H' is a commuting Hamiltonian with ||H'|| := alpha_A
 *    <= m, and Delta is a local Hamiltonian with ||Delta|| := alpha_B <=
 *    216 m eps^{1/6} ... gate complexity ~O(m(T_block + m) eps^{1/6} t) ...
 *    scales in the norm of Delta and the commutator error, rather than in the
 *    total norm of the Hamiltonian."
 *
 * REALIZATION (see rac_hamsim.h for the full literate account).
 *   1. Hhat <- rac_round_hamiltonian_d(H, eps)         (THE HEADLINE; exact comm.)
 *   2. Delta_I := h_I - hat_h_I per term                (EXACT subtraction)
 *   3. alpha_A = ||Hat-H_full||, alpha_B = ||Delta_full|| via the FROZEN op-norm on
 *      the assembled 2^n Hermitians; decomp_resid = ||H_full - (Hat + Delta)_full||.
 *   4. ASSERT (Law 3): alpha_B <= 216 m eps^{1/6} (eq:rounding-error),
 *      alpha_A <= m(1 + 216 eps^{1/6}) (FINDINGS §F5: the paper's alpha_A <= m is
 *      asserted without derivation; the rigorous triangle-inequality bound is
 *      m(1 + 216 eps^{1/6})), and decomp_resid ~ 0.
 *
 * EXTERNAL BOUNDARY (FINDINGS §F1, §F5). The Low-Wiebe interaction-picture
 * simulation [low2018hamiltonian, Thm 7] and the block encoding of Delta/alpha_B
 * (cost T_block) are EXTERNAL — cited, NOT reproved. The gate-complexity routine
 * here is a DOCUMENTED estimate whose SHAPE the test pins, not a certification.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): asserts 0 < eps <= 1, 1 <= n <=
 * RAC_ACLH_MAX_QUBITS, m >= 1, the two assembled bounds, and the decomposition
 * residual. Inherits the rounding/Hermiticity asserts of rac_round.
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_hamsim.h"
#include "rac/rac_aclh.h"
#include "rac/rac_opnxn.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

/* Slack for the assembled-bound asserts: rac_round's per-term error is bounded by
 * 216 eps^{1/6} only up to ~1e-9 (LAPACK eigenvalue noise), and the op-norm of the
 * assembled operator carries ~1e-12; allow a small absolute slack so the assert does
 * not spuriously fire at the boundary (still RED on a real violation). */
#define RAC_HAMSIM_TOL 1e-9

/* THE SPEC CONSTANT (eq:rounding-error, main.tex:1601; eq:overall-rounding-term-error).
 * alpha_B <= RAC_HAMSIM_C216 m eps^{1/6}; alpha_A <= m(1 + RAC_HAMSIM_C216 eps^{1/6})
 * (FINDINGS §F5). MUTATION TARGET: 216 -> 100 makes the alpha_B assert fire on a
 * worst-case instance (tests/test_hamsim.c test_mutation_tripwire). */
#define RAC_HAMSIM_C216 216.0

double rac_hamsim_decompose_d(rac_hamsim_t *out,
                              const rac_hamiltonian_t *H, double eps)
{
    assert(out != NULL && H != NULL && "rac_hamsim: null argument");
    assert(0.0 < eps && eps <= 1.0 && "rac_hamsim: eps out of (0,1]");
    int n = H->n, m = H->m;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS &&
           "rac_hamsim: n out of [1, RAC_ACLH_MAX_QUBITS]");
    assert(m >= 1 && "rac_hamsim: m must be >= 1");

    /* STEP 1: THE HEADLINE rounding. rac_round asserts each term Hermitian,
     * ||h|| <= 1, 0<=s<r<n, the per-stage paper inequalities, exact commutation,
     * and the per-term 216 eps^{1/6} error. Allocates out->Hhat. */
    rac_round_hamiltonian_d(&out->Hhat, H, eps);

    /* STEP 2: the "slow" part Delta_I = h_I - hat_h_I per term (EXACT subtraction),
     * same supports as the input. */
    out->Delta.n = n;
    out->Delta.m = m;
    out->Delta.terms = malloc((size_t)m * sizeof(rac_term_t));
    assert(out->Delta.terms != NULL && "rac_hamsim: Delta allocation failed");
    for (int e = 0; e < m; e++) {
        out->Delta.terms[e].s = H->terms[e].s;
        out->Delta.terms[e].r = H->terms[e].r;
        for (int k = 0; k < 16; k++)
            out->Delta.terms[e].h[k] =
                H->terms[e].h[k] - out->Hhat.Hhat.terms[e].h[k];
    }

    /* STEP 3: assemble the full 2^n Hermitians and extract the operator norms. */
    int dim = 1 << n;
    double _Complex *Hf = malloc((size_t)dim * dim * sizeof(*Hf));
    double _Complex *Af = malloc((size_t)dim * dim * sizeof(*Af));
    double _Complex *Df = malloc((size_t)dim * dim * sizeof(*Df));
    assert(Hf != NULL && Af != NULL && Df != NULL &&
           "rac_hamsim: full-assembly allocation failed");
    rac_aclh_assemble_full_d(Hf, H);
    rac_aclh_assemble_full_d(Af, &out->Hhat.Hhat);
    rac_aclh_assemble_full_d(Df, &out->Delta);

    out->alpha_A = rac_opnxn_opnorm_herm_d(Af, dim);  /* ||H'|| */
    out->alpha_B = rac_opnxn_opnorm_herm_d(Df, dim);  /* ||Delta|| */

    /* decomposition residual: ||H_full - (Hat_full + Delta_full)|| (EXACTLY 0 in
     * theory; ~1e-13 from the subtraction). Reuse Hf as the difference buffer. */
    for (int k = 0; k < dim * dim; k++) Hf[k] -= (Af[k] + Df[k]);
    out->decomp_resid = rac_opnxn_opnorm_herm_d(Hf, dim);
    free(Hf); free(Af); free(Df);

    /* STEP 4: the bounds (Law 3). e16 = eps^{1/6}. */
    double e16 = pow(eps, 1.0 / 6.0);
    out->bound_B = RAC_HAMSIM_C216 * (double)m * e16;            /* 216 m eps^{1/6} */
    out->bound_A = (double)m * (1.0 + RAC_HAMSIM_C216 * e16);    /* m(1+216 eps^{1/6}) */

    /* alpha_B <= 216 m eps^{1/6} is eq:rounding-error restated on the assembled
     * operator (||Delta_full|| = ||H - Hat-H||). */
    assert(out->alpha_B <= out->bound_B + RAC_HAMSIM_TOL &&
           "rac_hamsim: alpha_B = ||Delta|| > 216 m eps^{1/6} VIOLATED");
    /* alpha_A <= m(1+216 eps^{1/6}) is the rigorous triangle-inequality bound
     * (FINDINGS §F5; the paper's tighter alpha_A <= m is asserted without proof). */
    assert(out->alpha_A <= out->bound_A + RAC_HAMSIM_TOL &&
           "rac_hamsim: alpha_A = ||Hat-H|| > m(1+216 eps^{1/6}) VIOLATED");
    /* the decomposition is EXACT: H = Hat-H + Delta. */
    assert(out->decomp_resid <= 1e-10 &&
           "rac_hamsim: ||H - (Hat-H + Delta)|| not ~0 (decomposition broken)");

    return out->alpha_B;
}

void rac_hamsim_clear(rac_hamsim_t *out)
{
    if (out == NULL) return;
    rac_rounded_clear(&out->Hhat);
    free(out->Delta.terms);
    out->Delta.terms = NULL;
    out->Delta.n = 0;
    out->Delta.m = 0;
    out->alpha_A = out->alpha_B = 0.0;
    out->bound_A = out->bound_B = out->decomp_resid = 0.0;
}

double rac_hamsim_gate_complexity(int m, int T_block, double eps, double t)
{
    /* EXTERNAL (Low-Wiebe interaction picture, [low2018hamiltonian] Thm 7;
     * main.tex:1987-1988), DOCUMENTED not proved. The sketch's leading scaling,
     * ignoring polylogarithmic factors, is  ~O(m(T_block + m) eps^{1/6} t)  — the
     * C_A + C_B sum gives the (T_block + m) factor (C_B = T_block is the block
     * encoding of Delta/alpha_B; C_A = O(m polylog) is the commuting "fast" part by
     * lem:com-ham-fast), the leading alpha_B t carries the m eps^{1/6} t. We return
     * exactly that leading term so the test can pin its SHAPE (positive; grows in m,
     * T_block, t; SHRINKS as eps shrinks — it scales in the COMMUTATOR ERROR
     * eps^{1/6}, NOT in ||H||). NOT a certification of Low-Wiebe. */
    assert(m >= 1 && "rac_hamsim_gate: m >= 1");
    assert(T_block >= 0 && "rac_hamsim_gate: T_block >= 0");
    assert(0.0 < eps && eps <= 1.0 && "rac_hamsim_gate: 0 < eps <= 1");
    assert(t >= 0.0 && "rac_hamsim_gate: t >= 0");
    return (double)m * ((double)T_block + (double)m) * pow(eps, 1.0 / 6.0) * t;
}

const char *rac_hamsim_gate_complexity_formula(void)
{
    /* The DOCUMENTED Low-Wiebe gate-complexity formula (main.tex:1988), for the
     * literate record. EXTERNAL — cited, NOT reproved. */
    return "~O(m(T_block + m) eps^(1/6) t)  [Low-Wiebe Thm 7; scales in the "
           "commutator error eps^(1/6), not in ||H||]";
}
