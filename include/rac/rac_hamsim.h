/* rac_hamsim.h — sketch:ham-sim (main.tex:1975, "Faster Hamiltonian simulation"),
 * a SKETCH. The FOURTH APPLICATION of the locality-preserving rounding
 * (rac_round.h, thm:transforming-hamiltonian): faster time-evolution of an
 * eps-almost-commuting Hamiltonian via the Low-Wiebe interaction-picture
 * formalism. DEPTH: SKETCH / LIGHT — mostly documentation; the CERTIFIABLE numeric
 * content is the decomposition  H = Hat-H + Delta  and its two operator-norm bounds.
 * The simulation circuit itself (the Low-Wiebe algorithm) is EXTERNAL/out of scope.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096), sketch:ham-sim
 * (main.tex:1977-1989), VERBATIM:
 *   "Our rounding says that  H = H' + Delta,  where H' is a commuting Hamiltonian
 *    with ||H'|| := alpha_A <= m, and Delta is a local Hamiltonian with
 *    ||Delta|| := alpha_B <= 216 m eps^{1/6}. ... To perform Hamiltonian simulation
 *    ... we apply Theorem 7 from [low2018hamiltonian] with H' as the 'fast' part of
 *    the Hamiltonian and Delta as the slow part. This theorem tells us that the gate
 *    complexity is  O(alpha_B t (C_B + C_A) polylog(t(alpha_A + alpha_B)/delta)),
 *    where C_B is the gate complexity of a block encoding of Delta/alpha_B [= T_block]
 *    and C_A = O(m poly(log(m/delta), log alpha_B^{-1})) [by lem:com-ham-fast].
 *    Putting this together and ignoring polylogarithmic factors we get a gate
 *    complexity of  ~O(m(T_block + m) eps^{1/6} t). The important feature of this
 *    expression is that it scales in the norm of Delta and the commutator error,
 *    rather than in the total norm of the Hamiltonian."
 *
 * THE DECOMPOSITION (the entire NUMERIC content this file realizes, Law 3). Run THE
 * HEADLINE rounding to get the exactly-commuting Hat-H = sum_I hat_h_I; then
 *   H = Hat-H + Delta,   Delta_I := h_I - hat_h_I   (per term, EXACTLY).
 * The "fast" part H' is Hat-H (commuting => simulated by lem:com-ham-fast /
 * rac_comham.h, the factorized product of term exponentials); the "slow" part is
 * Delta. The two operator norms (the bounds the whole speedup rests on) are
 *   alpha_B := ||Delta_full|| = ||H - Hat-H|| <= 216 m eps^{1/6}  (eq:rounding-error),
 *   alpha_A := ||Hat-H_full||.
 *
 * THE alpha_A BOUND (paper/FINDINGS.md §F5). The sketch ASSERTS alpha_A <= m WITHOUT
 * derivation. The RIGOROUS bound is alpha_A <= m(1 + 216 eps^{1/6}): each rounded
 * term satisfies ||hat_h_I|| <= ||h_I|| + ||hat_h_I - h_I|| <= 1 + 216 eps^{1/6}
 * (unit-norm input + eq:overall-rounding-term-error), and the triangle inequality
 * over the m terms gives alpha_A <= sum_I ||hat_h_I|| <= m(1 + 216 eps^{1/6}). The
 * SPEEDUP depends ONLY on alpha_B (the gate count scales in ||Delta|| = alpha_B, the
 * commutator error, NOT in alpha_A = ||H'||), so the looseness is HARMLESS. We
 * certify the rigorous m(1+216 eps^{1/6}) bound; the paper's tighter alpha_A <= m
 * generally also holds empirically (rounding shrinks degenerate blocks to multiples
 * of I) but is NOT the certified spec.
 *
 * EXTERNAL BOUNDARY (CLAUDE.md "external ingredients"; FINDINGS §F1, §F5). The
 * Low-Wiebe interaction-picture simulation [low2018hamiltonian, Theorem 7] is
 * EXTERNAL: cited for the GATE COMPLEXITY  ~O(m(T_block + m) eps^{1/6} t), we RELY
 * on it, we do NOT reprove it. The block encoding of Delta/alpha_B (cost T_block) is
 * a left-as-parameter assumption that sits OUTSIDE the explicit-classical-input model
 * the rounding needs (the oracle-vs-explicit mismatch acknowledged at main.tex:1975).
 * The "fast"-part simulation of the commuting Hat-H descends from lem:com-ham-fast
 * (rac_comham.h) which itself relies on Solovay-Kitaev [dawson2006solovay] (also
 * EXTERNAL). What THIS module IMPLEMENTS is the part we CAN certify: the EXACT
 * decomposition H = Hat-H + Delta and the two operator-norm bounds alpha_A, alpha_B
 * (via the FROZEN op-norm on the assembled 2^n operators). The gate-complexity
 * formula is provided as a DOCUMENTED estimate (rac_hamsim_gate_complexity /
 * rac_hamsim_gate_complexity_formula) whose SHAPE the test pins (positive; grows in
 * m, T_block, t; SHRINKS as eps shrinks — the headline feature) — NOT to certify
 * Low-Wiebe.
 *
 * STORAGE (rac.h, row-major; qubit 0 = HIGH-order tensor factor). The input is a
 * rac_hamiltonian_t (rac_round.h): n qubits, m 2-local 4x4 Hermitian terms on
 * ORDERED pairs (s,r). Hat-H and Delta share the input supports. To compute the
 * operator norms of the WHOLE Delta / Hat-H we ASSEMBLE the full 2^n x 2^n Hermitians
 * (tensoring each term with I on absent qubits, rac_aclh_assemble_full_d) and call
 * the FROZEN rac_opnxn_opnorm_herm_d. n is small (n <= RAC_ACLH_MAX_QUBITS = 4 =>
 * 2^n <= 16): the assembly is the certification engine, NOT the asymptotically-linear
 * simulation (which is the EXTERNAL Low-Wiebe circuit).
 *
 * ONE NUMBER PATH (double, suffix _d). No arb path is needed (task spec): the norm
 * bounds reuse the FROZEN rac_round (whose 216 eps^{1/6} per-term error is itself
 * arb-certified in rac_round_arb.c) and the FROZEN rac_opnxn op-norm; the
 * decomposition Delta_I = h_I - hat_h_I is an EXACT subtraction. alpha_B = ||Delta||
 * <= 216 m eps^{1/6} is the assembled-operator restatement of eq:rounding-error,
 * already certified term-wise upstream.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, no -DNDEBUG): asserts 0 < eps <= 1 (the headline's
 * range; the decomposition routes through rac_round which requires eps > 0),
 * 1 <= n <= RAC_ACLH_MAX_QUBITS, m >= 1, the assembled bounds
 * alpha_B <= 216 m eps^{1/6} and alpha_A <= m(1 + 216 eps^{1/6}), and the
 * decomposition residual ||H_full - (Hat_full + Delta_full)|| ~ 0. Inherits the
 * rounding/Hermiticity asserts of the composed rac_round primitives.
 */
#ifndef RAC_HAMSIM_H
#define RAC_HAMSIM_H

#include "rac/rac_round.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The H = Hat-H + Delta decomposition plus the Law-3 certification scalars the test
 * pins (Rule 5). Caller frees via rac_hamsim_clear. */
typedef struct {
    rac_rounded_t   Hhat;        /* THE HEADLINE output: exactly-commuting Hat-H
                                  * (the "fast" part H'). Owns its buffers. */
    rac_hamiltonian_t Delta;     /* the "slow" part: Delta_I = h_I - hat_h_I per term,
                                  * same supports as the input. Owns its terms. */
    double alpha_A;              /* ||Hat-H_full|| (= ||H'||; <= m(1+216 eps^{1/6})). */
    double alpha_B;              /* ||Delta_full|| (= ||H - Hat-H||; <= 216 m eps^{1/6}). */
    double bound_B;              /* the spec 216 m eps^{1/6} (the alpha_B ceiling). */
    double bound_A;              /* the rigorous m(1+216 eps^{1/6}) (the alpha_A ceiling). */
    double decomp_resid;         /* ||H_full - (Hat_full + Delta_full)|| (~0, asserted). */
} rac_hamsim_t;

/* ---- double path (suffix _d) --------------------------------------------- */

/* THE DECOMPOSITION (sketch:ham-sim, main.tex:1977). For the 2-local
 * eps-almost-commuting Hamiltonian H (0 < eps <= 1, ASSERTED):
 *   1. Hhat <- rac_round_hamiltonian_d(H, eps)   (THE HEADLINE; exactly commuting);
 *   2. Delta_I := h_I - hat_h_I per term (the "slow" part), same supports;
 *   3. assemble the full 2^n Hermitians and set
 *        alpha_A = ||Hat-H_full|| (rac_opnxn_opnorm_herm_d),
 *        alpha_B = ||Delta_full||,
 *        decomp_resid = ||H_full - (Hat_full + Delta_full)||;
 *   4. ASSERT the bounds (Law 3): alpha_B <= 216 m eps^{1/6} (eq:rounding-error),
 *      alpha_A <= m(1 + 216 eps^{1/6}) (FINDINGS §F5), and decomp_resid ~ 0.
 * Allocates out->Hhat (via rac_round) and out->Delta.terms; the caller frees them
 * via rac_hamsim_clear. Asserts 0 < eps <= 1, 1 <= n <= RAC_ACLH_MAX_QUBITS, m >= 1,
 * and each input term Hermitian + support 0 <= s < r < n (inherited from rac_round).
 * Returns out->alpha_B (the norm the speedup scales in). */
double rac_hamsim_decompose_d(rac_hamsim_t *out,
                              const rac_hamiltonian_t *H, double eps);

/* Free the buffers allocated by rac_hamsim_decompose_d. Safe on a zeroed out. */
void rac_hamsim_clear(rac_hamsim_t *out);

/* EXTERNAL (Low-Wiebe interaction picture, [low2018hamiltonian] Thm 7) gate-count
 * SANITY estimate. DOCUMENTED, NOT proved. For m terms, block-encoding cost T_block,
 * commutator bound eps, and time t, returns the leading scaling of the sketch's
 * gate complexity  ~O(m(T_block + m) eps^{1/6} t)  (main.tex:1988) as a concrete
 * number, so the test can pin its SHAPE: positive; grows in m, T_block, t; and
 * SHRINKS as eps shrinks (the headline feature — it scales in the COMMUTATOR ERROR
 * eps^{1/6}, NOT in ||H||). NOT a certification of Low-Wiebe. Asserts m >= 1,
 * T_block >= 0, 0 < eps <= 1, t >= 0. */
double rac_hamsim_gate_complexity(int m, int T_block, double eps, double t);

/* The DOCUMENTED Low-Wiebe gate-complexity formula as a human-readable string
 * (main.tex:1988), for the literate record. Returns a static, non-empty C string. */
const char *rac_hamsim_gate_complexity_formula(void);

#ifdef __cplusplus
}
#endif

#endif /* RAC_HAMSIM_H */
