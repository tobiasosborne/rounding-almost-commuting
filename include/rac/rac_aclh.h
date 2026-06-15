/* rac_aclh.h — thm:aclh-to-clh-reduction (main.tex:1881), the (gamma,eps)-2-ACLH
 * -> (gamma')-2-CLH reduction that is the engine of the NP-containment corollary
 * (corollary:NP-Containment, main.tex:1896). This is an APPLICATION layer: it
 * does no new linear algebra of its own — it composes THE HEADLINE rounding
 * (rac_round.h, thm:transforming-hamiltonian) with the ground-energy stability
 * corollary of Weyl's inequality (rac_weyl.h, fact:weyl-corollary).
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096),
 * thm:aclh-to-clh-reduction (main.tex:1881-1893), VERBATIM:
 *   "There exists a linear-time computable reduction from the (gamma, eps)-2-ACLH
 *    problem to the (gamma')-2-CLH where gamma' = gamma - 432 eps^{1/6} for any
 *    0 <= eps <= 1."
 * PROOF (main.tex:1885-1892, VERBATIM core):
 *   "Given (H,a,b) an instance of (gamma,eps)-2-ACLH, let H' be the commuting
 *    Hamiltonian obtained by applying [thm:transforming-hamiltonian] to H, and
 *    let a' = a + 216 m eps^{1/6} and b' = b - 216 m eps^{1/6}. From the operator
 *    norm bound in the theorem, together with [fact:weyl-corollary], we know that
 *        |lambda_min(H') - lambda_min(H)| <= 216 m eps^{1/6}.
 *    Hence, lambda_min(H) <= a => lambda_min(H') <= a', and
 *           lambda_min(H) >= b => lambda_min(H') >= b'.
 *    Thus, since gamma' <= (b'-a')/m, it holds that (H',a',b') is always an
 *    instance of (gamma')-2-CLH satisfying the promise for gamma' = gamma -
 *    432 eps^{1/6}, and H' is a YES instance iff H is a YES instance, so the map
 *    H -> H' is a reduction as claimed."
 *
 * THE CONSTANT DOUBLES 216 -> 432 (paper/FINDINGS.md §A6). gamma = (b-a)/m is the
 * RELATIVE promise gap (defn:k-LH, main.tex:1111: "the gap Gamma = b - a is the
 * absolute promise gap and gamma = Gamma/m the relative promise gap"). BOTH
 * thresholds move inward by 216 m eps^{1/6}: a' = a + 216 m eps^{1/6} (the YES
 * floor rises) and b' = b - 216 m eps^{1/6} (the NO ceiling drops). The absolute
 * gap shrinks by 2*216 m eps^{1/6}, so the RELATIVE gap shrinks by
 * 2*216 eps^{1/6} = 432 eps^{1/6}:
 *     gamma' = (b'-a')/m = (b-a)/m - 432 eps^{1/6} = gamma - 432 eps^{1/6}.
 * Using 216 (not 432) in gamma' is the classic slip this header guards against.
 *
 * WHY THE PROMISE IS PRESERVED (the reduction's correctness, Law 3). With
 *   M := 216 m eps^{1/6} = ||H' - H|| bound (rac_round: per-term err sums to
 *        <= 216 m eps^{1/6}, eq:rounding-error) ,
 * fact:weyl-corollary on the Hermitian pair (H_full, H'_full) gives
 *   |lambda_min(H'_full) - lambda_min(H_full)| <= ||H' - H|| <= M.
 * So a YES input (lambda_min(H) <= a) maps to lambda_min(H') <= a + M = a', and a
 * NO input (lambda_min(H) >= b) maps to lambda_min(H') >= b - M = b'. H' commutes
 * exactly (eq:exact-commutation), so (H',a',b') is a bona fide CLH instance and
 * YES <=> YES. The CERTIFICATION this module performs (rac_aclh_to_clh_d) is the
 * shift inequality |lambda_min(H'_full) - lambda_min(H_full)| <= M, asserted on
 * the assembled 2^n Hermitians (n <= 4 here, so 2^n <= 16).
 *
 * EXTERNAL BOUNDARY. fact:weyl-corollary descends from Weyl's inequality
 * (lem:spectral-stab, main.tex:1033), which is EXTERNAL — cited, NOT reproved
 * (CLAUDE.md "external ingredients"). We RELY on it via rac_weyl.h; the rounding
 * bound it is fed is the HEADLINE thm:transforming-hamiltonian, proved+certified
 * in rac_round.{c,_arb.c}.
 *
 * STORAGE (rac.h, row-major; qubit 0 = HIGH-order tensor factor). The input is a
 * rac_hamiltonian_t (rac_round.h): n qubits, m 2-local terms each a 4x4 Hermitian
 * on an ORDERED pair (s,r). To compute lambda_min of the WHOLE Hamiltonian we
 * ASSEMBLE the full 2^n x 2^n Hermitian H_full = sum_{(s,r)} lift(h_{s,r}) by
 * tensoring each term with I on the absent qubits, then call the FROZEN
 * rac_lambda_min_herm_d / _arb. n is small (n <= 4 => 2^n <= 16); the assembly
 * is the test/cross-check engine, not the asymptotically-linear reduction itself
 * (the reduction's linear-time claim is about EMITTING H', not diagonalising it).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): runs rac_round_hamiltonian_d, assembles H_full and
 *    H'_full, extracts both lambda_min via rac_lambda_min_herm_d, and CERTIFIES
 *    the shift inequality (asserts <= 216 m eps^{1/6}). The fast prec=53 anchor.
 *  - arb path (suffix _arb): the same shift inequality with CERTIFIED lambda_min
 *    balls (rac_lambda_min_herm_arb) and a certified 216 m eps^{1/6} bound —
 *    rigorously asserts the enclosure of |dlambda_min| lies at/below the bound.
 *
 * THE eps=0 BOUNDARY (main.tex:1882, "for any 0 <= eps <= 1"). The full stated
 * range is honored: at eps=0 the input ACLH terms already commute exactly
 * (||[h_I,h_J]|| <= eps = 0), the rounding map is the IDENTITY (M = 0), and the
 * reduction returns Hp = H (exactly commuting, per-term error 0), ap = a, bp = b,
 * gammap = gamma, shift 0. rac_aclh_to_clh_d special-cases eps == 0.0 rather than
 * routing through rac_round_hamiltonian_d, which asserts the STRICT 0 < eps <= 1
 * (its eta_2 = eps^{1/3} schedule). So eps in [0,1] is genuinely serviceable.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, no -DNDEBUG): asserts 0 <= eps <= 1 (the theorem's
 * range), a < b (defn:k-LH: "a < b"), n in 1..4 (assembly cap), and inherits the
 * rounding/Hermiticity asserts of the composed primitives (which run for eps > 0).
 */
#ifndef RAC_ACLH_H
#define RAC_ACLH_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_round.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The assembly cap: n qubits gives a 2^n x 2^n full Hamiltonian. The paper's
 * worked instances are n <= 3; we cap at 4 (2^4 = 16) so the full diagonalisation
 * used by the certification stays small. */
#define RAC_ACLH_MAX_QUBITS 4

/* ---- double path (suffix _d) --------------------------------------------- */

/* THE REDUCTION. Maps the (gamma,eps)-2-ACLH instance (H,a,b) to the
 * (gamma')-2-CLH instance (Hp,ap,bp) of thm:aclh-to-clh-reduction:
 *   - Hp <- rac_round_hamiltonian_d(H, eps)   (THE HEADLINE; exactly commuting),
 *   - *ap     = a + 216 m eps^{1/6}           (YES floor rises),
 *   - *bp     = b - 216 m eps^{1/6}           (NO ceiling drops),
 *   - *gammap = (b - a)/m - 432 eps^{1/6}     (= gamma - 432 eps^{1/6}; §A6).
 * Then ASSEMBLES the full 2^n Hermitians H_full, Hp_full (tensoring each term
 * with I on the absent qubits), extracts lambda_min(H_full), lambda_min(Hp_full)
 * via rac_lambda_min_herm_d, and CERTIFIES the reduction core (Law 3)
 *   |lambda_min(Hp_full) - lambda_min(H_full)| <= 216 m eps^{1/6}
 * (the rounding error bound fed through fact:weyl-corollary). Asserts the shift
 * inequality, 0 <= eps <= 1, a < b, 1 <= n <= RAC_ACLH_MAX_QUBITS. At eps == 0.0
 * the map is the identity (Hp = H, ap = a, bp = b, gammap = gamma, shift 0): the
 * input already commutes exactly, so rac_round (which requires eps > 0) is skipped.
 *
 * Allocates *Hp (the caller frees via rac_rounded_clear). ap, bp, gammap are
 * outputs (non-NULL). Returns the realized shift |lambda_min(Hp)-lambda_min(H)|
 * (the certified margin under 216 m eps^{1/6}). */
double rac_aclh_to_clh_d(const rac_hamiltonian_t *H, double eps,
                         double a, double b,
                         rac_rounded_t *Hp, double *ap, double *bp,
                         double *gammap);

/* Assemble the full 2^n x 2^n Hermitian H_full = sum_{(s,r)} lift(h_{s,r}) of a
 * 2-local Hamiltonian H (each term tensored with I on the n-2 absent qubits),
 * row-major into the caller-provided buffer `full` of length (2^n)^2. Qubit 0 is
 * the HIGH-order factor (rac.h convention). Asserts 1 <= n <= RAC_ACLH_MAX_QUBITS
 * and each term support 0 <= s < r < n. Exposed for the cross-check (the
 * INDEPENDENT lambda_min reference). */
void rac_aclh_assemble_full_d(double _Complex *full, const rac_hamiltonian_t *H);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* CERTIFIED reduction-core check. Given the ALREADY-rounded output `Hp` for input
 * `H` at commutator bound `eps`, assembles both full Hamiltonians as acb_mat,
 * extracts CERTIFIED lambda_min balls (rac_lambda_min_herm_arb), and fills:
 *   `shift` = certified enclosure of |lambda_min(Hp_full) - lambda_min(H_full)|,
 *   `bound` = 216 m eps^{1/6}.
 * RIGOROUSLY asserts the certified shift ball lies at/below `bound`
 * (arb_le on the upper edge). shift, bound must be initialized arb_t. */
void rac_aclh_shift_arb(arb_t shift, arb_t bound, const rac_rounded_t *Hp,
                        const rac_hamiltonian_t *H, double eps, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_ACLH_H */
