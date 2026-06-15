/* rac_snap_2local.h — snapping a 2-local Hamiltonian term into a 1-local term
 * (Layer "rac-iu1.9" of paper/DEPENDENCY_GRAPH.md). Realizes
 * thm:snapping-2-local-hamiltonian-term (main.tex:1570-1577); it sits on the
 * FROZEN local Pauli decomposition (rac_pauli.h), the (s,eta)-gapped DECISION
 * (rac_gapped_pauli.h, the theorem hypothesis), and the SNAPPING operator
 * (rac_snap.h). It feeds the rounding theorem's "snap a degenerate term down a
 * level" branch (thm:transforming-hamiltonian, the eps^{1/3}/eps^{1/6} rounds).
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096),
 * thm:snapping-2-local-hamiltonian-term (main.tex:1570-1577), VERBATIM:
 *   "Let h_{s,r} in Herm(H_s (x) H_r) be a two-qubit operator acting qubits s
 *    and r which is not (s,eta)-gapped according to [def:gapped-pauli-decomp].
 *    Then, there exists a 1-local Hamiltonian Term hat{h}_r such that:
 *        || h_{s,r} - hat{h}_r ||  <=  4 eta.   (eqn:snapped-distance..., L1574)"
 *
 * THE CONSTRUCTION (proof, main.tex:1578-1596). Decompose
 *   h_{s,r} = sum_{alpha=0}^3 A_s^(alpha) (x) sigma_r^(alpha)
 * (algebra-fact-pauli-decomposition). The hypothesis "NOT (s,eta)-gapped" means
 * Delta(A_s^(alpha)) < eta for ALL alpha (def:gapped-pauli-decomp negated,
 * main.tex:1584). SNAP each component to a multiple of identity
 * (def:snapping-operator S, main.tex:1322): hat{A}_s^(alpha) = lambda_max(A_s^(alpha)) I_s.
 * Then (main.tex:1586-1588, identities omitted)
 *   hat{h}_r := sum_alpha S(A_s^(alpha)) (x) sigma_r^(alpha)
 *             = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha),
 * which is 1-local on r (every s-factor is a multiple of I_s, so the s-qubit is
 * removed — CLAUDE.md "snap removes a qubit"). The error bound is the per-term
 * triangle inequality with the EXACT-EQUALITY snapping lemma
 * (lemma:snapping-hermitian-qubit-hermitian-operator, ||A - S(A)|| = Delta(A),
 * main.tex:1333) and ||sigma_r^(alpha)|| = 1 (main.tex:1593):
 *   || h - hat{h}_r ||  <=  sum_alpha Delta(A_s^(alpha))  <=  4 eta.   (main.tex:1594)
 *
 * WHAT THE ROUTINE RETURNS (the controlling quantity, not a re-derived 4x4 norm).
 * The routine returns the SNAPPING COST  sum_alpha Delta(A_s^(alpha)), the tight
 * upper bound the proof certifies. It is computed from the FROZEN 2x2 primitives
 * alone (each Delta(A_s^(alpha)) is the EXACT per-component snapping error
 * ||A_s^(alpha) - S(A_s^(alpha))|| by the snapping lemma); no bespoke 4x4 op-norm
 * is invented (Law 2). It satisfies, with the genuine operator norm on the left,
 *   || h - hat{h}_r ||  <=  cost  <=  4 eta,
 * so a caller that needs the certified distance uses `cost`; a caller wanting the
 * realized op-norm computes it on h - hat{h}_r directly (the test does, via a
 * LAPACKE 4x4 Hermitian eigensolve, an INDEPENDENT oracle for "<= cost <= 4eta").
 *
 * PRECONDITION, FAIL-LOUD (CLAUDE.md Rule 4, no -DNDEBUG). The theorem holds ONLY
 * for h that is NOT (s,eta)-gapped; if SOME component had Delta(A_s^(alpha)) >= eta
 * the bound 4 eta need not hold (snapping that gapped component would cost its full
 * gap, possibly > eta). We therefore assert h is NOT (s,eta)-gapped via
 * rac_2x2_s_gapped_d before snapping — a (s,eta)-gapped input is a LOUD error, not
 * a silently-wrong return. (Hermiticity is asserted transitively by the same
 * gapped decision and by the decomposition's component gaps.)
 *
 * STORAGE (rac.h, rac_pauli.h). A 2-qubit operator is a length-16 ROW-MAJOR
 * `double _Complex` h[16] in the |i_s i_r> basis, row = 2*i_s + i_r,
 * col = 2*j_s + j_r, qubit s = HIGH bit. The output hat{h}_r is the SAME 16-entry
 * layout (a 1-local term: each snapped s-factor is lambda_max(A_s^(alpha)) I_s).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb certified balls (cost is a certified
 *    arb ball; the precondition is the tri-state gapped decision). The primary
 *    cross-check is double vs arb@prec=53 (tests/test_snap_2local.c).
 *
 * eta NOTE. eta is the gap threshold (NOT the commutator eps; CLAUDE.md "Two
 * distinct small parameters"). The bound is 4 eta. The routine takes eta only to
 * enforce the NOT-(s,eta)-gapped precondition; the returned cost is independent of
 * eta (it is sum_alpha Delta), and cost <= 4 eta is the theorem.
 */
#ifndef RAC_SNAP_2LOCAL_H
#define RAC_SNAP_2LOCAL_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* Snap the 2-local Hermitian h (4x4 row-major, |i_s i_r> basis) into the 1-local
 * term hat{h}_r (thm:snapping-2-local-hamiltonian-term, main.tex:1570). Writes
 *   hat{h}_r = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha)   (main.tex:1587)
 * into h_hat_r (length-16 row-major; each snapped s-factor is lambda_max I_s, so
 * h_hat_r is 1-local on r). Returns the snapping cost sum_alpha Delta(A_s^(alpha))
 * (= sum_alpha ||A_s^(alpha) - S(A_s^(alpha))||, the proof's controlling quantity),
 * which upper-bounds || h - hat{h}_r || and is itself <= 4 eta. ASSERTS h is NOT
 * (s,eta)-gapped (the theorem hypothesis, Rule 4): a (s,eta)-gapped h is a loud
 * error. h_hat_r may NOT alias h. */
double rac_snap_2local_d(const double _Complex h[16], double eta,
                         double _Complex h_hat_r[16]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* Snap the 2-local Hermitian h (4x4 acb_mat_t, |i_s i_r> basis) into hat{h}_r
 * (an initialized 4x4 acb_mat_t). `cost` (an initialized arb_t) receives the
 * certified ball sum_alpha Delta(A_s^(alpha)). ASSERTS h is NOT (s,eta)-gapped in
 * the certified path: the precondition uses rac_2x2_s_gapped_arb and treats a
 * certified-YES (definitely (s,eta)-gapped) as a loud error; an UNDECIDED straddle
 * is permitted (the bound is robust at the boundary, CLAUDE.md gap-vs-eta) but the
 * cost ball still certifies cost <= 4 eta only when each component gap is < eta.
 * h_hat_r may NOT alias h. */
void rac_snap_2local_arb(acb_mat_t h_hat_r, arb_t cost, const acb_mat_t h,
                         double eta, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_SNAP_2LOCAL_H */
