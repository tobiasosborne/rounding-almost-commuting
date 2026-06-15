/* rac_gapped_pauli.h — the (s,eta)-gapped / (r,eta)-gapped DECISION on a 2-qubit
 * Hermitian operator (Layer "rac-iu1.7" of paper/DEPENDENCY_GRAPH.md). Realizes
 * def:gapped-pauli-decomp (main.tex:1470-1477); it sits directly on the FROZEN
 * local Pauli decomposition (rac_pauli.h) and the 2x2 spectral gap
 * (rac_qubit2x2.h), and feeds the local-to-global framework of Section 4 (the
 * gapped-vs-snap branch of thm:snapping-2-local-hamiltonian-term and the rounding
 * theorem's gap-or-snap loop).
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096), def:gapped-pauli-decomp
 * (main.tex:1470-1477), VERBATIM:
 *   "A two-qubit operator h_{s,r} in Herm(H_s (x) H_r) acting on the qubits
 *    labeled by s and r is said to be eta-gapped on the s-subsystem (notated as
 *    (s, eta)-gapped) if any of the local components {A_s^(alpha)}_{alpha=0}^3
 *    which appear in the local Pauli decomposition of the form
 *        h_{s,r} = sum_{alpha=0}^3 A_s^(alpha) (x) sigma_r^(alpha)
 *    is eta-gapped; in other words, there exists a matrix A_s^(alpha*) in C^{2x2}
 *    which is eta-gapped such that Delta(A_s^(alpha*)) >= eta. The property
 *    (r, eta)-gapped is defined similarly. We say the operator is eta-gapped on
 *    both subsystems if it is both (r, eta)-gapped and (s, eta)-gapped."
 * The single-matrix predicate "M is eta-gapped" is Delta(M) >= eta with the gap
 * Delta(M) = |lambda_max - lambda_min| (main.tex:983-985). (paper/FINDINGS.md
 * §C7-adjacent note at L177-178 records the .tex phrasing is self-referential but
 * unambiguous: "is eta-gapped" unfolds to "Delta(A_s^(alpha*)) >= eta".)
 *
 * THE DECISION REDUCES TO max-over-alpha (main.tex:1475, "there exists alpha*").
 *   (s, eta)-gapped  <=>  max_{alpha=0..3} Delta(A_s^(alpha)) >= eta.
 * So the routine returns the maximal gap g* = max_alpha Delta(A_s^(alpha)), the
 * argmax alpha*, and the boolean decision (g* >= eta). Reporting g* and alpha*
 * (not just the bool) lets a caller pick the witness component A_s^(alpha*) — the
 * gapped pivot the rounding algorithm pinches through (CLAUDE.md "gapped pivot").
 *
 * REALIZATION (CLAUDE.md Law 2, reuse the frozen primitives).
 *   s-version: rac_local_pauli_decompose_d gives the four components A_s^(alpha)
 *   (Paulis on r); rac_2x2_gap_d gives each Delta(A_s^(alpha)); take the max.
 *   r-version: the (r, eta)-gapped property decomposes with Paulis on s, i.e.
 *   h = sum_alpha sigma_s^(alpha) (x) B_r^(alpha). We obtain {B_r^(alpha)} by
 *   SWAPPING the two tensor factors of h (qubit s <-> qubit r) and reusing the
 *   SAME s-decomposition: if h'_{(2 i_r + i_s),(2 j_r + j_s)} = h_{(2 i_s + i_r),
 *   (2 j_s + j_r)} (exchange high/low qubit index), then the "s-components of h'"
 *   ARE the B_r^(alpha) of h. No bespoke decomposition is written.
 *
 * HERMITICITY / FAIL-LOUD (Rule 4, no -DNDEBUG). def:gapped-pauli-decomp is stated
 * for h in Herm(H_s (x) H_r); we assert h is Hermitian. By
 * algebra-fact-pauli-decomposition (main.tex:1442) the components A_s^(alpha) are
 * then Hermitian, so rac_2x2_gap_d's own Hermiticity assert is satisfied (a sanity
 * cross-check, not a free pass). A non-Hermitian h is a loud error here.
 *
 * STORAGE (rac.h, rac_pauli.h). A 2-qubit operator is a length-16 ROW-MAJOR
 * `double _Complex` h[16] in the |i_s i_r> basis, row = 2*i_s + i_r,
 * col = 2*j_s + j_r, qubit s = HIGH bit. A 2x2 operator is length-4 row-major.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb certified balls (the max gap is a
 *    certified arb ball; the decision is a certified comparison g* >= eta). The
 *    primary cross-check is double vs arb@prec=53 (tests/test_gapped_pauli.c).
 *
 * THE THRESHOLD IS FINITE-PRECISION-SENSITIVE AT Delta ~ eta (CLAUDE.md
 * gap-vs-eta). Right at g* == eta the double comparison can flip with rounding;
 * the bound the rounding algorithm proves is robust to the choice (both the
 * "gap" and "snap" arms are individually bounded), but the arb decision (a
 * certified comparison) is the tiebreaker when precision is in doubt. The arb
 * decision is reported as a tri-state to surface the undecided case honestly.
 */
#ifndef RAC_GAPPED_PAULI_H
#define RAC_GAPPED_PAULI_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* The (s, eta)-gapped decision for a 4x4 row-major Hermitian h (main.tex:1475):
 * decompose h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha) and compute
 *   g* = max_{alpha=0..3} Delta(A_s^(alpha)),  alpha* = argmax.
 * Returns 1 iff g* >= eta (the (s, eta)-gapped decision), else 0. If max_gap !=
 * NULL it receives g*; if argmax != NULL it receives alpha* (the witness
 * component index, 0..3). Asserts h is Hermitian (Rule 4). eta may be any real
 * (eta <= 0 always returns gapped, matching Delta >= 0 >= eta). */
int rac_2x2_s_gapped_d(const double _Complex h[16], double eta,
                       double *max_gap, int *argmax);

/* The (r, eta)-gapped decision: same as rac_2x2_s_gapped_d but with the Pauli
 * basis on the s-subsystem, h = sum_alpha sigma_s^(alpha) (x) B_r^(alpha), and
 * g* = max_alpha Delta(B_r^(alpha)). Realized by swapping h's tensor factors and
 * reusing the s-decomposition. Asserts h is Hermitian. */
int rac_2x2_r_gapped_d(const double _Complex h[16], double eta,
                       double *max_gap, int *argmax);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* Tri-state certified decision (the comparison g* >= eta may be UNDECIDED when
 * the certified gap ball straddles eta — CLAUDE.md gap-vs-eta). */
typedef enum {
    RAC_GAPPED_NO = 0,        /* certified g* < eta  (NOT (s/r, eta)-gapped) */
    RAC_GAPPED_YES = 1,       /* certified g* >= eta ((s/r, eta)-gapped)     */
    RAC_GAPPED_UNDECIDED = 2  /* the g* ball straddles eta at this precision */
} rac_gapped_decision_t;

/* The (s, eta)-gapped decision in the certified path. max_gap (an initialized
 * arb_t, may be NULL) receives g* = max_alpha Delta(A_s^(alpha)) as a certified
 * ball; argmax (may be NULL) receives the index of the component achieving the
 * largest gap MIDPOINT (the witness; under degeneracy the midpoint argmax is a
 * stable tiebreak). Returns the tri-state comparison of the certified g* ball
 * against eta. Asserts h is (numerically) Hermitian. h is a 4x4 acb_mat_t in the
 * |i_s i_r> basis. */
rac_gapped_decision_t rac_2x2_s_gapped_arb(const acb_mat_t h, double eta,
                                           arb_t max_gap, int *argmax,
                                           slong prec);

/* The (r, eta)-gapped decision in the certified path (Paulis on s; tensor
 * factors swapped). Same return/semantics as rac_2x2_s_gapped_arb. */
rac_gapped_decision_t rac_2x2_r_gapped_arb(const acb_mat_t h, double eta,
                                           arb_t max_gap, int *argmax,
                                           slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_GAPPED_PAULI_H */
