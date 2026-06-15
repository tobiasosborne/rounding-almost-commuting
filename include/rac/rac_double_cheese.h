/* rac_double_cheese.h — lemma:double-extra-cheese (main.tex:1803-1875), THE
 * multi-qubit pinching lemma of Section 5 (Layer 3 of
 * paper/DEPENDENCY_GRAPH.md). It is the bridge from the single-qubit pinch
 * (rac_pinch.h, thm:pinch) to the global rounding theorem
 * (thm:transforming-hamiltonian): it pinches a 2-local term on BOTH of its
 * qubits at once by independent one-local gapped pivots R_i, R_j, certifies the
 * resulting terms commute exactly (through the gapped pivots, by transitivity),
 * and bounds the per-term rounding error by 4(kappa_i/eta_i + kappa_j/eta_j).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1803-1816, statement):
 *   "Let H = sum_{(i,j) in E} h_{ij} be a 2-local Hamiltonian and for each
 *    i in [n], let P_i be either the identity superoperator or the pinching
 *    superoperator for some one-local operator R_i acting on qubit i. Suppose
 *    that for each i where P_i is not identity, Delta(R_i) >= eta_i and for all j,
 *        ||[R_i (x) I_j, h_{i,j}]|| <= kappa_i,
 *    for some parameters eta_i, kappa_i. Then the 2-local Hamiltonian
 *        H' = sum_{(i,j) in E} (P_i (x) P_j (x) id_{[n]\{i,j}})(h_{i,j})
 *    satisfies the following properties:
 *      1. For all i such that P_i is not identity, all the terms h'_{i,j}
 *         touching qubit i commute with each other, and with R_i.
 *      2. For all (i,j) in E,  ||h'_{i,j} - h_{i,j}|| <= 4(kappa_i/eta_i + kappa_j/eta_j)."
 *
 * PROOF (main.tex:1818-1875).
 *  (1) Commutativity. For terms h_{i,j}, h_{j,k} sharing qubit j, decompose
 *      (algebra-fact-pauli-decomposition) h_{i,j} = sum_a sigma_i^a (x) A_j^a,
 *      h_{j,k} = sum_b B_j^b (x) sigma_k^b. Then (main.tex:1832)
 *        [h'_{i,j}, h'_{j,k}] = sum_{a,b} P_i(sigma_i^a) (x) [P_j(A_j^a),P_j(B_j^b)]
 *                                          (x) P_k(sigma_k^b) = 0,
 *      because (thm:pinch) each P_j(A_j^a),P_j(B_j^b) commutes with R_j, and
 *      (lem:transitivity, R_j GAPPED) commuting with the same gapped R_j forces
 *      them to commute with each other. It is also evident each h'_{i,j} commutes
 *      with R_i (main.tex:1835).
 *  (2) Rounding error. By hypothesis ||[h_{i,j}, R_i (x) I_j]|| <= kappa_i, so by
 *      thm:comm-propagates-down (main.tex:1841) ||[A_i^a, R_i]|| <= kappa_i for
 *      each a. Then (main.tex:1850-1855)
 *        ||P_i(h_{i,j}) - h_{i,j}|| = || sum_a (P_i(A_i^a) - A_i^a) (x) sigma_j^a ||
 *          <= sum_a ||P_i(A_i^a) - A_i^a||
 *          = (1/Delta(R_i)) sum_a ||[A_i^a, R_i]||      (thm:pinch, exact)
 *          <= 4 kappa_i / Delta(R_i) <= 4 kappa_i / eta_i.
 *      If P_j is also not identity, the same bound on the second factor plus the
 *      triangle inequality and ||P_i(sigma)|| <= ||sigma|| = 1 (P_i positive
 *      unital hence op-norm contractive, EXTERNAL: Watrous Thm 6.12) give
 *        ||h'_{i,j} - h_{i,j}|| <= 4 kappa_i/eta_i + 4 kappa_j/eta_j.
 *
 * THE SUBSYSTEM PINCH (the operative primitive; Law 2 reuse of rac_pinch +
 * rac_pauli). (P_R (x) id)(h) acts on the FIRST tensor factor (qubit i = high
 * bit): decompose h = sum_a A^a (x) sigma^a (rac_local_pauli_decompose_d puts the
 * component A^a on the FIRST factor), pinch each A^a by R (rac_2x2_pinch_d),
 * recompose. (id (x) P_R)(h) pinches the SECOND factor: SWAP h's two factors,
 * pinch_first, swap back. (P_i (x) P_j)(h) = pinch_second(pinch_first(h,R_i),R_j);
 * if P_j is identity (R_j == NULL) only pinch_first runs.
 *
 * kappa AS A 4x4 COMMUTATOR NORM (the hypothesis input). kappa_i =
 * ||[R_i (x) I_j, h_{i,j}]|| is the OPERATOR norm of a 4x4 anti-Hermitian
 * commutator; computed as max|lambda(i*[.,.])| via the n=4 Hermitian op-norm
 * (rac_opnxn_opnorm_herm_d), the same i*C trick rac_comm_propagates uses, never
 * the M^dag M closed form (which §C8-straddles a sqrt when [.,.]^dag[.,.] is a
 * near-multiple of identity).
 *
 * STORAGE CONVENTION (rac.h, row-major; load-bearing tensor ordering).
 *  - 2x2 op            = length-4   [A00,A01,A10,A11],  A[i*2+j].
 *  - 4x4 two-qubit op  = length-16  over |i_s i_r> (qubit s = HIGH bit),
 *                        h[(2 i_s + i_r)*4 + (2 j_s + j_r)] (rac_pauli.h layout).
 *  - 8x8 three-qubit op= length-64  over |i_i i_j i_k>, index 4 i_i + 2 i_j + i_k,
 *                        so qubit i = HIGH bits, j = MIDDLE, k = LOW (the property-1
 *                        commutativity lift, matching rac_comm_propagates.h).
 *
 * GAPPED PRECONDITION (Rule 4, FINDINGS §C1). A pinch is only defined on a gapped
 * pivot: rac_2x2_pinch_d asserts Delta(R) > 0 while forming Pi. The lemma's
 * hypothesis Delta(R_i) >= eta_i is the macroscopic version; the eta floor lives
 * in the BOUND (dividing by eta_i, not by Delta), so the bound certifier asserts
 * eta_i > 0 and a non-identity pivot has a positive gap by construction.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb, certified balls; the rounding-error
 *    bound and the property-1 commutativity residual are certified. Primary
 *    cross-check: double vs arb@prec=53 (tests/test_double_cheese.c).
 */
#ifndef RAC_DOUBLE_CHEESE_H
#define RAC_DOUBLE_CHEESE_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* (P_R (x) id)(h): pinch the FIRST tensor factor (qubit i = high bit) of the 4x4
 * row-major two-qubit operator h by the 2x2 Hermitian gapped pivot R. out is 4x4
 * row-major; out must alias neither h nor R. Asserts (via rac_2x2_pinch_d) R
 * Hermitian and Delta(R) > 0. */
void rac_double_cheese_pinch_first_d(double _Complex out[16],
                                     const double _Complex h[16],
                                     const double _Complex R[4]);

/* (id (x) P_R)(h): pinch the SECOND tensor factor (qubit j = low bit) of h by R.
 * Same contract as pinch_first; realized by swapping the two factors,
 * pinch_first, swapping back. */
void rac_double_cheese_pinch_second_d(double _Complex out[16],
                                      const double _Complex h[16],
                                      const double _Complex R[4]);

/* (P_i (x) P_j)(h) = pinch_second(pinch_first(h, Ri), Rj). Ri / Rj are 2x2
 * gapped pivots, or NULL for the identity superoperator on that factor
 * (P_i = id). out is 4x4 row-major. Asserts each non-NULL pivot Hermitian +
 * gapped. */
void rac_double_cheese_apply_d(double _Complex out[16],
                               const double _Complex h[16],
                               const double _Complex *Ri,
                               const double _Complex *Rj);

/* kappa = ||[R (x) I, h]|| (which==0, R on the FIRST factor) or ||[I (x) R, h]||
 * (which==1, R on the SECOND factor), the lemma's hypothesis parameter
 * (main.tex:1805). The operator norm of the 4x4 anti-Hermitian commutator, via
 * max|lambda(i*[.,.])| (n=4 Hermitian op-norm). Asserts h, R Hermitian. */
double rac_double_cheese_kappa_d(const double _Complex h[16],
                                 const double _Complex R[4], int which);

/* PROPERTY 2 (rounding error, the deliverable, Law 3): form h' = (P_i (x) P_j)(h)
 * into out, and return the REALIZED ||h' - h||. Ri / Rj are 2x2 gapped pivots or
 * NULL (identity on that factor). For each non-NULL pivot the corresponding
 * eta (eta_i / eta_j) must be > 0 and <= Delta(R). ASSERTS the paper bound
 *     ||h' - h|| <= 4(kappa_i/eta_i + kappa_j/eta_j)         (main.tex:1815)
 * (scaled tolerance, fail-loud), where kappa_i = ||[R_i (x) I, h]|| and
 * kappa_j = ||[I (x) R_j, h]||; a NULL pivot contributes 0 to the bound. Returns
 * the realized error. */
double rac_double_cheese_term_d(double _Complex out[16],
                                const double _Complex h[16],
                                const double _Complex *Ri,
                                const double _Complex *Rj, double eta_i,
                                double eta_j);

/* PROPERTY 1 (exact commutativity, the cleanest oracle, main.tex:1813,1832):
 * given two terms hij (on qubits i,j) and hjk (on qubits j,k) sharing qubit j,
 * and gapped pivots Ri, Rj, Rk (each non-NULL here — the property is about pinched
 * terms), form h'_ij = (P_i (x) P_j)(hij), h'_jk = (P_j (x) P_k)(hjk), LIFT both
 * to 8x8 on (i,j,k) (i high, j middle, k low), and return ||[h'_ij_up, h'_jk_up]||.
 * The lemma guarantees this is EXACTLY 0; the test certifies <= ~1e-11. hij, hjk
 * are 4x4 row-major (hij on |i_i i_j>, hjk on |i_j i_k>). Asserts hij, hjk
 * Hermitian and each pivot gapped. */
double rac_double_cheese_commutes_up_d(const double _Complex hij[16],
                                       const double _Complex hjk[16],
                                       const double _Complex Ri[4],
                                       const double _Complex Rj[4],
                                       const double _Complex Rk[4]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* CERTIFIED PROPERTY 2: forms h' = (P_i (x) P_j)(h), the realized ||h' - h|| as
 * an arb ball `err`, and the bound 4(kappa_i/eta_i + kappa_j/eta_j) as a ball
 * `bound`, with kappa via the certified n=4 op-norm. Ri / Rj are 2x2 acb_mat_t
 * or NULL (identity factor). err, bound must be initialized arb_t. */
void rac_double_cheese_term_arb(arb_t err, arb_t bound, const acb_mat_t h,
                                const acb_mat_t Ri, const acb_mat_t Rj,
                                double eta_i, double eta_j, slong prec);

/* CERTIFIED PROPERTY 1: returns ||[h'_ij_up, h'_jk_up]|| as a verified arb ball
 * `res` (the lemma's exact-zero residual). hij, hjk are 4x4 acb_mat_t; Ri, Rj, Rk
 * are 2x2 acb_mat_t (each non-NULL). res must be initialized. */
void rac_double_cheese_commutes_up_arb(arb_t res, const acb_mat_t hij,
                                       const acb_mat_t hjk, const acb_mat_t Ri,
                                       const acb_mat_t Rj, const acb_mat_t Rk,
                                       slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_DOUBLE_CHEESE_H */
