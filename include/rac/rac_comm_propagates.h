/* rac_comm_propagates.h — thm:comm-propagates-down (main.tex:1534), the KEY
 * local-to-global theorem of Section 4: a 2-qubit commutator bound on a SHARED
 * qubit s propagates DOWN to a bound on every 2x2 Pauli-component commutator.
 * Leaf "comm-propagates" (bead rac-iu1.8) of paper/DEPENDENCY_GRAPH.md; built on
 * the general n x n op-norm (rac_opnxn.h, n=8 for the 3-qubit commutator), the
 * local Pauli decomposition (rac_pauli.h), the 2x2 commutator (rac_qubit2x2.h),
 * and lem:opnorm-orthog-components (rac_opnorm_orthog.h, the ||T|| >= ||M_i||
 * lower bound the proof invokes).
 *
 * GROUND TRUTH (verbatim, main.tex:1536-1541, theorem statement; the §D1 H/h
 * case slip in paper/FINDINGS.md notes that "H_{s,r}" and "h_{s,r}" denote the
 * SAME object — lowercase used here):
 *   "Let h_{s,r} and h_{s,q} be two 2-qubit linear operators on a shared qubit
 *    with index s. ... these can be written as
 *        h_{s,r} = sum_{alpha=0}^3 A_s^(alpha) (x) sigma_r^(alpha)
 *        h_{s,q} = sum_{beta=0}^3  B_s^(beta)  (x) sigma_q^(beta)
 *    for ensembles of 2 x 2 complex matrices {A_s^(alpha)} and {B_s^(beta)}.
 *    Then, if ||[H_{s,r}, H_{s,q}]|| <= eps, for some eps >= 0, this implies that
 *    ||[A_s^(alpha), B_s^(beta)]|| <= eps, for all alpha, beta."
 *
 * PROOF (verbatim core, main.tex:1543-1566). Lift to 3 qubits (s,r,q) with an
 * identity on the unaffected qubit:
 *   h_{s,r} = sum_alpha A_s^(alpha) (x) sigma_r^(alpha) (x) I_q
 *   h_{s,q} = sum_beta  B_s^(beta)  (x) I_r (x) sigma_q^(beta)
 * Then (main.tex:1556-1560)
 *   [h_{s,r}, h_{s,q}] = sum_{alpha,beta} [A_s^(alpha), B_s^(beta)]
 *                                          (x) (sigma_r^(alpha) (x) sigma_q^(beta)).
 * By fact:pauli-properties the 16 {sigma_r^(alpha) (x) sigma_q^(beta)} are
 * pairwise-orthogonal Hermitian binary observables on H_r (x) H_q (each squares
 * to I, Tr[(sig(x)sig)(sig(x)sig)] = 4 delta), so lem:opnorm-orthog-components
 * (with d_2 = 4) gives, for each (alpha,beta) (main.tex:1562-1564),
 *   ||[A_s^(alpha), B_s^(beta)]|| <= ||[h_{s,r}, h_{s,q}]|| <= eps.
 *
 * STORAGE CONVENTION (rac.h, row-major; load-bearing tensor ordering).
 *  - 2x2 op            = length-4   [A00,A01,A10,A11],  A[i*2+j].
 *  - 4x4 two-qubit op  = length-16  over |i_s i_r> (qubit s = HIGH bit),
 *                        h[(2 i_s + i_r)*4 + (2 j_s + j_r)] (rac_pauli.h layout).
 *  - 8x8 three-qubit op= length-64  over |i_s i_r i_q>, index 4 i_s + 2 i_r + i_q,
 *                        so qubit s = HIGH bits, r = MIDDLE, q = LOW.
 * THE LIFT (the ordering is the load-bearing choice, cross-checked by the proof
 * identity in tests/test_comm_propagates.c):
 *   h_{s,r}_up = h_{s,r} (x) I_q          (h_{s,r} on the high two slots s,r;
 *                                          I on the LOW slot q)
 *   h_{s,q}_up = sum_beta B_s^(beta) (x) I_r (x) sigma_q^(beta)
 *                                         (B on HIGH slot s, I on MIDDLE slot r,
 *                                          sigma on LOW slot q)
 * The lifted commutator C = [h_{s,r}_up, h_{s,q}_up] is an 8x8 Hermitian-times-i
 * (anti-Hermitian) operator; ||C|| = ||[h_{s,r}, h_{s,q}]|| because the lift only
 * tensors in identities, which do not change the operator norm.
 *
 * REALIZATION (Law 2 — reuse the FROZEN primitives, no hand-rolled LA).
 *   A^(alpha), B^(beta)         via rac_local_pauli_decompose_d/_arb (rac_pauli.h)
 *   the lift's sigma_q^(beta)   via rac_pauli_d/_arb (rac_pauli.h)
 *   C = [.,.] (8x8)             explicit 8x8 matmul (PQ - QP); C is anti-Hermitian
 *   ||C||                       via rac_opnxn_opnorm_herm_d/_arb at n=8 (i*C is
 *                               Hermitian, so ||i*C|| = ||C|| = max|lambda(iC)|)
 *   [A^(alpha),B^(beta)] (2x2)  via rac_2x2_commutator_d/_arb
 *   ||[A^(alpha),B^(beta)]||    via rac_2x2_commutator_norm_d (general SVD norm)
 *   check: assert ||[A^al,B^be]|| <= ||C|| for every (alpha,beta) (the bound IS
 *          the spec, Law 3), the 16 norms laid out as cmp[4*alpha + beta].
 *
 * OP-NORM OF AN ANTI-HERMITIAN VIA i*C. The commutator of two Hermitians is
 * anti-Hermitian (C^dag = -C), so its op-norm is NOT max|lambda(C)| directly
 * (the eigenvalues are imaginary). We feed i*C, which IS Hermitian, to the
 * n=8 Hermitian op-norm: ||i*C|| = ||C|| (unitary scalar i preserves the norm)
 * and i*C's eigenvalues are real. This is the same trick the 2x2 commutator
 * routines use; here it is done at n=8.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb, certified balls; the per-pair check
 *    is a RIGOROUS comparison (each ||[A,B]|| ball provably <= the ||C|| ball).
 * Primary cross-check: double vs arb@prec=53 (tests/test_comm_propagates.c).
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). The inputs h_{s,r},
 * h_{s,q} are asserted Hermitian (the theorem's qubit setting, main.tex:1535
 * comment / 1442); the n=8 op-norm asserts i*C Hermitian; the check asserts the
 * paper inequality ||[A^al,B^be]|| <= ||C|| for every (alpha,beta) to a scaled
 * tolerance, so a VIOLATED bound aborts loudly. No spectral precondition
 * (op-norms are defined on any spectrum, degenerate or not).
 */
#ifndef RAC_COMM_PROPAGATES_H
#define RAC_COMM_PROPAGATES_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* The lifted 8x8 commutator C = [h_{s,r}_up, h_{s,q}_up] (main.tex:1556-1560),
 * row-major length-64 over |i_s i_r i_q> (s = high, r = middle, q = low). hsr and
 * hsq are 4x4 row-major two-qubit operators (|i_s i_r>, qubit s = high). Builds
 * the two lifts (hsr (x) I_q; sum_beta B^(beta) (x) I_r (x) sigma_q^(beta)) and
 * returns their commutator. Asserts hsr, hsq Hermitian. Exposed so the test can
 * cross-check it against the Pauli-Kron RHS sum_{al,be} [A,B](x)(sig(x)sig). */
void rac_comm_propagates_lift_comm_d(double _Complex C[64],
                                     const double _Complex hsr[16],
                                     const double _Complex hsq[16]);

/* CERTIFICATION of thm:comm-propagates-down (the deliverable, Law 3): given two
 * 4x4 HERMITIAN two-qubit operators hsr, hsq on a shared qubit s, forms the
 * lifted commutator norm *cnorm = ||C|| = ||[h_{s,r},h_{s,q}]|| (rac_opnxn at
 * n=8 on i*C) and, for every (alpha,beta), cmp[4*alpha+beta] =
 * ||[A_s^(alpha), B_s^(beta)]|| (rac_2x2_commutator_norm_d), ASSERTS
 * cmp[4*alpha+beta] <= *cnorm (scaled tolerance, fail-loud). Returns 1 when the
 * bound holds for all 16 pairs. cmp must have room for 16 doubles; cnorm a
 * single double. Asserts hsr, hsq Hermitian. */
int rac_comm_propagates_down_d(const double _Complex hsr[16],
                               const double _Complex hsq[16],
                               double *cnorm, double cmp[16]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* out = ||C|| = ||[h_{s,r}, h_{s,q}]|| as a certified arb ball, via the n=8
 * Hermitian op-norm of i*C (rac_opnxn_opnorm_herm_arb). hsr, hsq are 4x4
 * acb_mat_t (|i_s i_r> basis, qubit s = high). out must be an initialized arb_t.
 * Asserts hsr, hsq (numerically) Hermitian. */
void rac_comm_propagates_normC_arb(arb_t out, const acb_mat_t hsr,
                                   const acb_mat_t hsq, slong prec);

/* CERTIFIED check of thm:comm-propagates-down: forms ||C|| and each of the 16
 * ||[A_s^(alpha), B_s^(beta)]|| as arb balls, and returns 1 iff the ||C|| ball is
 * RIGOROUSLY >= every ||[A,B]|| ball (arb_ge on the balls), else 0. hsr, hsq are
 * 4x4 acb_mat_t. Asserts hsr, hsq (numerically) Hermitian. A return of 0 means
 * the precision was too low to certify, NOT that the bound is false. */
int rac_comm_propagates_down_arb(const acb_mat_t hsr, const acb_mat_t hsq,
                                 slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_COMM_PROPAGATES_H */
