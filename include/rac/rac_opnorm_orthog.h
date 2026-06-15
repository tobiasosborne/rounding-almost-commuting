/* rac_opnorm_orthog.h — the operator-norm lower bound from orthogonal Pauli
 * components, lem:opnorm-orthog-components (main.tex:1483). Layer leaf
 * "opnorm-orthog" (bead rac-iu1.5) of paper/DEPENDENCY_GRAPH.md; built on
 * fact:op-norm-ptrace (rac_op_norm_ptrace.h, bead rac-iu1.3) and the local Pauli
 * decomposition (rac_pauli.h). Consumed by thm:comm-propagates-down
 * (main.tex:1534) and thm:snapping-2-local-hamiltonian-term (main.tex:1570),
 * which both need ||h_{s,r}|| >= ||A_s^(alpha)|| to push a global commutator
 * bound down onto each local Pauli component.
 *
 * GROUND TRUTH (verbatim, main.tex:1483-1498, lem:opnorm-orthog-components):
 *   "Let {M_i}_i subseteq C^{d_1 x d_1}, and let {N_i}_i subseteq C^{d_2 x d_2}
 *    be Hermitian binary observables satisfying
 *        N_i^2 = I_{d_2}   and   Tr[N_i N_j] = d_2 delta_{i,j}.
 *    Then, any operator of the form  T = sum_i M_i (x) N_i  satisfies
 *        ||T|| >= ||M_i||,   for every i."
 * PROOF (main.tex:1500-1533): T^dag T = sum_{ij} M_i^dag M_j (x) N_i N_j; the
 * Hilbert-Schmidt orthogonality Tr[N_i N_j] = d_2 delta_{ij} gives the CORE
 * IDENTITY
 *        Tr_2[T^dag T] = d_2 sum_i M_i^dag M_i           (main.tex:1510-1513);
 * fact:op-norm-ptrace then yields ||T||^2 = ||T^dag T|| >= (1/d_2)||Tr_2[T^dag T]||
 * = ||sum_i M_i^dag M_i||; and since each M_j^dag M_j succeq 0,
 * sum_j M_j^dag M_j succeq M_i^dag M_i, so ||sum_j M_j^dag M_j|| >= ||M_i^dag M_i||
 * = ||M_i||^2. Hence ||T|| >= ||M_i|| for every i.
 *
 * OUR QUBIT USE (main.tex:1536-1541, thm:comm-propagates-down). d_1 = d_2 = 2;
 * N_alpha = the Pauli sigma^(alpha) (Hermitian, sigma^2 = I, Tr[sigma_a sigma_b]
 * = 2 delta_ab = d_2 delta_ab); M_alpha = the local components A_s^(alpha) of the
 * Pauli decomposition h_{s,r} = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)
 * (rac_pauli.h, algebra-fact-pauli-decomposition). So T = h_{s,r} is a 4x4
 * two-qubit operator and M_alpha = A_s^(alpha) the four 2x2 local components.
 * (When h_{s,r} is Hermitian the A_s^(alpha) are Hermitian too, main.tex:1442;
 * we nonetheless take their op-norm via the GENERAL singular-value routine
 * rac_2x2_opnorm_d, so the surface stays correct for non-Hermitian components.)
 *
 * STORAGE CONVENTION (rac.h, row-major). A 4x4 two-qubit operator is a length-16
 * row-major `double _Complex` buffer over |i_s i_r> (qubit s = high bit / first
 * tensor factor, qubit r = low bit / second factor), T[(2 i_s + i_r)*4 +
 * (2 j_s + j_r)] = <i_s i_r|T|j_s j_r>. The four components M_alpha and the 2x2
 * reduced operator Tr_2[T^dag T] are length-4 row-major buffers on qubit s.
 *
 * REALIZATION (Law 2 — reuse the FROZEN primitives, no hand-rolled LA).
 *   M_alpha = A_s^(alpha)            via rac_local_pauli_decompose_d (rac_pauli.h)
 *   ||T||                            via rac_op4x4_opnorm_herm_d (rac_op4x4.h)
 *   ||M_alpha||                      via rac_2x2_opnorm_d (rac_qubit2x2.h, general)
 *   Tr_2[T^dag T] (core identity)    via rac_op_norm_ptrace_tr2_d (rac_op_norm_ptrace.h)
 *   check: assert ||T|| >= ||M_alpha|| for every alpha (the bound IS the spec,
 *          Law 3), returning the four slacks ||T|| - ||M_alpha|| >= 0.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb, certified balls; the lower-bound
 *    check is a RIGOROUS comparison (the ||M_alpha|| ball is provably <= the ||T||
 *    ball, arb_ge). The core identity is certified to a tight ball.
 * Primary cross-check: double vs arb@prec=53 (tests/test_opnorm_orthog.c).
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). rac_op4x4_opnorm_herm_d
 * asserts T Hermitian (the qubit use-case); the check routine additionally asserts
 * the paper inequality ||T|| >= ||M_alpha|| for every alpha to a scaled tolerance,
 * so a violated bound aborts loudly. No spectral precondition (op-norms of any
 * spectrum, degenerate or not, are well defined here).
 */
#ifndef RAC_OPNORM_ORTHOG_H
#define RAC_OPNORM_ORTHOG_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* The proof's CORE IDENTITY (main.tex:1510-1513), realized as the RHS:
 *   out = 2 * sum_{alpha=0}^3 M_alpha^dag M_alpha   (d_2 = 2),
 * a 2x2 row-major buffer on qubit s, from the four local components M_alpha
 * (each row-major length-4). The test certifies this equals the LHS
 * Tr_2[T^dag T] (rac_op_norm_ptrace_tr2_d on T^dag T). M is read-only; it is not
 * declared `const ... [4][4]` because ISO C (pre-C2x) then rejects passing a
 * plain `double _Complex[4][4]` without a cast (the nested-array qualifier rule,
 * same as rac_local_pauli_recompose_d in rac_pauli.h). */
void rac_opnorm_orthog_core_d(double _Complex out[4],
                              double _Complex M[4][4]);

/* CERTIFICATION of lem:opnorm-orthog-components (the deliverable, Law 3): given a
 * 4x4 HERMITIAN T (row-major length-16), decomposes it into the four local Pauli
 * components M_alpha = A_s^(alpha), computes lhs = ||T|| (rac_op4x4_opnorm_herm_d)
 * and, for each alpha, ||M_alpha|| (rac_2x2_opnorm_d), ASSERTS lhs >= ||M_alpha||
 * (scaled tolerance, fail-loud), and writes slack[alpha] = ||T|| - ||M_alpha||
 * (>= 0) for alpha = 0..3. Returns 1 when the bound holds for every alpha.
 * Asserts T Hermitian (via the 4x4 op-norm primitive). */
int rac_opnorm_orthog_lower_d(const double _Complex T[16], double slack[4]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* out = 2 * sum_{alpha=0}^3 M_alpha^dag M_alpha as a 2x2 acb_mat_t (the core
 * identity's RHS). out must be an initialized 2x2 acb_mat_t; M a length-4 array
 * of initialized 2x2 acb_mat_t. */
void rac_opnorm_orthog_core_arb(acb_mat_t out, acb_mat_t M[4], slong prec);

/* lhs = ||T|| as a certified arb ball (rac_op4x4_opnorm_herm_arb). T a 4x4
 * acb_mat_t; out an initialized arb_t. Asserts T (numerically) Hermitian. */
void rac_opnorm_orthog_normT_arb(arb_t out, const acb_mat_t T, slong prec);

/* CERTIFIED check of lem:opnorm-orthog-components: decomposes T into the four
 * local Pauli components, forms ||T|| and each ||M_alpha|| as arb balls, and
 * returns 1 iff the ||T|| ball is RIGOROUSLY >= every ||M_alpha|| ball (arb_ge on
 * the balls), else 0. Asserts T (numerically) Hermitian. A return of 0 means the
 * precision was too low to certify, NOT that the bound is false. */
int rac_opnorm_orthog_lower_arb(const acb_mat_t T, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_OPNORM_ORTHOG_H */
