/* rac_op_norm_ptrace.h — the partial-trace operator-norm bound, fact:op-norm-ptrace
 * (main.tex:1055), GENERAL-HERMITIAN version. Layer leaf "op-norm-ptrace"
 * (bead rac-iu1.3) of paper/DEPENDENCY_GRAPH.md; consumed by lem:opnorm-orthog-
 * components (main.tex:1483/1514).
 *
 * GROUND TRUTH (verbatim, main.tex:1056-1059, fact:op-norm-ptrace):
 *   "Let H_{1,2} = H_1 (x) H_2 be a bipartite Hilbert space, for two finite-
 *    dimensional complex Hilbert spaces H_1 and H_2 of dimension d_1 and d_2,
 *    respectfully. Then, it holds that
 *        ||rho_{1,2}|| >= (1/d_2) ||Tr_2(rho_{1,2})||,   for all rho_{1,2} in D(H_{1,2})."
 *   Proof (main.tex:1062-1074): by the variational characterization
 *   ||rho|| = max_{tau in D} Tr(rho tau) >= max_{sigma_1 in D} Tr(rho (sigma_1 (x) I_2/d_2))
 *           = (1/d_2) max_{sigma_1} Tr(Tr_2(rho) sigma_1) = (1/d_2) ||Tr_2(rho)||.
 *
 * DOMAIN (paper/FINDINGS.md §B2 — load-bearing). The paper STATES the fact for
 * density operators rho in D(H_{1,2}) (PSD, trace-1). The consumer
 * lem:opnorm-orthog-components (main.tex:1514) applies it to T†T, which is PSD but
 * generally NOT trace-1. The conclusion ||M|| >= (1/d_2)||Tr_2(M)|| holds for ALL
 * Hermitian (indeed all) M by the SAME homogeneous variational argument: both
 * sides scale linearly in M, so dividing by ||M|| reduces to the trace-1 case (or
 * directly: ||M|| = max_{tau in D} |Tr(M tau)| >= |Tr(M (sigma_1* (x) I_2/d_2))|
 * for the optimal sigma_1*). We implement and certify the GENERAL-HERMITIAN form;
 * here d_1 = d_2 = 2 and M is a 4x4 Hermitian (qubit s = first/high factor "1",
 * qubit r = second/low factor "2"; Tr_2 = Tr over qubit r).
 *
 * STORAGE CONVENTION (rac.h, row-major). A 4x4 two-qubit operator is a length-16
 * row-major `double _Complex` buffer over |i_s i_r> with
 *   row = 2*i_s + i_r,  col = 2*j_s + j_r,  M[row*4 + col] = <i_s i_r|M|j_s j_r>,
 * so qubit s ("system 1") is the HIGH bit and qubit r ("system 2") the LOW bit.
 * The reduced operator Tr_2(M) is a 2x2 row-major buffer [R00,R01,R10,R11] on
 * qubit s, the DIRECT block contraction
 *   (Tr_2 M)_{i_s j_s} = sum_{k_r} M[(2 i_s + k_r)*4 + (2 j_s + k_r)].
 * CROSS-CHECK (tests/test_op_norm_ptrace.c): this equals 2 * A_s^(0), the
 * I-component of rac_local_pauli_decompose_d, since A_s^(0) = (1/2) Tr_r(M).
 *
 * REALIZATION (Law 2 — reuse the FROZEN op-norm primitives, no hand-rolled LA).
 *   lhs ||M||        := rac_op4x4_opnorm_herm_d / rac_op4x4_opnorm_herm_arb
 *   ||Tr_2(M)||      := rac_2x2_opnorm_herm_d / rac_2x2_opnorm_herm_arb on Tr_2(M)
 *   rhs              := ||Tr_2(M)|| / d_2   (d_2 = 2)
 *   check            := certify lhs >= rhs (the inequality IS the spec, Law 3).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb, certified balls; the check is a
 *    RIGOROUS comparison (the rhs ball is provably <= the lhs ball).
 * Primary cross-check: double vs arb@prec=53 (tests/test_op_norm_ptrace.c).
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). The op-norm primitives
 * assert M (and Tr_2 M) Hermitian; the check routine additionally asserts the
 * paper inequality lhs >= rhs (a scaled tolerance), so a violated bound aborts
 * loudly rather than returning a wrong "ok". No spectral precondition (op-norm of
 * a Hermitian is defined on any spectrum, degenerate or not).
 */
#ifndef RAC_OP_NORM_PTRACE_H
#define RAC_OP_NORM_PTRACE_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* Partial trace over qubit r (system 2) of a 4x4 row-major M into a 2x2 row-major
 * out on qubit s: out_{i_s j_s} = sum_{k_r} M[(2 i_s + k_r)*4 + (2 j_s + k_r)].
 * No Hermiticity precondition (linear; defined for any M). */
void rac_op_norm_ptrace_tr2_d(double _Complex out[4], const double _Complex M[16]);

/* The bound's right-hand side rhs = (1/d_2) ||Tr_2(M)||, d_2 = 2: computes
 * Tr_2(M) then rac_2x2_opnorm_herm_d on it (asserts Tr_2(M) Hermitian, which
 * holds when M is). */
double rac_op_norm_ptrace_rhs_d(const double _Complex M[16]);

/* CERTIFICATION of fact:op-norm-ptrace (the deliverable, Law 3 the-bound-is-the-
 * spec): asserts M Hermitian, computes lhs = ||M|| (rac_op4x4_opnorm_herm_d) and
 * rhs = (1/d_2)||Tr_2(M)||, ASSERTS lhs >= rhs (scaled tolerance, fail-loud), and
 * returns 1 when the bound holds. */
int rac_op_norm_ptrace_check_d(const double _Complex M[16]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* Tr_2(M) as a 2x2 acb_mat_t (block contraction). out must be an initialized
 * 2x2 acb_mat_t; M a 4x4 acb_mat_t. */
void rac_op_norm_ptrace_tr2_arb(acb_mat_t out, const acb_mat_t M, slong prec);

/* lhs = ||M|| as a certified arb ball (rac_op4x4_opnorm_herm_arb). out init. */
void rac_op_norm_ptrace_lhs_arb(arb_t out, const acb_mat_t M, slong prec);

/* rhs = (1/d_2)||Tr_2(M)|| as a certified arb ball (rac_2x2_opnorm_herm_arb on
 * Tr_2(M), then divide by d_2 = 2). out must be an initialized arb_t. */
void rac_op_norm_ptrace_rhs_arb(arb_t out, const acb_mat_t M, slong prec);

/* CERTIFIED check of fact:op-norm-ptrace: returns 1 iff the lhs ball is RIGOROUSLY
 * >= the rhs ball (i.e. lower(lhs) >= upper(rhs), arb_ge on the balls), else 0.
 * Asserts M (numerically) Hermitian. A return of 0 means the precision was too
 * low to certify, NOT that the bound is false. */
int rac_op_norm_ptrace_check_arb(const acb_mat_t M, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_OP_NORM_PTRACE_H */
