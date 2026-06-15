/* rac_op_norm_ptrace.c — double-path realization of fact:op-norm-ptrace
 * (main.tex:1055), GENERAL-HERMITIAN version (paper/FINDINGS.md §B2). Certifies
 *   ||M|| >= (1/d_2) ||Tr_2(M)||           (main.tex:1056-1059, with d_2 = 2)
 * for a 4x4 Hermitian M on qubits s (system 1, high bit) and r (system 2, low
 * bit), where Tr_2 traces out qubit r. The arb (certified) path lives in
 * rac_op_norm_ptrace_arb.c so each file stays under the ~200 LOC limit (Rule 10).
 *
 * REALIZATION (Law 2 — reuse the FROZEN op-norm primitives, no hand-rolled LA).
 *   Tr_2(M)_{i_s j_s} = sum_{k_r} M[(2 i_s + k_r)*4 + (2 j_s + k_r)]   (block contraction)
 *   lhs = ||M||       via rac_op4x4_opnorm_herm_d  (= max_i |lambda_i|)
 *   rhs = (1/d_2)||Tr_2 M|| via rac_2x2_opnorm_herm_d  (= max(|lmin|,|lmax|))
 *   check: assert lhs >= rhs (the inequality IS the spec, Law 3).
 * The block-contraction Tr_2 is cross-checked in tests against the independent
 * route Tr_2(M) = 2*A_s^(0) from rac_local_pauli_decompose_d (A_s^(0)=(1/2)Tr_r M).
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): the op-norm primitives assert Hermiticity;
 * the check asserts the paper inequality lhs >= rhs to a scaled tolerance, so a
 * VIOLATED bound aborts loudly (it never silently returns "ok"). No spectral
 * precondition (max|lambda| is defined on any spectrum).
 */
#include "rac/rac_op_norm_ptrace.h"

#include "rac/rac_op4x4.h"
#include "rac/rac_qubit2x2.h"

#include <assert.h>
#include <math.h>

#define RAC_PTRACE_D2 2.0 /* d_2 = dim H_2 = 2 (qubit r) */

void rac_op_norm_ptrace_tr2_d(double _Complex out[4], const double _Complex M[16])
{
    /* out_{i_s j_s} = sum_{k_r in {0,1}} M[(2 i_s + k_r)*4 + (2 j_s + k_r)]. */
    for (int is = 0; is < 2; is++)
        for (int js = 0; js < 2; js++) {
            double _Complex acc = 0;
            for (int kr = 0; kr < 2; kr++)
                acc += M[(2 * is + kr) * 4 + (2 * js + kr)];
            out[is * 2 + js] = acc;
        }
}

double rac_op_norm_ptrace_rhs_d(const double _Complex M[16])
{
    double _Complex R[4];
    rac_op_norm_ptrace_tr2_d(R, M);
    /* ||Tr_2 M|| asserts R Hermitian (holds when M is); divide by d_2. */
    return rac_2x2_opnorm_herm_d(R) / RAC_PTRACE_D2;
}

int rac_op_norm_ptrace_check_d(const double _Complex M[16])
{
    double lhs = rac_op4x4_opnorm_herm_d(M);   /* ||M||, asserts M Hermitian */
    double rhs = rac_op_norm_ptrace_rhs_d(M);  /* (1/d_2)||Tr_2 M|| */

    /* fail-loud on a VIOLATED bound (Rule 4/5: assert the paper inequality, not
     * "no crash"). Tolerance scaled by the magnitude so it is meaningful at any
     * scale; a genuine violation (e.g. a dropped 1/d_2) exceeds it grossly. */
    double scale = (lhs > rhs ? lhs : rhs);
    double tol = 1e-12 * (scale > 1.0 ? scale : 1.0);
    assert(lhs >= rhs - tol &&
           "fact:op-norm-ptrace: ||M|| >= (1/d_2)||Tr_2 M|| VIOLATED");
    return 1;
}
