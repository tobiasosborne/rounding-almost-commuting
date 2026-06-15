/* rac_opnorm_orthog.c — double-path realization of lem:opnorm-orthog-components
 * (main.tex:1483), the operator-norm lower bound from orthogonal Pauli components.
 * Certifies, for a 4x4 Hermitian T decomposed about qubit s into the four local
 * Pauli components M_alpha = A_s^(alpha) (T = sum_alpha M_alpha (x) sigma_r^(alpha)):
 *   ||T|| >= ||M_alpha||           for every alpha       (main.tex:1493-1497)
 * and exposes the proof's CORE IDENTITY (main.tex:1510-1513, with d_2 = 2):
 *   Tr_2[T^dag T] = 2 sum_alpha M_alpha^dag M_alpha.
 * The arb (certified) path lives in rac_opnorm_orthog_arb.c (Rule 10, <=200 LOC).
 *
 * REALIZATION (Law 2 — reuse the FROZEN primitives, no hand-rolled LA).
 *   M_alpha = A_s^(alpha)  via rac_local_pauli_decompose_d (rac_pauli.h)
 *   ||T||                  via rac_op4x4_opnorm_herm_d (rac_op4x4.h, asserts Herm)
 *   ||M_alpha||            via rac_2x2_opnorm_d (rac_qubit2x2.h, general SVD norm)
 *   core RHS               2 sum_alpha M_alpha^dag M_alpha (the d_2 = 2 factor)
 *   check: assert ||T|| >= ||M_alpha|| for every alpha, return slack[alpha] >= 0.
 * The core RHS is cross-checked against the LHS Tr_2[T^dag T] (the frozen
 * rac_op_norm_ptrace_tr2_d on T^dag T) in tests/test_opnorm_orthog.c.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): rac_op4x4_opnorm_herm_d asserts T Hermitian;
 * the check asserts the paper inequality ||T|| >= ||M_alpha|| to a scaled
 * tolerance for EVERY alpha, so a VIOLATED bound aborts loudly (never a silent
 * "ok"). No spectral precondition (op-norms are defined on any spectrum).
 */
#include "rac/rac_opnorm_orthog.h"

#include "rac/rac_op4x4.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"

#include <assert.h>
#include <math.h>

#define RAC_ORTHOG_D2 2.0 /* d_2 = dim H_r = 2 (the Pauli observables N_alpha) */

void rac_opnorm_orthog_core_d(double _Complex out[4],
                              double _Complex M[4][4])
{
    /* out = d_2 * sum_alpha M_alpha^dag M_alpha (d_2 = 2). Each M_alpha is a 2x2
     * row-major buffer on qubit s; (M^dag M)_{ij} = sum_k conj(M[k,i]) M[k,j]. */
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            double _Complex acc = 0;
            for (int a = 0; a < 4; a++)
                for (int k = 0; k < 2; k++)
                    acc += conj(M[a][k * 2 + i]) * M[a][k * 2 + j];
            out[i * 2 + j] = RAC_ORTHOG_D2 * acc;
        }
}

int rac_opnorm_orthog_lower_d(const double _Complex T[16], double slack[4])
{
    double normT = rac_op4x4_opnorm_herm_d(T); /* ||T||, asserts T Hermitian */

    double _Complex As[4][4];
    rac_local_pauli_decompose_d(As, T); /* M_alpha = A_s^(alpha) */

    /* tolerance scaled by ||T|| so the >= comparison is meaningful at any scale;
     * a genuine violation (e.g. claiming ||T|| >= ||sum M|| instead) exceeds it. */
    double tol = 1e-12 * (normT > 1.0 ? normT : 1.0);
    for (int a = 0; a < 4; a++) {
        double normM = rac_2x2_opnorm_d(As[a]); /* ||M_alpha|| (general SVD norm) */
        assert(normT >= normM - tol &&
               "lem:opnorm-orthog: ||T|| >= ||M_alpha|| VIOLATED for some alpha");
        slack[a] = normT - normM; /* >= 0 (up to tol) */
    }
    return 1;
}
