/* rac_comm_propagates.c — double-path realization of thm:comm-propagates-down
 * (main.tex:1534), the local-to-global theorem that pushes a 2-qubit commutator
 * bound down onto every 2x2 Pauli-component commutator. Certifies, for two 4x4
 * Hermitian two-qubit operators h_{s,r}, h_{s,q} on a shared qubit s:
 *   ||[A_s^(alpha), B_s^(beta)]|| <= ||[h_{s,r}, h_{s,q}]||   for all alpha,beta
 *                                                            (main.tex:1562-1564)
 * by LIFTING to 3 qubits and forming the lifted commutator C, then comparing each
 * 2x2 component commutator norm to ||C||. The arb (certified) path lives in
 * rac_comm_propagates_arb.c (Rule 10, <=200 LOC).
 *
 * THE LIFT (load-bearing tensor ordering, |i_s i_r i_q>, s = high bit; cross-
 * checked by the proof identity in tests/test_comm_propagates.c):
 *   h_{s,r}_up = h_{s,r} (x) I_q                  (high two slots s,r; I low slot q)
 *   h_{s,q}_up = sum_beta B_s^(beta) (x) I_r (x) sigma_q^(beta)
 *                                                 (B high s, I middle r, sigma low q)
 *   C = [h_{s,r}_up, h_{s,q}_up]                  (main.tex:1556-1560)
 *
 * REALIZATION (Law 2 — reuse the FROZEN primitives, no hand-rolled LA).
 *   A^(alpha), B^(beta)        via rac_local_pauli_decompose_d (rac_pauli.h)
 *   sigma_q^(beta)             via rac_pauli_d (rac_pauli.h)
 *   ||C|| = max|lambda(i*C)|   via rac_opnxn_opnorm_herm_d at n=8 (i*C Hermitian)
 *   [A^al,B^be], its norm      via rac_2x2_commutator_d / _norm_d (rac_qubit2x2.h)
 *   check: assert ||[A^al,B^be]|| <= ||C|| for every (alpha,beta), cmp[4*al+be].
 *
 * WHY i*C: [Herm,Herm] is anti-Hermitian (C^dag = -C), eigenvalues imaginary, so
 * the n=8 Hermitian op-norm does not apply to C directly. i*C IS Hermitian and
 * ||i*C|| = ||C|| (unitary scalar). Same trick rac_2x2_opnorm uses, at n=8.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): asserts hsr, hsq Hermitian; rac_opnxn asserts
 * i*C Hermitian; the check asserts the paper inequality ||[A^al,B^be]|| <= ||C||
 * to a scaled tolerance for EVERY (alpha,beta), so a VIOLATED bound aborts loudly.
 * No spectral precondition (op-norms are defined on any spectrum).
 */
#include "rac/rac_comm_propagates.h"

#include "rac/rac_opnxn.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"

#include <assert.h>
#include <complex.h>
#include <math.h>

#define RAC_HERM_TOL 1e-9

/* assert a 4x4 row-major operator is Hermitian (scaled tolerance). */
static void assert_herm16(const double _Complex H[16])
{
    double scale = 0.0;
    for (int k = 0; k < 16; k++) {
        double v = cabs(H[k]);
        if (v > scale) scale = v;
    }
    double tol = RAC_HERM_TOL * (scale > 1.0 ? scale : 1.0);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            assert(cabs(H[i * 4 + j] - conj(H[j * 4 + i])) <= tol &&
                   "rac_comm_propagates: input h not Hermitian");
}

/* lift a 4x4 op X on (s,r) to 8x8 X (x) I_q on (s,r,q): the high two qubits carry
 * X, the low qubit q carries I. Index |i_s i_r i_q> = 4 i_s + 2 i_r + i_q, so the
 * 4x4 (s,r) index is 2 i_s + i_r = (8x8 index) >> 1, and q must match (i_q=j_q). */
static void lift_sr(double _Complex up[64], const double _Complex X[16])
{
    for (int k = 0; k < 64; k++) up[k] = 0;
    for (int srow = 0; srow < 4; srow++)      /* 2 i_s + i_r */
        for (int scol = 0; scol < 4; scol++)  /* 2 j_s + j_r */
            for (int iq = 0; iq < 2; iq++)     /* I_q: i_q = j_q */
                up[(2 * srow + iq) * 8 + (2 * scol + iq)] = X[srow * 4 + scol];
}

/* lift h_{s,q} to 8x8 sum_beta B^(beta) (x) I_r (x) sigma_q^(beta): B on the high
 * slot s, I on the MIDDLE slot r, sigma_q on the LOW slot q. Index 4 i_s+2 i_r+i_q. */
static void lift_sq(double _Complex up[64], double _Complex B[4][4])
{
    for (int k = 0; k < 64; k++) up[k] = 0;
    for (int be = 0; be < 4; be++) {
        double _Complex sq[4];
        rac_pauli_d(sq, be);                       /* sigma_q^(beta) */
        for (int is = 0; is < 2; is++)
            for (int js = 0; js < 2; js++)
                for (int ir = 0; ir < 2; ir++)     /* I_r: i_r = j_r */
                    for (int iq = 0; iq < 2; iq++)
                        for (int jq = 0; jq < 2; jq++)
                            up[(4 * is + 2 * ir + iq) * 8 + (4 * js + 2 * ir + jq)] +=
                                B[be][is * 2 + js] * sq[iq * 2 + jq];
    }
}

void rac_comm_propagates_lift_comm_d(double _Complex C[64],
                                     const double _Complex hsr[16],
                                     const double _Complex hsq[16])
{
    assert_herm16(hsr);
    assert_herm16(hsq);

    double _Complex B[4][4];
    rac_local_pauli_decompose_d(B, hsq); /* B^(beta) on qubit s */

    double _Complex P[64], Q[64];
    lift_sr(P, hsr);                     /* h_{s,r}_up = hsr (x) I_q */
    lift_sq(Q, B);                       /* h_{s,q}_up = sum B(x)I_r(x)sigma_q */

    /* C = [P,Q] = PQ - QP (8x8 matmul). */
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++) {
            double _Complex pq = 0, qp = 0;
            for (int k = 0; k < 8; k++) {
                pq += P[i * 8 + k] * Q[k * 8 + j];
                qp += Q[i * 8 + k] * P[k * 8 + j];
            }
            C[i * 8 + j] = pq - qp;
        }
}

int rac_comm_propagates_down_d(const double _Complex hsr[16],
                               const double _Complex hsq[16],
                               double *cnorm, double cmp[16])
{
    double _Complex C[64];
    rac_comm_propagates_lift_comm_d(C, hsr, hsq); /* asserts hsr,hsq Hermitian */

    /* ||C|| = ||i*C|| = max|lambda(i*C)|: i*C is Hermitian (C anti-Hermitian). */
    double _Complex iC[64];
    for (int k = 0; k < 64; k++) iC[k] = I * C[k];
    *cnorm = rac_opnxn_opnorm_herm_d(iC, 8);

    double _Complex A[4][4], B[4][4];
    rac_local_pauli_decompose_d(A, hsr); /* A^(alpha) on qubit s */
    rac_local_pauli_decompose_d(B, hsq); /* B^(beta)  on qubit s */

    /* tolerance scaled by ||C|| so the <= comparison is meaningful at any scale. */
    double tol = 1e-12 * (*cnorm > 1.0 ? *cnorm : 1.0);
    for (int al = 0; al < 4; al++)
        for (int be = 0; be < 4; be++) {
            double nab = rac_2x2_commutator_norm_d(A[al], B[be]);
            assert(nab <= *cnorm + tol &&
                   "thm:comm-propagates-down: ||[A^al,B^be]|| <= ||C|| VIOLATED");
            cmp[4 * al + be] = nab;
        }
    return 1;
}
