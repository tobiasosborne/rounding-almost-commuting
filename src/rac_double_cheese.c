/* rac_double_cheese.c — double-path realization of lemma:double-extra-cheese
 * (main.tex:1803-1875), THE multi-qubit pinching lemma (Layer 3). Pinches a
 * 2-local term on BOTH qubits by independent one-local gapped pivots, certifies
 * property 2 (rounding error <= 4(kappa_i/eta_i + kappa_j/eta_j), main.tex:1815)
 * and provides the property-1 commutativity residual (main.tex:1813,1832). The
 * arb (certified) path lives in rac_double_cheese_arb.c (Rule 10, <=200 LOC).
 *
 * SUBSYSTEM PINCH (Law 2 reuse of rac_pinch + rac_pauli). (P_R (x) id)(h) pinches
 * the FIRST factor (qubit i = high bit): rac_local_pauli_decompose_d puts the
 * component A^a on the FIRST factor (Pauli sigma^a on the SECOND); pinch each A^a
 * by R (rac_2x2_pinch_d); recompose. (id (x) P_R)(h) pinches the SECOND factor:
 * swap the two factors, pinch_first, swap back. (P_i (x) P_j)(h) =
 * pinch_second(pinch_first(h, R_i), R_j); NULL pivot = identity superoperator.
 *
 * kappa = ||[R(x)I, h]|| via max|lambda(i*[.,.])| (n=4 Hermitian op-norm,
 * rac_opnxn): the commutator of two Hermitians is anti-Hermitian, so i*[.,.] is
 * Hermitian and ||i*[.,.]|| = ||[.,.]||. The same i*C trick rac_comm_propagates
 * uses; never the M^dag M closed form (FINDINGS §C8 zero-straddling sqrt).
 *
 * PROPERTY 1 LIFT (|i_i i_j i_k>, i high, j middle, k low; matches
 * rac_comm_propagates.h): h'_ij_up = h'_ij (x) I_k; h'_jk_up = sum_b B^b lifted
 * with B on the MIDDLE slot j and sigma on the LOW slot k, I on the HIGH slot i.
 * Then ||[h'_ij_up, h'_jk_up]|| = max|lambda(i*[.,.])| at n=8.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): rac_2x2_pinch_d asserts each pivot Hermitian +
 * Delta(R) > 0; the term certifier asserts the paper bound (property 2) to a
 * scaled tolerance; the op-norms assert their input Hermitian.
 */
#include "rac/rac_double_cheese.h"

#include "rac/rac_opnxn.h"
#include "rac/rac_pauli.h"
#include "rac/rac_pinch.h"

#include <assert.h>
#include <complex.h>

/* swap the two tensor factors of a 4x4 (qubit s <-> r), matching the convention
 * of src/rac_gapped_pauli.c:52-63 (Law 2: same swap layout). */
static void swap_factors16(double _Complex out[16], const double _Complex h[16])
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++)
                    out[(2 * ir + is) * 4 + (2 * jr + js)] =
                        h[(2 * is + ir) * 4 + (2 * js + jr)];
}

void rac_double_cheese_pinch_first_d(double _Complex out[16],
                                     const double _Complex h[16],
                                     const double _Complex R[4])
{
    double _Complex As[4][4];
    rac_local_pauli_decompose_d(As, h);    /* A^a on the FIRST factor */
    for (int a = 0; a < 4; a++) {
        double _Complex PA[4];
        rac_2x2_pinch_d(PA, R, As[a]);     /* P_R(A^a), asserts R gapped */
        for (int k = 0; k < 4; k++) As[a][k] = PA[k];
    }
    rac_local_pauli_recompose_d(out, As);  /* sum_a P_R(A^a) (x) sigma^a */
}

void rac_double_cheese_pinch_second_d(double _Complex out[16],
                                      const double _Complex h[16],
                                      const double _Complex R[4])
{
    double _Complex hsw[16], psw[16];
    swap_factors16(hsw, h);                       /* second factor -> first */
    rac_double_cheese_pinch_first_d(psw, hsw, R); /* pinch it as the first */
    swap_factors16(out, psw);                     /* swap back */
}

void rac_double_cheese_apply_d(double _Complex out[16],
                               const double _Complex h[16],
                               const double _Complex *Ri,
                               const double _Complex *Rj)
{
    double _Complex tmp[16];
    if (Ri) rac_double_cheese_pinch_first_d(tmp, h, Ri);
    else    for (int k = 0; k < 16; k++) tmp[k] = h[k];
    if (Rj) rac_double_cheese_pinch_second_d(out, tmp, Rj);
    else    for (int k = 0; k < 16; k++) out[k] = tmp[k];
}

/* ||[P,Q]|| for two 4x4 row-major: C = PQ - QP (anti-Hermitian), then
 * ||C|| = max|lambda(i*C)| via the n=4 Hermitian op-norm. */
static double comm_norm4(const double _Complex P[16], const double _Complex Q[16])
{
    double _Complex iC[16];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex pq = 0, qp = 0;
            for (int k = 0; k < 4; k++) {
                pq += P[i * 4 + k] * Q[k * 4 + j];
                qp += Q[i * 4 + k] * P[k * 4 + j];
            }
            iC[i * 4 + j] = I * (pq - qp);     /* i*[P,Q], Hermitian */
        }
    return rac_opnxn_opnorm_herm_d(iC, 4);
}

double rac_double_cheese_kappa_d(const double _Complex h[16],
                                 const double _Complex R[4], int which)
{
    double _Complex I2[4] = {1, 0, 0, 1}, RI[16];
    if (which == 0) {                 /* R (x) I, R on the FIRST factor */
        for (int ip = 0; ip < 2; ip++)
            for (int iq = 0; iq < 2; iq++)
                for (int jp = 0; jp < 2; jp++)
                    for (int jq = 0; jq < 2; jq++)
                        RI[(2 * ip + iq) * 4 + (2 * jp + jq)] =
                            R[ip * 2 + jp] * I2[iq * 2 + jq];
    } else {                          /* I (x) R, R on the SECOND factor */
        for (int ip = 0; ip < 2; ip++)
            for (int iq = 0; iq < 2; iq++)
                for (int jp = 0; jp < 2; jp++)
                    for (int jq = 0; jq < 2; jq++)
                        RI[(2 * ip + iq) * 4 + (2 * jp + jq)] =
                            I2[ip * 2 + jp] * R[iq * 2 + jq];
    }
    return comm_norm4(RI, h);
}

double rac_double_cheese_term_d(double _Complex out[16],
                                const double _Complex h[16],
                                const double _Complex *Ri,
                                const double _Complex *Rj, double eta_i,
                                double eta_j)
{
    rac_double_cheese_apply_d(out, h, Ri, Rj);

    /* realized error ||h' - h|| = max|lambda(D)|, D = h' - h Hermitian. */
    double _Complex D[16];
    for (int k = 0; k < 16; k++) D[k] = out[k] - h[k];
    double err = rac_opnxn_opnorm_herm_d(D, 4);

    /* paper bound 4(kappa_i/eta_i + kappa_j/eta_j); a NULL pivot contributes 0. */
    double bound = 0.0;
    if (Ri) {
        assert(eta_i > 0.0 && "double_cheese: eta_i must be > 0 (bound divides by it)");
        bound += rac_double_cheese_kappa_d(h, Ri, 0) / eta_i;
    }
    if (Rj) {
        assert(eta_j > 0.0 && "double_cheese: eta_j must be > 0 (bound divides by it)");
        bound += rac_double_cheese_kappa_d(h, Rj, 1) / eta_j;
    }
    bound *= 4.0;

    double tol = 1e-11 * (bound > 1.0 ? bound : 1.0);
    assert(err <= bound + tol &&
           "lemma:double-extra-cheese (2): ||h'-h|| <= 4(kappa_i/eta_i+kappa_j/eta_j)");
    return err;
}

/* lift a 4x4 op on (i,j) to 8x8 X (x) I_k (high two slots i,j; I low slot k). */
static void lift_ij(double _Complex up[64], const double _Complex X[16])
{
    for (int k = 0; k < 64; k++) up[k] = 0;
    for (int srow = 0; srow < 4; srow++)
        for (int scol = 0; scol < 4; scol++)
            for (int ik = 0; ik < 2; ik++)
                up[(2 * srow + ik) * 8 + (2 * scol + ik)] = X[srow * 4 + scol];
}

/* lift a 4x4 op on (j,k) to 8x8 I_i (x) Y (low two slots j,k; I high slot i). */
static void lift_jk(double _Complex up[64], const double _Complex Y[16])
{
    for (int k = 0; k < 64; k++) up[k] = 0;
    for (int ii = 0; ii < 2; ii++)
        for (int jkrow = 0; jkrow < 4; jkrow++)   /* 2 i_j + i_k */
            for (int jkcol = 0; jkcol < 4; jkcol++)
                up[(4 * ii + jkrow) * 8 + (4 * ii + jkcol)] = Y[jkrow * 4 + jkcol];
}

double rac_double_cheese_commutes_up_d(const double _Complex hij[16],
                                       const double _Complex hjk[16],
                                       const double _Complex Ri[4],
                                       const double _Complex Rj[4],
                                       const double _Complex Rk[4])
{
    double _Complex pij[16], pjk[16];
    rac_double_cheese_apply_d(pij, hij, Ri, Rj); /* h'_ij = (P_i (x) P_j)(hij) */
    rac_double_cheese_apply_d(pjk, hjk, Rj, Rk); /* h'_jk = (P_j (x) P_k)(hjk) */

    double _Complex P[64], Q[64], iC[64];
    lift_ij(P, pij);
    lift_jk(Q, pjk);
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++) {
            double _Complex pq = 0, qp = 0;
            for (int k = 0; k < 8; k++) {
                pq += P[i * 8 + k] * Q[k * 8 + j];
                qp += Q[i * 8 + k] * P[k * 8 + j];
            }
            iC[i * 8 + j] = I * (pq - qp);
        }
    return rac_opnxn_opnorm_herm_d(iC, 8);
}
