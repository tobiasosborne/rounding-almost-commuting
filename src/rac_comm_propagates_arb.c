/* rac_comm_propagates_arb.c — certified (arb/acb) path of thm:comm-propagates-down
 * (main.tex:1534), the arb sibling of rac_comm_propagates.c. Returns a verified
 * enclosure of ||C|| = ||[h_{s,r}, h_{s,q}]|| and rigorously certifies the
 * per-component bound
 *   ||[A_s^(alpha), B_s^(beta)]|| <= ||C||   for every alpha,beta  (main.tex:1562-1564).
 *
 * THE LIFT (same load-bearing ordering as the double path; |i_s i_r i_q>, s=high):
 *   h_{s,r}_up = h_{s,r} (x) I_q                   (high two slots s,r; I low q)
 *   h_{s,q}_up = sum_beta B_s^(beta) (x) I_r (x) sigma_q^(beta)  (B s, I r, sigma q)
 *   C = [h_{s,r}_up, h_{s,q}_up] = PQ - QP         (acb_mat_mul)
 *
 * REALIZATION (Law 2 — reuse the FROZEN certified primitives).
 *   B^(beta)                    via rac_local_pauli_decompose_arb (rac_pauli.h)
 *   sigma_q^(beta)              via rac_pauli_arb (rac_pauli.h)
 *   ||C|| = ||i*C||             via rac_opnxn_opnorm_herm_arb at n=8 (i*C Hermitian;
 *                               the primitive uses acb_abs/arb_sqrtpos, so NO
 *                               zero-straddling arb_sqrt, paper/FINDINGS.md §C8)
 *   A^(alpha), B^(beta) (2x2)   via rac_local_pauli_decompose_arb
 *   [A^al,B^be], its norm       acb_mat_mul commutator + ||i*[A,B]|| via the n=2
 *                               Hermitian op-norm (rac_opnxn at n=2; [A,B] is
 *                               anti-Hermitian, so i*[A,B] is Hermitian and
 *                               ||i*[A,B]|| = ||[A,B]||). NOT routed through the
 *                               M^dag M closed-form op-norm, which hits a §C8
 *                               zero-straddling sqrt when [A,B]^dag [A,B] is a
 *                               near-multiple of identity (it is, for a normal
 *                               anti-Hermitian) and returns nan; the global-
 *                               enclosure n=2 path (acb_abs/arb_sqrtpos) is
 *                               nan-free on any spectrum.
 *   check: arb_ge(||C||, ||[A^al,B^be]||) for every (alpha,beta).
 *
 * FAIL-LOUD (Rule 4): the n=8 op-norm asserts i*C (numerically) Hermitian; the
 * input Hermiticity is checked there via the lift. A check return of 0 means the
 * precision was too low to CERTIFY, not that the bound is false.
 */
#include "rac/rac_comm_propagates.h"

#include "rac/rac_opnxn.h"
#include "rac/rac_pauli.h"

/* ||K|| for an ANTI-Hermitian 2x2 acb_mat K (K^dag = -K, the shape of a
 * commutator of two Hermitians): i*K is Hermitian and ||i*K|| = ||K|| =
 * max|lambda(i*K)|, computed by the n=2 Hermitian op-norm (rac_opnxn). This
 * routes through acb_abs/arb_sqrtpos and the global eigenvalue enclosure, so it
 * is nan-free on any spectrum (UNLIKE the M^dag M closed-form op-norm, which hits
 * a §C8 zero-straddling sqrt when [A,B]^dag[A,B] is a near-multiple of identity).
 * nrm is the certified ball; iK is caller-provided 2x2 workspace. */
static void opnorm_antiherm_arb(arb_t nrm, const acb_mat_t K, acb_mat_t iK,
                                slong prec)
{
    acb_t iu;
    acb_init(iu);
    acb_onei(iu);                              /* i (exact) */
    acb_mat_scalar_mul_acb(iK, K, iu, prec);   /* iK = i*K (Hermitian) */
    rac_opnxn_opnorm_herm_arb(nrm, iK, prec);  /* ||i*K|| = max|lambda|, asserts Herm */
    acb_clear(iu);
}

/* Build the two 8x8 lifts P = h_{s,r} (x) I_q and Q = sum_beta B (x) I_r (x) sigma_q
 * from the 4x4 acb inputs, and return the certified ||C|| = ||i*C|| as an arb ball.
 * P, Q, C, iC are the workspace; on return iC = i*[P,Q] (Hermitian). */
static void normC_arb(arb_t out, const acb_mat_t hsr, const acb_mat_t hsq,
                      slong prec)
{
    acb_mat_t P, Q, C, iC;
    acb_mat_init(P, 8, 8);
    acb_mat_init(Q, 8, 8);
    acb_mat_init(C, 8, 8);
    acb_mat_init(iC, 8, 8);
    acb_mat_zero(P);
    acb_mat_zero(Q);

    /* P = h_{s,r} (x) I_q: high two slots (2 i_s+i_r) carry hsr, q matches. */
    for (int srow = 0; srow < 4; srow++)
        for (int scol = 0; scol < 4; scol++)
            for (int iq = 0; iq < 2; iq++)
                acb_set(acb_mat_entry(P, 2 * srow + iq, 2 * scol + iq),
                        acb_mat_entry(hsr, srow, scol));

    /* Q = sum_beta B^(beta) (x) I_r (x) sigma_q^(beta). */
    acb_mat_t Bbe[4], sq;
    for (int b = 0; b < 4; b++) acb_mat_init(Bbe[b], 2, 2);
    acb_mat_init(sq, 2, 2);
    rac_local_pauli_decompose_arb(Bbe, hsq, prec); /* B^(beta) on qubit s */
    acb_t term;
    acb_init(term);
    for (int be = 0; be < 4; be++) {
        rac_pauli_arb(sq, be); /* sigma_q^(beta) */
        for (int is = 0; is < 2; is++)
            for (int js = 0; js < 2; js++)
                for (int ir = 0; ir < 2; ir++)
                    for (int iq = 0; iq < 2; iq++)
                        for (int jq = 0; jq < 2; jq++) {
                            acb_mul(term, acb_mat_entry(Bbe[be], is, js),
                                    acb_mat_entry(sq, iq, jq), prec);
                            acb_add(acb_mat_entry(Q, 4 * is + 2 * ir + iq,
                                                  4 * js + 2 * ir + jq),
                                    acb_mat_entry(Q, 4 * is + 2 * ir + iq,
                                                  4 * js + 2 * ir + jq),
                                    term, prec);
                        }
    }
    acb_clear(term);

    /* C = [P,Q] = PQ - QP, then iC = i*C (Hermitian since C anti-Hermitian). */
    acb_mat_mul(C, P, Q, prec);
    acb_mat_mul(iC, Q, P, prec);
    acb_mat_sub(C, C, iC, prec);            /* C = PQ - QP */
    acb_t imag_unit;
    acb_init(imag_unit);
    acb_onei(imag_unit);                    /* i (exact) */
    acb_mat_scalar_mul_acb(iC, C, imag_unit, prec); /* iC = i*C */
    acb_clear(imag_unit);

    rac_opnxn_opnorm_herm_arb(out, iC, prec); /* ||i*C|| = ||C||, asserts iC Herm */

    for (int b = 0; b < 4; b++) acb_mat_clear(Bbe[b]);
    acb_mat_clear(sq);
    acb_mat_clear(P);
    acb_mat_clear(Q);
    acb_mat_clear(C);
    acb_mat_clear(iC);
}

void rac_comm_propagates_normC_arb(arb_t out, const acb_mat_t hsr,
                                   const acb_mat_t hsq, slong prec)
{
    normC_arb(out, hsr, hsq, prec);
}

int rac_comm_propagates_down_arb(const acb_mat_t hsr, const acb_mat_t hsq,
                                 slong prec)
{
    arb_t normC, normAB;
    arb_init(normC);
    arb_init(normAB);
    normC_arb(normC, hsr, hsq, prec); /* ||C||, asserts i*C Hermitian */

    acb_mat_t A[4], B[4], comm;
    for (int k = 0; k < 4; k++) {
        acb_mat_init(A[k], 2, 2);
        acb_mat_init(B[k], 2, 2);
    }
    acb_mat_init(comm, 2, 2);
    rac_local_pauli_decompose_arb(A, hsr, prec); /* A^(alpha) */
    rac_local_pauli_decompose_arb(B, hsq, prec); /* B^(beta)  */

    acb_mat_t t;
    acb_mat_init(t, 2, 2);
    int ok = 1;
    for (int al = 0; al < 4; al++)
        for (int be = 0; be < 4; be++) {
            /* [A^al,B^be] = A B - B A (anti-Hermitian). */
            acb_mat_mul(comm, A[al], B[be], prec);
            acb_mat_mul(t, B[be], A[al], prec);
            acb_mat_sub(comm, comm, t, prec);
            opnorm_antiherm_arb(normAB, comm, t, prec); /* ||[A^al,B^be]|| (t = iK) */
            /* arb_ge: TRUE iff every point of ||C|| >= every point of ||[A,B]||. */
            if (!arb_ge(normC, normAB)) ok = 0;
        }

    for (int k = 0; k < 4; k++) {
        acb_mat_clear(A[k]);
        acb_mat_clear(B[k]);
    }
    acb_mat_clear(comm);
    acb_mat_clear(t);
    arb_clear(normC);
    arb_clear(normAB);
    return ok;
}
