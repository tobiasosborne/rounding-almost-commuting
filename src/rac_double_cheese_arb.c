/* rac_double_cheese_arb.c — certified (arb/acb) path of lemma:double-extra-cheese
 * (main.tex:1803-1875), the arb sibling of rac_double_cheese.c. Certifies
 * property 2 (rounding error ball <= bound ball, main.tex:1815) and property 1
 * (commutativity residual ~0, main.tex:1813,1832) to verified arb balls.
 *
 * Same subsystem pinch as the double path (Law 2 reuse of the FROZEN
 * rac_2x2_pinch_arb + rac_local_pauli_decompose/recompose_arb): (P_R (x) id)(h)
 * decomposes h = sum_a A^a (x) sigma^a (A^a on the FIRST factor), pinches each
 * A^a by R, recomposes; (id (x) P_R)(h) swaps factors, pinch_first, swaps back.
 *
 * Norms via the n=4/n=8 Hermitian op-norm of i*[.,.] (rac_opnxn_opnorm_herm_arb),
 * which routes through acb_abs/arb_sqrtpos and is nan-free on any spectrum
 * (FINDINGS §C8); never the M^dag M closed form.
 */
#include "rac/rac_double_cheese.h"

#include "rac/rac_opnxn.h"
#include "rac/rac_pauli.h"
#include "rac/rac_pinch.h"

#include <assert.h>

/* swap the two factors of a 4x4 acb (qubit s <-> r), matching the double path. */
static void swap4(acb_mat_t out, const acb_mat_t h)
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++)
                    acb_set(acb_mat_entry(out, 2 * ir + is, 2 * jr + js),
                            acb_mat_entry(h, 2 * is + ir, 2 * js + jr));
}

/* (P_R (x) id)(h) into out (4x4 acb), pinching the FIRST factor by R (2x2 acb). */
static void pinch_first(acb_mat_t out, const acb_mat_t h, const acb_mat_t R,
                        slong prec)
{
    acb_mat_t As[4], PA[4];
    for (int a = 0; a < 4; a++) { acb_mat_init(As[a], 2, 2); acb_mat_init(PA[a], 2, 2); }
    rac_local_pauli_decompose_arb(As, h, prec);     /* A^a on the FIRST factor */
    for (int a = 0; a < 4; a++) rac_2x2_pinch_arb(PA[a], R, As[a], prec);
    rac_local_pauli_recompose_arb(out, PA, prec);   /* sum_a P_R(A^a)(x)sigma^a */
    for (int a = 0; a < 4; a++) { acb_mat_clear(As[a]); acb_mat_clear(PA[a]); }
}

/* (P_i (x) P_j)(h) into out (4x4 acb). Ri/Rj are 2x2 acb or NULL (identity). */
static void cheese_apply(acb_mat_t out, const acb_mat_t h, const acb_mat_t Ri,
                         const acb_mat_t Rj, slong prec)
{
    acb_mat_t t;
    acb_mat_init(t, 4, 4);
    if (Ri) pinch_first(t, h, Ri, prec);
    else    acb_mat_set(t, h);
    if (Rj) {
        acb_mat_t sw, ps;
        acb_mat_init(sw, 4, 4); acb_mat_init(ps, 4, 4);
        swap4(sw, t);
        pinch_first(ps, sw, Rj, prec);
        swap4(out, ps);
        acb_mat_clear(sw); acb_mat_clear(ps);
    } else {
        acb_mat_set(out, t);
    }
    acb_mat_clear(t);
}

/* ||[P,Q]|| = ||i*(PQ - QP)|| for n x n acb (P,Q Hermitian => commutator
 * anti-Hermitian => i*[.,.] Hermitian), via the n-dim op-norm. */
static void comm_norm(arb_t out, const acb_mat_t P, const acb_mat_t Q, int n,
                      slong prec)
{
    acb_mat_t C, t, iC;
    acb_mat_init(C, n, n); acb_mat_init(t, n, n); acb_mat_init(iC, n, n);
    acb_mat_mul(C, P, Q, prec);
    acb_mat_mul(t, Q, P, prec);
    acb_mat_sub(C, C, t, prec);                 /* PQ - QP */
    acb_t iu;
    acb_init(iu);
    acb_onei(iu);
    acb_mat_scalar_mul_acb(iC, C, iu, prec);    /* i*[P,Q], Hermitian */
    rac_opnxn_opnorm_herm_arb(out, iC, prec);
    acb_clear(iu);
    acb_mat_clear(C); acb_mat_clear(t); acb_mat_clear(iC);
}

/* kappa = ||[R(x)I, h]|| (which==0) or ||[I(x)R, h]|| (which==1) as an arb ball. */
static void kappa_arb(arb_t out, const acb_mat_t h, const acb_mat_t R, int which,
                      slong prec)
{
    acb_mat_t I2, RI;
    acb_mat_init(I2, 2, 2); acb_mat_init(RI, 4, 4);
    acb_mat_one(I2);
    for (int ip = 0; ip < 2; ip++)
        for (int iq = 0; iq < 2; iq++)
            for (int jp = 0; jp < 2; jp++)
                for (int jq = 0; jq < 2; jq++) {
                    acb_ptr e = acb_mat_entry(RI, 2 * ip + iq, 2 * jp + jq);
                    if (which == 0)
                        acb_mul(e, acb_mat_entry(R, ip, jp),
                                acb_mat_entry(I2, iq, jq), prec);
                    else
                        acb_mul(e, acb_mat_entry(I2, ip, jp),
                                acb_mat_entry(R, iq, jq), prec);
                }
    comm_norm(out, RI, h, 4, prec);
    acb_mat_clear(I2); acb_mat_clear(RI);
}

void rac_double_cheese_term_arb(arb_t err, arb_t bound, const acb_mat_t h,
                                const acb_mat_t Ri, const acb_mat_t Rj,
                                double eta_i, double eta_j, slong prec)
{
    acb_mat_t hp, D;
    acb_mat_init(hp, 4, 4); acb_mat_init(D, 4, 4);
    cheese_apply(hp, h, Ri, Rj, prec);
    acb_mat_sub(D, hp, h, prec);              /* h' - h (Hermitian) */
    rac_opnxn_opnorm_herm_arb(err, D, prec);  /* ||h' - h|| = max|lambda| */

    /* bound = 4(kappa_i/eta_i + kappa_j/eta_j); NULL pivot contributes 0. */
    arb_t k, term;
    arb_init(k); arb_init(term);
    arb_zero(bound);
    if (Ri) {
        assert(eta_i > 0.0 && "double_cheese_arb: eta_i must be > 0");
        kappa_arb(k, h, Ri, 0, prec);
        arb_set_d(term, eta_i);
        arb_div(term, k, term, prec);
        arb_add(bound, bound, term, prec);
    }
    if (Rj) {
        assert(eta_j > 0.0 && "double_cheese_arb: eta_j must be > 0");
        kappa_arb(k, h, Rj, 1, prec);
        arb_set_d(term, eta_j);
        arb_div(term, k, term, prec);
        arb_add(bound, bound, term, prec);
    }
    arb_mul_ui(bound, bound, 4, prec);

    arb_clear(k); arb_clear(term);
    acb_mat_clear(hp); acb_mat_clear(D);
}

/* lift a 4x4 acb on (i,j) to 8x8 X (x) I_k (high two slots; I low slot). */
static void lift_ij(acb_mat_t up, const acb_mat_t X)
{
    acb_mat_zero(up);
    for (int sr = 0; sr < 4; sr++)
        for (int sc = 0; sc < 4; sc++)
            for (int ik = 0; ik < 2; ik++)
                acb_set(acb_mat_entry(up, 2 * sr + ik, 2 * sc + ik),
                        acb_mat_entry(X, sr, sc));
}

/* lift a 4x4 acb on (j,k) to 8x8 I_i (x) Y (low two slots; I high slot). */
static void lift_jk(acb_mat_t up, const acb_mat_t Y)
{
    acb_mat_zero(up);
    for (int ii = 0; ii < 2; ii++)
        for (int jr = 0; jr < 4; jr++)
            for (int jc = 0; jc < 4; jc++)
                acb_set(acb_mat_entry(up, 4 * ii + jr, 4 * ii + jc),
                        acb_mat_entry(Y, jr, jc));
}

void rac_double_cheese_commutes_up_arb(arb_t res, const acb_mat_t hij,
                                       const acb_mat_t hjk, const acb_mat_t Ri,
                                       const acb_mat_t Rj, const acb_mat_t Rk,
                                       slong prec)
{
    acb_mat_t pij, pjk, P, Q;
    acb_mat_init(pij, 4, 4); acb_mat_init(pjk, 4, 4);
    acb_mat_init(P, 8, 8); acb_mat_init(Q, 8, 8);
    cheese_apply(pij, hij, Ri, Rj, prec);
    cheese_apply(pjk, hjk, Rj, Rk, prec);
    lift_ij(P, pij);
    lift_jk(Q, pjk);
    comm_norm(res, P, Q, 8, prec);
    acb_mat_clear(pij); acb_mat_clear(pjk);
    acb_mat_clear(P); acb_mat_clear(Q);
}
