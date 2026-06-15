/* rac_opnorm_orthog_arb.c — certified (arb/acb) path of lem:opnorm-orthog-
 * components (main.tex:1483), the arb sibling of rac_opnorm_orthog.c. Returns
 * verified enclosures of ||T|| and the core RHS 2 sum_alpha M_alpha^dag M_alpha
 * (d_2 = 2), and rigorously certifies the per-component bound
 *   ||T|| >= ||M_alpha||           for every alpha       (main.tex:1493-1497).
 *
 * REALIZATION (Law 2 — reuse the FROZEN certified primitives).
 *   M_alpha = A_s^(alpha)  via rac_local_pauli_decompose_arb (rac_pauli.h)
 *   ||T||                  via rac_op4x4_opnorm_herm_arb (rac_op4x4.h)
 *   ||M_alpha||            via rac_2x2_opnorm_herm_arb (rac_qubit2x2.h; M_alpha is
 *                          Hermitian when T is, which the 4x4 op-norm asserts)
 *   core RHS               2 sum_alpha M_alpha^dag M_alpha via acb arithmetic
 *   check: arb_ge(||T||, ||M_alpha||) for every alpha — TRUE iff the ||T|| ball is
 *          provably >= each ||M_alpha|| ball (lower(||T||) >= upper(||M_alpha||)).
 *
 * The op-norm primitives use acb_abs / arb_sqrtpos internally, so there is no
 * zero-straddling bare arb_sqrt here (paper/FINDINGS.md §C8). The factor 2 is an
 * exact acb_mul_2exp_si (no added error).
 *
 * FAIL-LOUD (Rule 4): the primitives assert (numerical) Hermiticity. A check
 * return of 0 means the precision was too low to CERTIFY, not that the bound is
 * false.
 */
#include "rac/rac_opnorm_orthog.h"

#include "rac/rac_op4x4.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"

void rac_opnorm_orthog_core_arb(acb_mat_t out, acb_mat_t M[4], slong prec)
{
    /* out = 2 * sum_alpha M_alpha^dag M_alpha, d_2 = 2. Each M_alpha is a 2x2
     * acb_mat_t on qubit s; (M^dag M)_{ij} = sum_k conj(M[k,i]) M[k,j]. */
    acb_t acc, term, cij;
    acb_init(acc);
    acb_init(term);
    acb_init(cij);
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            acb_zero(acc);
            for (int a = 0; a < 4; a++)
                for (int k = 0; k < 2; k++) {
                    acb_conj(cij, acb_mat_entry(M[a], k, i)); /* conj(M[k,i]) */
                    acb_mul(term, cij, acb_mat_entry(M[a], k, j), prec);
                    acb_add(acc, acc, term, prec);
                }
            acb_mul_2exp_si(acc, acc, 1); /* * d_2 = 2 (exact) */
            acb_set(acb_mat_entry(out, i, j), acc);
        }
    acb_clear(acc);
    acb_clear(term);
    acb_clear(cij);
}

void rac_opnorm_orthog_normT_arb(arb_t out, const acb_mat_t T, slong prec)
{
    rac_op4x4_opnorm_herm_arb(out, T, prec); /* ||T|| = max_i |lambda_i| */
}

int rac_opnorm_orthog_lower_arb(const acb_mat_t T, slong prec)
{
    arb_t normT, normM;
    acb_mat_t Ms[4];
    arb_init(normT);
    arb_init(normM);
    for (int a = 0; a < 4; a++) acb_mat_init(Ms[a], 2, 2);

    rac_opnorm_orthog_normT_arb(normT, T, prec);     /* ||T||, asserts T Herm */
    rac_local_pauli_decompose_arb(Ms, T, prec);      /* M_alpha = A_s^(alpha) */

    int ok = 1;
    for (int a = 0; a < 4; a++) {
        rac_2x2_opnorm_herm_arb(normM, Ms[a], prec); /* ||M_alpha|| */
        /* arb_ge: TRUE iff every point of ||T|| >= every point of ||M_alpha||. */
        if (!arb_ge(normT, normM)) ok = 0;
    }

    for (int a = 0; a < 4; a++) acb_mat_clear(Ms[a]);
    arb_clear(normT);
    arb_clear(normM);
    return ok;
}
