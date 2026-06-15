/* rac_op_norm_ptrace_arb.c — certified (arb/acb) path of fact:op-norm-ptrace
 * (main.tex:1055), the arb sibling of rac_op_norm_ptrace.c. Returns verified
 * enclosures of lhs = ||M|| and rhs = (1/d_2)||Tr_2(M)|| (d_2 = 2) and rigorously
 * certifies the paper inequality ||M|| >= (1/d_2)||Tr_2(M)|| (main.tex:1056-1059),
 * GENERAL-HERMITIAN version (paper/FINDINGS.md §B2: the consumer feeds it T†T,
 * PSD but NOT trace-1; the bound holds for all Hermitian M by the same homogeneous
 * variational argument).
 *
 * REALIZATION (Law 2 — reuse the FROZEN certified op-norm primitives).
 *   Tr_2(M)_{i_s j_s} = sum_{k_r} M[(2 i_s + k_r), (2 j_s + k_r)]   (block contraction)
 *   lhs = ||M||        via rac_op4x4_opnorm_herm_arb (Bauer-Fike global enclosure)
 *   rhs = ||Tr_2 M||/d_2 via rac_2x2_opnorm_herm_arb on Tr_2(M), then /2
 *   check: arb_ge(lhs, rhs) — TRUE iff the lhs ball is provably >= the rhs ball,
 *          i.e. lower(lhs) >= upper(rhs). A rigorous certificate of the bound.
 *
 * Both op-norm primitives use acb_abs / arb_sqrtpos internally, so there is no
 * zero-straddling bare arb_sqrt here (paper/FINDINGS.md §C8). The division by d_2
 * is exact arb arithmetic (arb_div_ui), preserving rigor.
 *
 * FAIL-LOUD (Rule 4): the primitives assert (numerical) Hermiticity. A check
 * return of 0 means precision too low to CERTIFY, not that the bound is false.
 */
#include "rac/rac_op_norm_ptrace.h"

#include "rac/rac_op4x4.h"
#include "rac/rac_qubit2x2.h"

#define RAC_PTRACE_D2_UI 2u /* d_2 = dim H_2 = 2 (qubit r) */

void rac_op_norm_ptrace_tr2_arb(acb_mat_t out, const acb_mat_t M, slong prec)
{
    /* out_{i_s j_s} = sum_{k_r in {0,1}} M[2 i_s + k_r, 2 j_s + k_r]. */
    acb_t acc;
    acb_init(acc);
    for (int is = 0; is < 2; is++)
        for (int js = 0; js < 2; js++) {
            acb_zero(acc);
            for (int kr = 0; kr < 2; kr++)
                acb_add(acc, acc,
                        acb_mat_entry(M, 2 * is + kr, 2 * js + kr), prec);
            acb_set(acb_mat_entry(out, is, js), acc);
        }
    acb_clear(acc);
}

void rac_op_norm_ptrace_lhs_arb(arb_t out, const acb_mat_t M, slong prec)
{
    rac_op4x4_opnorm_herm_arb(out, M, prec); /* ||M|| = max_i |lambda_i| */
}

void rac_op_norm_ptrace_rhs_arb(arb_t out, const acb_mat_t M, slong prec)
{
    acb_mat_t R;
    acb_mat_init(R, 2, 2);
    rac_op_norm_ptrace_tr2_arb(R, M, prec);
    rac_2x2_opnorm_herm_arb(out, R, prec); /* ||Tr_2 M||, asserts R Hermitian */
    arb_div_ui(out, out, RAC_PTRACE_D2_UI, prec); /* / d_2, exact-rigorous */
    acb_mat_clear(R);
}

int rac_op_norm_ptrace_check_arb(const acb_mat_t M, slong prec)
{
    arb_t lhs, rhs;
    arb_init(lhs);
    arb_init(rhs);
    rac_op_norm_ptrace_lhs_arb(lhs, M, prec);
    rac_op_norm_ptrace_rhs_arb(rhs, M, prec);
    /* arb_ge: TRUE iff every point of lhs >= every point of rhs (rigorous). */
    int ok = arb_ge(lhs, rhs);
    arb_clear(lhs);
    arb_clear(rhs);
    return ok;
}
