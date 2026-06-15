/* rac_pauli_arb.c — certified (arb/acb) path of the Pauli basis, single-qubit
 * coefficient extraction, and the 2-qubit LOCAL Pauli decomposition. Computes the
 * SAME formulae as the double path (rac_pauli.c) with FLINT acb arithmetic,
 * returning verified balls. The Pauli entries are exact integers / +-i, so the
 * only inexactness is in the products/sums of acb arithmetic at precision prec.
 *
 * GROUND TRUTH + INDEX ALGEBRA: see rac_pauli.h and rac_pauli.c. The 1/2 of
 * paper/FINDINGS.md §B1 (c_a = (1/2) Tr[sigma^a A]) is carried by an
 * arb_mul_2exp_si(_, _, -1) (an exact halving, so it adds no error).
 *
 * FAIL-LOUD (Rule 4): assert 0 <= a <= 3. No spectral / Hermiticity precondition
 * (the lemma is general-linear, main.tex:1438).
 */
#include "rac/rac_pauli.h"

#include <assert.h>

/* Set e := sigma^(a) entry (i,j) into the acb_t dst (exact). */
static void pauli_entry(acb_t dst, int a, int i, int j)
{
    /* sigma^(0)=I, sigma^(1)=X, sigma^(2)=Y, sigma^(3)=Z (main.tex:1080-1081). */
    int re = 0, im = 0;
    switch (a) {
        case 0: re = (i == j) ? 1 : 0; break;                     /* I */
        case 1: re = (i != j) ? 1 : 0; break;                     /* X */
        case 2: /* Y: (0,1) = -i, (1,0) = +i */
            if (i == 0 && j == 1) im = -1;
            else if (i == 1 && j == 0) im = 1;
            break;
        case 3: re = (i == j) ? (i == 0 ? 1 : -1) : 0; break;     /* Z */
        default: break;
    }
    acb_set_si_si(dst, re, im);
}

void rac_pauli_arb(acb_mat_t out, int a)
{
    assert(a >= 0 && a <= 3 && "rac_pauli_arb: a out of range 0..3");
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            pauli_entry(acb_mat_entry(out, i, j), a, i, j);
}

void rac_pauli_coeff_arb(acb_t c, const acb_mat_t A, int a, slong prec)
{
    assert(a >= 0 && a <= 3 && "rac_pauli_coeff_arb: a out of range 0..3");
    /* Tr[sigma^a A] = sum_{i,k} (sigma^a)_{ik} A_{ki}. */
    acb_t p, term;
    acb_init(p); acb_init(term);
    acb_zero(c);
    for (int i = 0; i < 2; i++) {
        for (int k = 0; k < 2; k++) {
            pauli_entry(p, a, i, k);
            acb_mul(term, p, acb_mat_entry(A, k, i), prec);
            acb_add(c, c, term, prec);
        }
    }
    acb_mul_2exp_si(c, c, -1); /* the 1/2 (FINDINGS §B1), exact halving. */
    acb_clear(p); acb_clear(term);
}

void rac_pauli_expand_arb(acb_mat_t A, const acb_t c[4], slong prec)
{
    acb_t p, term;
    acb_init(p); acb_init(term);
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            acb_ptr dst = acb_mat_entry(A, i, j);
            acb_zero(dst);
            for (int a = 0; a < 4; a++) {
                pauli_entry(p, a, i, j);
                acb_mul(term, c[a], p, prec);
                acb_add(dst, dst, term, prec);
            }
        }
    }
    acb_clear(p); acb_clear(term);
}

/* <i_s i_r| h |j_s j_r> for a 4x4 acb_mat_t h in the |i_s i_r> basis. */
static acb_ptr hget_arb(const acb_mat_t h, int is, int ir, int js, int jr)
{
    return acb_mat_entry(h, 2 * is + ir, 2 * js + jr);
}

void rac_local_pauli_decompose_arb(acb_mat_t As[4], const acb_mat_t h, slong prec)
{
    /* (A_s^(a))_{i_s j_s} = (1/2) sum_{k_r,l_r} (sigma^a)_{k_r l_r} h_{(i_s l_r),(j_s k_r)}
     * (main.tex:1457; index algebra in rac_pauli.h). */
    acb_t p, term;
    acb_init(p); acb_init(term);
    for (int a = 0; a < 4; a++) {
        for (int is = 0; is < 2; is++) {
            for (int js = 0; js < 2; js++) {
                acb_ptr dst = acb_mat_entry(As[a], is, js);
                acb_zero(dst);
                for (int kr = 0; kr < 2; kr++) {
                    for (int lr = 0; lr < 2; lr++) {
                        pauli_entry(p, a, kr, lr);
                        acb_mul(term, p, hget_arb(h, is, lr, js, kr), prec);
                        acb_add(dst, dst, term, prec);
                    }
                }
                acb_mul_2exp_si(dst, dst, -1); /* the 1/2 (FINDINGS §B1). */
            }
        }
    }
    acb_clear(p); acb_clear(term);
}

void rac_local_pauli_recompose_arb(acb_mat_t h, acb_mat_t As[4], slong prec)
{
    /* h_{(i_s i_r),(j_s j_r)} = sum_a (A_s^(a))_{i_s j_s} (sigma^a)_{i_r j_r}
     * (eqn:local-pauli-decomposition, main.tex:1440). */
    acb_t p, term;
    acb_init(p); acb_init(term);
    for (int is = 0; is < 2; is++) {
        for (int ir = 0; ir < 2; ir++) {
            for (int js = 0; js < 2; js++) {
                for (int jr = 0; jr < 2; jr++) {
                    acb_ptr dst = acb_mat_entry(h, 2 * is + ir, 2 * js + jr);
                    acb_zero(dst);
                    for (int a = 0; a < 4; a++) {
                        pauli_entry(p, a, ir, jr);
                        acb_mul(term, acb_mat_entry(As[a], is, js), p, prec);
                        acb_add(dst, dst, term, prec);
                    }
                }
            }
        }
    }
    acb_clear(p); acb_clear(term);
}
