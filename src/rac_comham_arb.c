/* rac_comham_arb.c — certified (arb) path of lem:com-ham-fast (main.tex:1959).
 * Certifies the FACTORIZATION RESIDUAL
 *     res = ||e^{iHt} - prod_i e^{i h_i t}||
 * as a rigorous arb ball: for a COMMUTING H this ball contains 0 with a tight
 * radius (the exact-factorization oracle, main.tex:1968), for a non-commuting H it
 * is bounded away from 0. This is the rigorous companion of the double-path
 * residual in rac_comham.c. (Rule 10: separate file so each stays <=200 LOC.)
 *
 * GROUND TRUTH (main.tex:1968, VERBATIM): for COMMUTING H = sum_i h_i,
 *      e^{iHt} = prod_i e^{i h_i t}   (EXACT, because [h_i,h_j]=0).
 *
 * REALIZATION (Law 2 — REUSE the certified primitives, do NOT hand-roll).
 *   - i*t*H_full and each i*t*(lift h_i) as acb_mat (the double full matrix
 *     converted with EXACT conjugate symmetry, then scaled by the acb scalar i*t).
 *   - FLINT acb_mat_exp: the RIGOROUS certified matrix exponential (a verified
 *     enclosure of e^{i t M}; NOT a hand-rolled Pade/Taylor). Applied to the full
 *     i*t*H_full and to each i*t*(lift h_i).
 *   - the PRODUCT prod_i e^{i lift h_i t}, multiplied in STORED ORDER
 *     (left-multiply each factor: P <- fac * P), matching the double path.
 *   - D = full - product; res = ||D|| = sqrt(lambda_max(D^dag D)) via the FROZEN
 *     rac_opnxn_opnorm_herm_arb (D^dag D Hermitian PSD; arb_sqrtpos, no
 *     zero-straddling sqrt — FINDINGS §C8).
 * Every step is rigorous, so res is a verified enclosure of the true residual.
 *
 * EXTERNAL BOUNDARY. The Solovay-Kitaev gate synthesis [dawson2006solovay] is
 * EXTERNAL (cited, NOT reproved). This file certifies the NUMERIC factorization
 * residual only; the finite-gate realization and its count are external.
 *
 * RIGOR of the op-norm. D = full - product is NOT Hermitian, so its op-norm is the
 * largest SINGULAR value = sqrt(lambda_max(D^dag D)). D^dag D IS Hermitian PSD;
 * rac_opnxn_opnorm_herm_arb returns a certified enclosure of its lambda_max (= max
 * |eig| = max eig, PSD), and arb_sqrtpos gives a certified sqrt. The acb_mat_exp
 * enclosures inflate the radius slightly, so res is a (tight) ball CONTAINING the
 * true residual; the double-vs-arb cross-check pins the double residual inside it.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): asserts 1 <= n <= RAC_ACLH_MAX_QUBITS, m >= 1.
 */
#include "rac/rac_comham.h"
#include "rac/rac_opnxn.h"

#include <assert.h>
#include <complex.h>
#include <stdlib.h>

#include <flint/acb_mat.h>

/* Convert the double full matrix `full` (dim x dim row-major) into an acb_mat with
 * EXACT conjugate symmetry (diagonal real, lower = acb-conjugate of upper), so the
 * later D^dag D Hermiticity guard sees exact conjugates (rac_aclh_arb idiom). */
static void to_acb_herm(acb_mat_t out, const double _Complex *full, slong dim)
{
    for (slong i = 0; i < dim; i++) {
        acb_set_d(acb_mat_entry(out, i, i), creal(full[i * dim + i]));
        for (slong j = i + 1; j < dim; j++) {
            double _Complex z = full[i * dim + j];
            acb_set_d_d(acb_mat_entry(out, i, j), creal(z), cimag(z));
            acb_conj(acb_mat_entry(out, j, i), acb_mat_entry(out, i, j));
        }
    }
}

/* e^{i t M} as a CERTIFIED acb_mat: scale the Hermitian M (already in `Macb`) by
 * the acb scalar i*t, then acb_mat_exp. Macb is consumed (scaled in place). */
static void exp_it_acb(acb_mat_t U, acb_mat_t Macb, double t, slong prec)
{
    acb_t it;
    acb_init(it);
    acb_set_d_d(it, 0.0, t);                         /* i*t (purely imaginary) */
    acb_mat_scalar_mul_acb(Macb, Macb, it, prec);    /* i t M */
    acb_mat_exp(U, Macb, prec);                      /* certified e^{i t M} */
    acb_clear(it);
}

void rac_comham_residual_arb(arb_t res, const rac_hamiltonian_t *H, double t,
                             slong prec)
{
    int n = H->n, m = H->m;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS && "rac_comham_arb: n out of range");
    assert(m >= 1 && "rac_comham_arb: m >= 1");
    slong dim = (slong)1 << n;

    double _Complex *full = malloc((size_t)dim * dim * sizeof(*full));
    assert(full != NULL && "rac_comham_arb: allocation failed");

    /* FULL: e^{i t H_full}. */
    acb_mat_t Macb, Ufull;
    acb_mat_init(Macb, dim, dim);
    acb_mat_init(Ufull, dim, dim);
    rac_aclh_assemble_full_d(full, H);
    to_acb_herm(Macb, full, dim);
    exp_it_acb(Ufull, Macb, t, prec);

    /* PRODUCT: prod_i e^{i t (lift h_i)} (left-multiply each factor in stored order). */
    acb_mat_t P, fac, Lacb, tmp;
    acb_mat_init(P, dim, dim);
    acb_mat_init(fac, dim, dim);
    acb_mat_init(Lacb, dim, dim);
    acb_mat_init(tmp, dim, dim);
    acb_mat_one(P);                                  /* identity */
    for (int idx = 0; idx < m; idx++) {
        rac_term_t one = H->terms[idx];
        rac_hamiltonian_t H1 = {n, 1, &one};
        rac_aclh_assemble_full_d(full, &H1);         /* lift term idx */
        to_acb_herm(Lacb, full, dim);
        exp_it_acb(fac, Lacb, t, prec);              /* e^{i t lift h_idx} */
        acb_mat_mul(tmp, fac, P, prec);              /* fac * P */
        acb_mat_set(P, tmp);
    }

    /* D = full_unitary - product; res = ||D|| = sqrt(lambda_max(D^dag D)). */
    acb_mat_t D, Dh, G;
    acb_mat_init(D, dim, dim);
    acb_mat_init(Dh, dim, dim);
    acb_mat_init(G, dim, dim);
    acb_mat_sub(D, Ufull, P, prec);
    acb_mat_conjugate_transpose(Dh, D);
    acb_mat_mul(G, Dh, D, prec);                     /* D^dag D (Hermitian PSD) */
    rac_opnxn_opnorm_herm_arb(res, G, prec);         /* lambda_max(D^dag D) */
    arb_sqrtpos(res, res, prec);                     /* ||D|| (FINDINGS §C8) */

    acb_mat_clear(Macb); acb_mat_clear(Ufull);
    acb_mat_clear(P); acb_mat_clear(fac); acb_mat_clear(Lacb); acb_mat_clear(tmp);
    acb_mat_clear(D); acb_mat_clear(Dh); acb_mat_clear(G);
    free(full);
}
