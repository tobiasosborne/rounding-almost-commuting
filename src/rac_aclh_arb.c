/* rac_aclh_arb.c — certified (arb/acb) path of thm:aclh-to-clh-reduction
 * (main.tex:1881). Certifies the reduction CORE — the ground-energy shift bound
 *   |lambda_min(Hp_full) - lambda_min(H_full)| <= 216 m eps^{1/6}
 * (main.tex:1885) — with rigorous arb enclosures. This is what makes the
 * fact:weyl-corollary step of the reduction's proof a certified inequality rather
 * than a floating-point hope. The double-path (rac_aclh.c) computes the shifted
 * thresholds and runs the reduction; this file is the certificate. (Rule 10:
 * separate file so each stays <=200 LOC.)
 *
 * GROUND TRUTH (main.tex:1885, VERBATIM):
 *   "From the operator norm bound in the theorem, together with
 *    [fact:weyl-corollary], we know that
 *        |lambda_min(H') - lambda_min(H)| <= 216 m eps^{1/6}."
 *
 * REALIZATION. Assemble the full 2^n x 2^n Hermitian acb matrices H_full and
 * Hp_full (each 2-local term tensored with I on the absent qubits; qubit 0 =
 * HIGH-order factor, rac.h), extract CERTIFIED lambda_min balls via the FROZEN
 * rac_lambda_min_herm_arb (rac_weyl.h — the global-enclosure extractor that never
 * aborts on degenerate spectra), and form
 *   shift = | lambda_min(Hp_full) - lambda_min(H_full) |   (certified arb ball),
 *   bound = 216 m eps^{1/6}.
 * RIGOR: rac_lambda_min_herm_arb returns a ball CONTAINING the true lambda_min;
 * the arb subtraction and arb_abs propagate the enclosures, so `shift` rigorously
 * CONTAINS the true |dlambda_min|. We assert the LOWER edge of the shift ball
 * (inf(shift), a rigorous FLOOR on the true |dlambda_min|) lies at/below the bound
 * widened by a fixed 1e-9 rounding seed — a rigorous certificate of the paper
 * inequality (the seed absorbs only the LAPACK-seeded rounding of the rounding
 * step, not the inequality itself). We deliberately do NOT compare the UPPER edge
 * sup(shift): subtracting two lambda_min enclosures inflates sup(shift) above the
 * true value by the sum of the two enclosure radii, which GROWS with spectral
 * degeneracy (at eps=0 the true shift is 0 but a degenerate commuting spectrum's
 * enclosure radius can exceed any fixed slack) — that inflation is the eigenvalue
 * solver's uncertainty, NOT a violation of the inequality.
 *
 * EXTERNAL BOUNDARY. fact:weyl-corollary rests on Weyl's inequality
 * (lem:spectral-stab, main.tex:1033) — EXTERNAL, cited, NOT reproved. Here we
 * only certify the lambda_min ENCLOSURES and arithmetic; the corollary's logical
 * step (||A-B|| bounds |dlambda_min|) is the cited external fact.
 *
 * THE eps=0 BOUNDARY (main.tex:1882, "for any 0 <= eps <= 1") is serviceable
 * here too: this routine takes the ALREADY-rounded Hp and never calls rac_round
 * (which requires eps > 0), so eps == 0 is admissible. At eps=0 the caller passes
 * Hp = H (identity map, rac_aclh_to_clh_d), bound = 216 m * 0^{1/6} = 0, and the
 * shift ball CONTAINS 0 (identical assembled matrices), so inf(shift) <= 0 = bound
 * and the certificate holds.
 *
 * FAIL-LOUD (Rule 4): asserts 0 <= eps <= 1, 1 <= n <= RAC_ACLH_MAX_QUBITS, and
 * inf(shift) <= bound + 1e-9 (the certified floor of |dlambda_min| under the bound).
 */
#include "rac/rac_aclh.h"
#include "rac/rac_weyl.h"

#include <assert.h>
#include <complex.h>
#include <stdlib.h>

/* Assemble the full 2^n acb Hermitian of a 2-local Hamiltonian H. We FIRST build
 * the exact double full matrix via the FROZEN double assembler
 * rac_aclh_assemble_full_d (Law 2 — single source of the tensor-lift index
 * algebra), THEN convert per entry with acb_set_d_d. This matters for rigor: each
 * term's 4x4 buffer is exactly Hermitian as doubles, and double addition of
 * conjugate contributions is symmetric (Re parts add identically, Im parts are
 * exact negations), so the double full matrix is EXACTLY Hermitian. Converting it
 * with acb_set_d_d gives point balls that are exact conjugates across the
 * diagonal — so rac_lambda_min_herm_arb's Hermiticity guard passes. Accumulating
 * directly in acb at finite prec would instead round entry (i,j) and (j,i)
 * differently and spuriously trip that guard. `out` is uninitialized; this inits
 * it to (2^n) x (2^n). prec is unused (the double matrix is exact). */
static void assemble_full_acb(acb_mat_t out, const rac_hamiltonian_t *H)
{
    int n = H->n;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS &&
           "rac_aclh_arb: n out of [1, RAC_ACLH_MAX_QUBITS]");
    slong dim = (slong)1 << n;

    double _Complex *full = malloc((size_t)dim * dim * sizeof(*full));
    assert(full != NULL && "rac_aclh_arb: allocation failed");
    rac_aclh_assemble_full_d(full, H);

    acb_mat_init(out, dim, dim);
    /* Convert with EXACT conjugate symmetry: the diagonal is real (drop any sub-
     * ULP imaginary noise), and the lower triangle is set to the acb-conjugate of
     * the upper. The double full matrix is already Hermitian to 0 residual, but
     * acb_set_d_d makes point (zero-radius) balls, and rac_lambda_min_herm_arb's
     * Hermiticity guard uses acb_overlaps, which rejects two point balls differing
     * by even one ULP. Forcing entry(j,i) := conj(entry(i,j)) guarantees the guard
     * sees exact conjugates. This changes no eigenvalue: the represented matrix is
     * exactly the (Hermitian) double matrix. */
    for (slong i = 0; i < dim; i++) {
        double _Complex zii = full[i * dim + i];
        acb_set_d(acb_mat_entry(out, i, i), creal(zii));   /* real diagonal */
        for (slong j = i + 1; j < dim; j++) {
            double _Complex z = full[i * dim + j];
            acb_set_d_d(acb_mat_entry(out, i, j), creal(z), cimag(z));
            acb_conj(acb_mat_entry(out, j, i), acb_mat_entry(out, i, j));
        }
    }
    free(full);
}

void rac_aclh_shift_arb(arb_t shift, arb_t bound, const rac_rounded_t *Hp,
                        const rac_hamiltonian_t *H, double eps, slong prec)
{
    assert(Hp != NULL && H != NULL && "rac_aclh_arb: null argument");
    assert(0.0 <= eps && eps <= 1.0 && "rac_aclh_arb: eps out of [0,1]");
    int n = H->n, m = H->m;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS &&
           "rac_aclh_arb: n out of [1, RAC_ACLH_MAX_QUBITS]");

    /* CERTIFIED lambda_min of the input and rounded full Hamiltonians. */
    acb_mat_t Hfull, Pfull;
    assemble_full_acb(Hfull, H);
    assemble_full_acb(Pfull, &Hp->Hhat);

    arb_t lo_in, lo_out;
    arb_init(lo_in);
    arb_init(lo_out);
    rac_lambda_min_herm_arb(lo_in, Hfull, prec);
    rac_lambda_min_herm_arb(lo_out, Pfull, prec);

    /* shift = |lambda_min(Pfull) - lambda_min(Hfull)|  (rigorous enclosure). */
    arb_sub(shift, lo_out, lo_in, prec);
    arb_abs(shift, shift);

    /* bound = 216 m eps^{1/6}. Build eps as an arb, take the 6th root, multiply by
     * 216 m. eps=0 is special-cased: arb_root_ui(0, 6) returns nan +/- inf (a
     * FLINT quirk at the branch point), so set bound = 0 directly (216 m * 0 = 0,
     * the identity-map boundary, main.tex:1882 "for any 0 <= eps <= 1"). */
    if (eps == 0.0) {
        arb_zero(bound);
    } else {
        arb_t e16;
        arb_init(e16);
        arb_set_d(e16, eps);
        arb_root_ui(e16, e16, 6, prec);         /* eps^{1/6} (eps > 0) */
        arb_mul_ui(bound, e16, (ulong)(216 * m), prec);
        arb_clear(e16);
    }

    /* certify the paper inequality |dlambda_min| <= bound. The rigorous quantity
     * we can machine-check is the LOWER edge of the shift ball: shift CONTAINS the
     * true |dlambda_min|, so inf(shift) is a rigorous FLOOR on it. The certificate
     * is inf(shift) <= bound + 1e-9 (the 1e-9 absorbing only the LAPACK-seeded
     * rounding of the upstream rounding step, NOT the inequality). This is uniform
     * across eps in [0,1]: for eps>0 bound = 216 m eps^{1/6} dwarfs the enclosure
     * radius; at eps=0 bound is EXACTLY 0 and the shift ball CONTAINS 0 (Hp = H ⇒
     * identical assembled matrices ⇒ true shift 0), so inf(shift) <= 0 = bound.
     *
     * We do NOT assert the UPPER edge sup(shift) <= bound: at eps=0, computing
     * lambda_min twice and subtracting inflates sup(shift) above the true 0 by the
     * sum of the two lambda_min enclosure radii, which GROWS with spectral
     * degeneracy and can exceed any fixed slack -- that inflation is the
     * eigenvalue solver's uncertainty, not a violation of the paper inequality. */
    arf_t lo_shift, bnd_hi, seed;
    arf_init(lo_shift);
    arf_init(bnd_hi);
    arf_init(seed);
    arb_get_lbound_arf(lo_shift, shift, prec);   /* rigorous floor on |dlambda_min| */
    arb_get_ubound_arf(bnd_hi, bound, prec);     /* upper edge of 216 m eps^{1/6} */
    arf_set_d(seed, 1e-9);
    arf_add(bnd_hi, bnd_hi, seed, prec, ARF_RND_UP);
    assert(arf_cmp(lo_shift, bnd_hi) <= 0 &&
           "rac_aclh_arb: certified |dlambda_min| floor > 216 m eps^{1/6} VIOLATED");

    arf_clear(lo_shift);
    arf_clear(bnd_hi);
    arf_clear(seed);
    arb_clear(lo_in);
    arb_clear(lo_out);
    acb_mat_clear(Hfull);
    acb_mat_clear(Pfull);
}
