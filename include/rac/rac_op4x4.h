/* rac_op4x4.h — operator norm of a 4x4 Hermitian matrix. An INFRASTRUCTURE
 * primitive (not a labelled paper result): the largest absolute eigenvalue of a
 * 2-qubit (4x4) Hermitian operator. Needed by fact:op-norm-ptrace (main.tex:1055,
 * Section 2/3) and lem:opnorm-orthog-components (main.tex:1483, Section 4/5),
 * which both bound the operator norm of 4x4 objects (partial-trace bounds and the
 * orthogonal-Pauli-component sum).
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *  - Operator norm (the DEFINITION, main.tex:970-973):
 *      "||A|| = sup_{||x||_2 = 1} ||A x||_2".
 *  - For a Hermitian matrix this equals the maximum absolute eigenvalue
 *    (used verbatim in the snapping-lemma proof, main.tex:1364-1366):
 *      "The operator norm of a Hermitian matrix equals the maximum absolute
 *       value of its eigenvalues."
 *    So for H = H^dagger with eigenvalues lambda_0..lambda_3:
 *      ||H|| = max_i |lambda_i(H)|.
 *  This file realizes exactly that for the 4x4 Hermitian case. (The 2x2
 *  Hermitian op-norm already lives in rac_qubit2x2.h via the closed form; this is
 *  its 4x4 sibling, where a 4x4 closed form is impractical so we use an
 *  eigensolver — LAPACKE for the double anchor, certified FLINT eig for arb.)
 *
 * STORAGE CONVENTION (rac.h, row-major). A 4x4 operator is a length-16 row-major
 * `double _Complex` buffer:  H[i*4 + j] = entry (i,j),  i,j in {0,1,2,3}.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex` via LAPACKE_zheev (Law 2:
 *    LAPACKE is already linked and is the reference the 2x2 closed form is
 *    validated against). Eigenvalues only ('N'); return max|lambda|.
 *  - arb  path (suffix _arb): FLINT acb/arb, returning a CERTIFIED enclosure of
 *    max|lambda|. It must handle DEGENERATE / repeated spectra (I_4, diag(2,2,
 *    -2,-2), rotated block-degenerate Hermitians) WITHOUT aborting, so it uses
 *    NEITHER acb_mat_eig_simple (which terminates on a non-isolable cluster) NOR
 *    acb_mat_eig_multiple (which, despite handling multiplicities for most inputs,
 *    returns 0 / nan on an exactly-diagonal repeated spectrum such as
 *    diag(2,2,-2,-2) — see src/rac_op4x4_arb.c for the empirical rationale).
 *    Instead it seeds acb_mat_approx_eig_qr (floating-point eigenvalues +
 *    eigenvectors) and certifies with acb_mat_eig_global_enclosure
 *    (Bauer-Fike / Miyajima rigorous mag eps: every eigenvalue lies within eps of
 *    some seed value), then forms the balls B_k = E_approx[k] +- eps and returns
 *    max_k |B_k|. This never aborts and is rigorous on any spectrum.
 *    |lambda| = |B_k| is taken with acb_abs (= certified sqrt(re^2+im^2) via
 *    arb_sqrtpos), so there is no zero-straddling arb_sqrt (paper/FINDINGS.md §C8).
 * The primary cross-check is double vs arb@prec=53 (tests/test_op4x4.c):
 * certified containment of the double value AND a tight ball radius.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). Both paths assert the
 * input is Hermitian (H[i*4+j] == conj(H[j*4+i]) to a scaled tolerance / overlap
 * predicate). There is no spectral precondition: max|lambda| is well defined on a
 * degenerate spectrum (unlike a pinch, which needs a gap), so degeneracy is a
 * happy path here, not an error.
 */
#ifndef RAC_OP4X4_H
#define RAC_OP4X4_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* Operator norm of a 4x4 HERMITIAN H (row-major length-16, H[i*4+j] = (i,j)):
 *   ||H|| = max_i |lambda_i(H)|   (main.tex:970-973, 1364-1366),
 * via LAPACKE_zheev (eigenvalues only). Asserts H is Hermitian. */
double rac_op4x4_opnorm_herm_d(const double _Complex H[16]);

/* ---- arb path (suffix _arb; certified ball at precision `prec`) ----------- */

/* Operator norm of a 4x4 HERMITIAN acb_mat_t H as a CERTIFIED arb ball:
 *   out = enclosure of  max_i |lambda_i(H)|.
 * Handles degenerate/repeated spectra without aborting (acb_mat_approx_eig_qr
 * seed + acb_mat_eig_global_enclosure certification; max over the certified
 * balls B_k = E_approx[k] +- eps via acb_abs). `out` must be an initialized
 * arb_t; H must be a 4x4 acb_mat_t. Asserts H is (numerically) Hermitian. */
void rac_op4x4_opnorm_herm_arb(arb_t out, const acb_mat_t H, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_OP4X4_H */
