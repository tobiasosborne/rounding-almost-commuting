/* rac_opnxn.h — operator norm of a GENERAL n x n Hermitian matrix. An
 * INFRASTRUCTURE primitive (not a labelled paper result): the largest absolute
 * eigenvalue of an n x n Hermitian operator, generalizing the FROZEN 4x4
 * primitive rac_op4x4.h to arbitrary n. Needed by the 8x8 (3-qubit) commutator
 * in thm:comm-propagates-down (main.tex:1534, "commutativity propagates down"):
 * that theorem bounds the operator norm of a 3-qubit (8x8) object, which the 4x4
 * primitive cannot serve.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *  - Operator norm (the DEFINITION, main.tex:970-973):
 *      "The operator norm of a linear operator A in L(V,W) ... is given by
 *       ||A|| = sup_{||x||_2 = 1} ||A x||_2 ,
 *       where ||x||_2 = sqrt(<x,x>) is the standard Euclidean norm".
 *  - For a Hermitian matrix this equals the maximum absolute eigenvalue
 *    (used verbatim in the snapping-lemma proof, main.tex:1364-1366):
 *      "The operator norm of a Hermitian matrix equals the maximum absolute
 *       value of its eigenvalues."
 *    So for H = H^dagger (n x n) with eigenvalues lambda_0..lambda_{n-1}:
 *      ||H|| = max_i |lambda_i(H)|.
 *  This file realizes exactly that for arbitrary n. It is the n-dimensional
 *  generalization of rac_op4x4.h (which is the n=4 special case and serves as the
 *  cross-check oracle), built on the SAME two reuse paths.
 *
 * STORAGE CONVENTION (rac.h, row-major). An n x n operator is a length-n^2
 * row-major `double _Complex` buffer:  H[i*n + j] = entry (i,j),  i,j in 0..n-1.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex` via LAPACKE_zheev (Law 2:
 *    LAPACKE is already linked; the same reference rac_op4x4_d uses). 'N' =
 *    eigenvalues only, 'U' = upper triangle; return max|lambda|. zheev clobbers
 *    its matrix argument, so the impl copies H first.
 *  - arb  path (suffix _arb): FLINT acb/arb, returning a CERTIFIED enclosure of
 *    max|lambda|. It must handle DEGENERATE / repeated spectra (I_n, repeated
 *    eigenvalues, rotated degenerate blocks) WITHOUT aborting, so — exactly as
 *    rac_op4x4_arb — it uses NEITHER acb_mat_eig_simple (terminates on a
 *    non-isolable cluster) NOR acb_mat_eig_multiple (returns 0/nan on an
 *    exactly-diagonal repeated spectrum). Instead it seeds acb_mat_approx_eig_qr
 *    (floating-point eigenvalues + eigenvectors) and certifies with
 *    acb_mat_eig_global_enclosure (Bauer-Fike / Miyajima rigorous mag eps: every
 *    eigenvalue lies within eps of some seed value), then forms the balls
 *    B_k = E_approx[k] +- eps and returns max_k |B_k|. Never aborts; rigorous on
 *    any spectrum. |lambda| = |B_k| is taken with acb_abs (= certified
 *    sqrt(re^2+im^2) via arb_sqrtpos), so there is NO zero-straddling arb_sqrt
 *    (paper/FINDINGS.md §C8).
 * The primary cross-check is double vs arb@prec=53 (tests/test_opnxn.c):
 * certified containment of the double value AND a tight ball radius; plus the
 * n=4 AGREEMENT cross-check against the frozen rac_op4x4 oracle.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). Both paths assert n>=1
 * and that the input is Hermitian (H[i*n+j] == conj(H[j*n+i]) to a scaled
 * tolerance / overlap predicate). There is no spectral precondition: max|lambda|
 * is well defined on a degenerate spectrum (unlike a pinch, which needs a gap),
 * so degeneracy is a happy path here, not an error.
 */
#ifndef RAC_OPNXN_H
#define RAC_OPNXN_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* Operator norm of an n x n HERMITIAN H (row-major length-n^2, H[i*n+j]=(i,j)):
 *   ||H|| = max_i |lambda_i(H)|   (main.tex:970-973, 1364-1366),
 * via LAPACKE_zheev (eigenvalues only). Asserts n>=1 and H Hermitian. */
double rac_opnxn_opnorm_herm_d(const double _Complex *H, int n);

/* ---- arb path (suffix _arb; certified ball at precision `prec`) ----------- */

/* Operator norm of an n x n HERMITIAN acb_mat_t H as a CERTIFIED arb ball:
 *   out = enclosure of  max_i |lambda_i(H)|.
 * Handles degenerate/repeated spectra without aborting (acb_mat_approx_eig_qr
 * seed + acb_mat_eig_global_enclosure certification; max over the certified
 * balls B_k = E_approx[k] +- eps via acb_abs). `out` must be an initialized
 * arb_t; H must be a square (n x n) acb_mat_t. Asserts H is (numerically)
 * Hermitian. */
void rac_opnxn_opnorm_herm_arb(arb_t out, const acb_mat_t H, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_OPNXN_H */
