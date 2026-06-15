/* rac_qubit2x2.h — the 2x2 Hermitian spectral primitive and small-matrix
 * helpers. This is Layer 0 of paper/DEPENDENCY_GRAPH.md: the foundation every
 * later core (pinch, snap, gapped Pauli decomposition, transitivity) reduces to.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096):
 *  - Spectral decomposition of a 2x2 Hermitian and the projectors Pi, (I-Pi):
 *    "A = lambda_1 Pi + lambda_2 (I - Pi)" (main.tex:980), the lambda_i real
 *    eigenvalues, Pi the projector onto the eigenspace (main.tex:978-982). The
 *    pinch proof fixes the convention Pi = projector onto the lambda_min space:
 *    A = diag(lambda_min, lambda_max), Pi = diag(1,0) (main.tex:1240-1248).
 *  - Spectral gap "Delta(A) := |lambda_1 - lambda_2|" (main.tex:983-985).
 *  - Operator norm "||A|| = sup_{||x||=1} ||A x||" (main.tex:970-973); for a
 *    Hermitian this equals max(|lambda_min|, |lambda_max|) (used in the snapping
 *    lemma proof, main.tex:1364-1366); for a general 2x2 it is the largest
 *    singular value.
 *  - Commutator "[A,B] := AB - BA" (main.tex:989-991); almost-commutation is
 *    measured by ||[A,B]|| in OPERATOR norm (main.tex:993-997).
 *
 * CLOSED FORM (verified against main.tex:980-985). For
 *    A = [[a, b], [conj(b), d]],  a, d real,
 *  let  s = (a + d) / 2  (half-trace)  and  r = sqrt((a - d)^2 + 4|b|^2).  Then
 *    lambda_min = s - r/2,   lambda_max = s + r/2,   Delta(A) = r,
 *  and the projector onto the lambda_min eigenspace is, when Delta(A) > 0,
 *    Pi_min = (A - lambda_max I) / (lambda_min - lambda_max).
 *  We prefer this closed form to a library eigensolver (Law 2): for the 2x2
 *  Hermitian case it is exact up to rounding and has no aborting degenerate
 *  branch. It is validated against LAPACKE_zheev (double) and certified against
 *  the arb path (tests/test_qubit2x2.c).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb, returning certified balls. It
 *    computes the SAME closed form with arb arithmetic; it deliberately does
 *    NOT call acb_mat_eig_simple, which ABORTS on a repeated eigenvalue (a 2x2
 *    Hermitian is degenerate whenever b = 0 and a = d).
 *
 * STORAGE CONVENTION (rac.h). A 2x2 operator is a length-4 ROW-MAJOR
 * `double _Complex` buffer [A00, A01, A10, A11], i.e. A[i*2 + j] = entry (i,j).
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). The eig/gap/Hermitian
 * op-norm routines assert their input is Hermitian (A01 == conj(A10), imaginary
 * diagonal ~ 0). The eigenprojector routine additionally asserts Delta(A) > 0,
 * the unique-eigenbasis precondition (paper/FINDINGS.md §C1): a pinch by a
 * numerically degenerate operator is a loud error, not a divide-by-near-zero.
 */
#ifndef RAC_QUBIT2X2_H
#define RAC_QUBIT2X2_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* Eigenvalues and the min-eigenspace projector of a 2x2 Hermitian A (row-major
 * [A00,A01,A10,A11]). On return *lmin <= *lmax are the eigenvalues
 * (main.tex:980-982). If Pi_min != NULL it is filled with the projector onto the
 * lambda_min eigenspace (the "Pi" of A = lambda_min Pi + lambda_max (I-Pi),
 * main.tex:1240-1248); this REQUIRES Delta(A) > 0 and asserts it. With
 * Pi_min == NULL only the eigenvalues are computed and no gap precondition is
 * imposed (degenerate spectra are fine). Asserts A is Hermitian. */
void rac_2x2_herm_eig_d(const double _Complex A[4], double *lmin, double *lmax,
                        double _Complex Pi_min[4]);

/* Spectral gap Delta(A) = |lambda_max - lambda_min| = sqrt((a-d)^2 + 4|b|^2) of
 * a 2x2 Hermitian A (main.tex:983-985). Asserts A is Hermitian. */
double rac_2x2_gap_d(const double _Complex A[4]);

/* Operator norm of a 2x2 HERMITIAN A: max(|lambda_min|, |lambda_max|)
 * (main.tex:970-973, 1364-1366). Asserts A is Hermitian. */
double rac_2x2_opnorm_herm_d(const double _Complex A[4]);

/* Operator norm of a GENERAL (not necessarily Hermitian) 2x2 A: the largest
 * singular value, = sqrt(lambda_max(A^dagger A)) (main.tex:970-973). Used for
 * commutator norms (a commutator of Hermitians is anti-Hermitian, not
 * Hermitian, so rac_2x2_opnorm_herm_d does not apply). */
double rac_2x2_opnorm_d(const double _Complex A[4]);

/* Commutator out = [A,B] = AB - BA (main.tex:989-991), row-major 2x2.
 * out may alias neither A nor B. */
void rac_2x2_commutator_d(double _Complex out[4], const double _Complex A[4],
                          const double _Complex B[4]);

/* ||[A,B]|| in operator norm (main.tex:993-997) for 2x2 A, B. */
double rac_2x2_commutator_norm_d(const double _Complex A[4],
                                 const double _Complex B[4]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* Convert a row-major length-4 `double _Complex` buffer into an initialized
 * 2x2 acb_mat_t (exact, zero-radius balls). Bridge for callers/tests. */
void rac_2x2_d_to_acb_mat(acb_mat_t out, const double _Complex A[4]);

/* Eigenvalues lmin <= lmax (certified arb balls) and, if Pi_min != NULL, the
 * min-eigenspace projector of a 2x2 Hermitian acb_mat_t A, via the SAME closed
 * form as the double path (arb arithmetic; no acb_mat_eig_simple). Pi_min must
 * be an initialized 2x2 acb_mat_t. Requires Delta(A) > 0 when Pi_min != NULL.
 * Asserts A is (numerically) Hermitian. lmin, lmax must be initialized. */
void rac_2x2_herm_eig_arb(arb_t lmin, arb_t lmax, acb_mat_t Pi_min,
                          const acb_mat_t A, slong prec);

/* Spectral gap Delta(A) as a certified arb ball (main.tex:983-985). */
void rac_2x2_gap_arb(arb_t gap, const acb_mat_t A, slong prec);

/* Operator norm of a 2x2 HERMITIAN A as a certified arb ball:
 * max(|lambda_min|, |lambda_max|). */
void rac_2x2_opnorm_herm_arb(arb_t nrm, const acb_mat_t A, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_QUBIT2X2_H */
