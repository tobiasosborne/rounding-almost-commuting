/* rac_pinch.h — the PINCHING operator P_A and the project's headline exact-
 * equality oracle (thm:pinch). Layer 1 of paper/DEPENDENCY_GRAPH.md: it sits
 * directly on the 2x2 Hermitian spectral primitive (rac_qubit2x2.h) and is
 * reused by snapping, transitivity, and the multi-qubit pinching lemma
 * (lemma:double-extra-cheese).
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *  - def:pinching-operator (main.tex:1207-1217). For A in Herm(C^2) with spectral
 *    decomposition A = lambda_min Pi + lambda_max (I - Pi), the pinching operator
 *    P_A : L(C^2) -> L(C^2) is, for X in C^{2x2} (a GENERAL 2x2 matrix, NOT
 *    necessarily Hermitian),
 *        "P_A(X) = Pi X Pi + (I - Pi) X (I - Pi)"   (main.tex:1213-1214).
 *    Equivalently (main.tex:1276-1283): in A's eigenbasis P_A keeps the diagonal
 *    and drops the off-diagonal block (the off-diagonal-killing map).
 *  - thm:pinch (main.tex:1221-1235, EXACT EQUALITIES — not inequalities). For any
 *    B in C^{2x2},
 *        "[P_A(B), A] = 0"   and   "||B - P_A(B)|| = ||[B,A]|| / Delta(A)"
 *    where Delta(A) = lambda_max(A) - lambda_min(A) is the spectral gap
 *    (main.tex:1229-1234). The proof (main.tex:1237-1310): diagonalize A WLOG, so
 *    [B,A] = Delta(A) * [[0,B12],[-B21,0]], P_A(B) = diag(B11,B22), and
 *    B - P_A(B) = Delta(A)^{-1} Z [B,A]; unitary invariance under Z gives the
 *    equality. This is the cleanest oracle in the paper: a correct implementation
 *    reproduces it to machine precision, NOT merely an inequality (CLAUDE.md
 *    callout; paper/FINDINGS.md §A2).
 *
 * GAPPED PRECONDITION (paper/FINDINGS.md §C1, CLAUDE.md Rule 4). The eigenspace
 * projectors Pi, (I - Pi) are unique only when Delta(A) > 0. def:pinching-operator
 * does not state this, but pinching is only ever invoked on a gapped pivot. A
 * pinch by a numerically degenerate A (Delta(A) = 0) is a LOUD failure (the
 * underlying rac_2x2_herm_eig_d asserts Delta(A) > 0 when it forms Pi), never a
 * silent divide-by-near-zero. Callers must guarantee Delta(A) > 0.
 *
 * QUANTITATIVE OPERATING ENVELOPE (Delta(A) >> sqrt(DBL_EPSILON) ~ 1.5e-8).
 * Delta(A) > 0 is necessary but not sufficient for an ACCURATE double-path pinch.
 * The closed-form min-eigenspace projector (rac_qubit2x2.h, main.tex:980-985) is
 *     Pi = (lambda_max I - A) / Delta(A).
 * The numerator (lambda_max I - A) is an O(Delta) quantity formed by subtracting
 * O(1) entries a, d, b, so it carries an O(DBL_EPSILON) ABSOLUTE rounding error;
 * dividing by Delta amplifies that to an absolute error ~ DBL_EPSILON / Delta in
 * Pi (the projector ENTRIES stay O(1) and bounded, but their accuracy degrades).
 * Pi feeds P_A(B) = Pi B Pi + (I-Pi) B (I-Pi), so the thm:pinch residual grows as
 *     | ||B - P_A(B)|| - ||[B,A]||/Delta(A) |  ~  ||B|| * DBL_EPSILON / Delta(A).
 * (The RHS ||[B,A]||/Delta(A) is computed accurately: ||[B,A]|| ~ Delta cancels
 * the division, so the blow-up is entirely on the LHS.) Keeping the exact equality
 * (main.tex:1229-1234) to ~half machine precision, residual < tol with
 * tol ~ sqrt(DBL_EPSILON) ~ 1.5e-8, therefore requires
 *     Delta(A) > DBL_EPSILON / tol  ~  sqrt(DBL_EPSILON)  ~  1.5e-8.
 * Concretely the worst residual is ~ DBL_EPSILON/Delta: ~1e-12 at Delta=1e-3,
 * ~1e-9 at Delta=1e-6 (a vacuous-looking 1/Delta growth that the diagonal-pivot
 * special case hides because there the numerator is exact). NB the blow-up is real
 * only for a ROTATED pivot (generic eigenbasis, A01 != 0); a diagonal small-gap A
 * pinches exactly. This is a robustness / operating-envelope note, NOT a change to
 * the impl: the rounding pipeline keeps every pivot eta-gapped with eta MACROSCOPIC
 * (eta_2 = eps^{1/3}, eta_1 <= 5 eps^{1/6}; main.tex:1779), comfortably above
 * sqrt(DBL_EPSILON) for any usable eps, so callers satisfy this by construction.
 * The arb path (suffix _arb) does NOT silently lie under a small gap: its certified
 * ball WIDENS as ~ 2^{-prec}/Delta, correctly reporting the lost confidence.
 *
 * STORAGE CONVENTION (rac.h). Every 2x2 operator is a length-4 ROW-MAJOR
 * `double _Complex` buffer [A00, A01, A10, A11], i.e. A[i*2 + j] = entry (i,j).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb, the certified enclosure. It computes the
 *    SAME P_A(B) = Pi B Pi + (I-Pi) B (I-Pi) with the certified projector from
 *    rac_2x2_herm_eig_arb. The primary cross-check is double vs arb@prec=53.
 */
#ifndef RAC_PINCH_H
#define RAC_PINCH_H

#include <complex.h>

#include <flint/acb_mat.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* PINCH B by the Hermitian pivot A: out = P_A(B) = Pi B Pi + (I-Pi) B (I-Pi)
 * (def:pinching-operator, main.tex:1213-1214). Pi is the lambda_min eigenspace
 * projector of A (the convention fixed at main.tex:1240-1248). B is a GENERAL 2x2
 * complex matrix (need not be Hermitian). All buffers are length-4 row-major;
 * `out` must alias neither A nor B. Asserts A is Hermitian and (via
 * rac_2x2_herm_eig_d) Delta(A) > 0 — pinching by a degenerate pivot is a loud
 * error (paper/FINDINGS.md §C1). */
void rac_2x2_pinch_d(double _Complex out[4], const double _Complex A[4],
                     const double _Complex B[4]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* PINCH B by the Hermitian pivot A in the certified (acb) path:
 * out = Pi B Pi + (I-Pi) B (I-Pi), with Pi the certified lambda_min projector
 * from rac_2x2_herm_eig_arb. `out` must be an initialized 2x2 acb_mat_t; A, B are
 * 2x2 acb_mat_t. Requires a provably positive gap Delta(A) > 0 (asserted while
 * forming Pi). Asserts A is (numerically) Hermitian. */
void rac_2x2_pinch_arb(acb_mat_t out, const acb_mat_t A, const acb_mat_t B,
                       slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_PINCH_H */
