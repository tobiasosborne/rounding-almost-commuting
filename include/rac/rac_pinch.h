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
 * The thm:pinch residual
 *     R(Delta) = | ||B - P_A(B)|| - ||[B,A]||/Delta(A) |
 * grows as ~ ||B|| * DBL_EPSILON / Delta(A) as the gap shrinks. (Empirically
 * R*Delta/DBL_EPSILON is flat ~ 1 across 7 decades of gap — a clean 1/Delta law,
 * NOT 1/Delta^2.) TWO INDEPENDENT error channels feed this single ~DBL_EPSILON/Delta
 * conditioning; either alone suffices, and the test fixture activates both:
 *
 *   (LHS channel — ROTATED pivot.) The closed-form min-eigenspace projector (the
 *   closed form of rac_qubit2x2.h, src/rac_qubit2x2.c:75-80, derived from the
 *   spectral decomposition at main.tex:980-985) is
 *       Pi = (lambda_max I - A) / Delta(A).
 *   When A is ROTATED (generic eigenbasis, A01 != 0), the OFF-DIAGONAL numerator
 *   entry is the O(Delta) quantity A01 formed from an O(1)-scaled b, so it carries
 *   O(DBL_EPSILON) ABSOLUTE rounding error; dividing by Delta amplifies that to
 *   ~ DBL_EPSILON/Delta in Pi. Pi feeds the LHS P_A(B) = Pi B Pi + (I-Pi)B(I-Pi),
 *   so ||B - P_A(B)|| inherits the error. (For a DIAGONAL A, A01 = 0 exactly, Pi is
 *   the exact diag(1,0)/diag(0,1) projector, P_A(B) = diag(B11,B22) is exact, and
 *   this LHS channel is OFF.)
 *
 *   (RHS channel — O(1) diagonal SHIFT s.) The RHS ||[B,A]||/Delta(A) is NOT immune.
 *   When A carries an O(1) diagonal shift s (A = sI + (Delta/2) n.sigma, the generic
 *   case), forming [B,A] = BA - AB cancels the O(1) s-terms: e.g.
 *       [B,A]_01 = B11*A01 + B12*A22 - (A11*B12 + A12*B22),
 *   whose s*B12 contributions cancel to leave an O(Delta) result carrying
 *   O(DBL_EPSILON * |s*B|) ABSOLUTE cancellation error; dividing by Delta amplifies
 *   it to ~ DBL_EPSILON/Delta in the RHS. This channel is active even for a DIAGONAL
 *   pivot (where the LHS is exact): a diagonal A WITH shift s shows the FULL
 *   ~DBL_EPSILON/Delta blow-up entirely through the RHS.
 *
 * The residual collapses to the ~DBL_EPSILON floor (the conditioning becomes
 * VACUOUS) ONLY when A is BOTH diagonal AND shift-free — all entries O(Delta) — so
 * neither channel fires. The near-threshold fixture (rand_rotated_pivot) combines a
 * generic direction (rotated Pi numerator, LHS channel) with an O(1) shift s=frand()
 * (shifted commutator, RHS channel) precisely so BOTH channels are active; the O(1)
 * SHIFT s — not the rotation alone — is the load-bearing anti-vacuity element.
 *
 * Keeping the exact equality (main.tex:1229-1234) to ~half machine precision,
 * residual < tol with tol ~ sqrt(DBL_EPSILON) ~ 1.5e-8, therefore requires
 *     Delta(A) > DBL_EPSILON / tol  ~  sqrt(DBL_EPSILON)  ~  1.5e-8.
 * Concretely the worst residual is ~ DBL_EPSILON/Delta: ~1e-12 at Delta=1e-3,
 * ~1e-9 at Delta=1e-6. This is a robustness / operating-envelope note, NOT a change
 * to the impl: the rounding pipeline keeps every pivot eta-gapped with eta
 * MACROSCOPIC (eta_2 = eps^{1/3}, eta_1 <= 5 eps^{1/6}; main.tex:1779), comfortably
 * above sqrt(DBL_EPSILON) for any usable eps, so callers satisfy this by
 * construction. The arb path (suffix _arb) does NOT silently lie under a small gap:
 * its certified ball WIDENS as ~ 2^{-prec}/Delta, correctly reporting lost
 * confidence.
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
