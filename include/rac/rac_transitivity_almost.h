/* rac_transitivity_almost.h — ROBUST transitivity of ALMOST-commutativity through
 * a gapped qubit pivot, lem:transitivity-almost (main.tex:1406-1422). Layer
 * "rac-iu1.6" of paper/DEPENDENCY_GRAPH.md: it sits on thm:pinch (rac_pinch.h),
 * the EXACT lem:transitivity (rac_transitivity.h), the commutator triangle
 * lem:transitivity-of-almost (rac_commutator_tri.h), and the 2x2 spectral
 * primitive (rac_qubit2x2.h). It is a KEY lemma feeding the main rounding theorem
 * (thm:transforming-hamiltonian, main.tex:1601, consumed at L1757/L1768 — see
 * paper/FINDINGS.md §C6: this ROBUST version, NOT the exact lem:transitivity).
 *
 * GROUND TRUTH (paper/src/main.tex:1406-1411, VERBATIM):
 *   "\begin{lemma}[Gapped spectra imply transitivity of almost-commutativity]
 *    \label{lem:transitivity-almost}
 *    Let A,B,C \in \mathrm{Herm}(\mathbb{C}^{2}) and suppose that B has non-zero
 *    spectral gap \Delta(B)=\Delta(B)=\lambda_{\max}(B) - \lambda_{\min}(B) > \xi.
 *    Then,
 *      \|[A,B]\| \leq \eps  and  \|[B,C]\| \leq \eps  implies
 *      \|[A,C]\| \leq \frac{2\eps}{\xi}\Big(\|A\| + \|C\| + \frac{\eps}{\xi}\Big).
 *    When \|A\|\leq 1, \|C\|\leq 1, and \xi \geq \eps > 0, the bound becomes
 *      \|[A, C]\| \leq \frac{4\eps}{\xi} + \frac{2\eps^2}{\xi^2}
 *                    \leq \frac{6\eps}{\xi}."
 * (paper/FINDINGS.md §C3: the doubled `\Delta(B)=\Delta(B)` is a harmless typo.)
 *
 * PROOF (main.tex:1414-1422, the realization is the WITNESS of this chain). By
 * thm:pinch, pinching by the gapped B gives A' = P_B(A) and C' = P_B(C) with
 *   [A', B] = [B, C'] = 0   and   ||A - A'|| = ||[A,B]||/Delta(B) <= eps/xi,
 *                                 ||C - C'|| = ||[B,C]||/Delta(B) <= eps/xi
 * (the EXACT equality thm:pinch, main.tex:1232, and Delta(B) > xi). By the EXACT
 * lem:transitivity (A', C' both commute with the gapped B) [C', A'] = 0. Chaining
 * the commutator triangle lem:transitivity-of-almost (main.tex:1002) TWICE:
 *   ||[A,C]|| <= 2 ||A-A'|| ||C|| + ||[A',C]||                     (triangle, A->A')
 *            <= (2eps/xi) ||C|| + ||[C,A']||                       ([C,A']=-[A',C])
 *            <= (2eps/xi) ||C|| + 2 ||C-C'|| ||A'|| + ||[C',A']||  (triangle, C->C')
 *            <= (2eps/xi) ||C|| + (2eps/xi) ||A'||                 ([C',A']=0)
 *            <= (2eps/xi) (||C|| + ||A|| + eps/xi),                (||A'|| <= ||A||+eps/xi)
 * the last step by the triangle inequality ||A'|| <= ||A|| + ||A-A'|| <= ||A|| +
 * eps/xi (paper/FINDINGS.md §C4: the `.tex` right-margin annotation prints
 * "||A'|| = ||A|| + eps/xi" but the correct relation is "<="; the DISPLAYED
 * inequality on that line is correct).
 *
 * GAPPED PRECONDITION (essential, main.tex:1407). Delta(B) > xi > 0 is what makes
 * pinching by B well-defined (unique eigenbasis, thm:pinch's denominator nonzero)
 * AND makes lem:transitivity apply. With Delta(B) = 0 the lemma is FALSE (the same
 * footnote counterexample as the exact case, main.tex:1382: B propto I, A = X,
 * C = Z give ||[A,B]||=||[B,C]||=0 yet ||[A,C]|| = 2). We FAIL LOUD (Rule 4) when
 * Delta(B) <= xi, and when ||[A,B]|| > eps or ||[B,C]|| > eps (the hypotheses).
 *
 * REALIZATION (the BOUND is the spec, Law 3). This is an INEQUALITY lemma, so the
 * deliverable is the CERTIFIED right-hand side, returned for the test to assert
 * ||[A,C]|| <= bound against:
 *   rac_transitivity_almost_bound_d(A,B,C,eps,xi) =
 *       (2*eps/xi) * (||A|| + ||C|| + eps/xi),
 * with ||A||, ||C|| the HERMITIAN op-norm rac_2x2_opnorm_herm_d (A, B, C are
 * Hermitian, main.tex:1406). The routine fail-loud asserts:
 *   - A, B, C Hermitian (via the frozen op-norm / gap primitives);
 *   - eps >= 0, xi > 0 (the lemma's parameters; xi > 0 is implied by Delta(B)>xi);
 *   - Delta(B) > xi          (the ESSENTIAL gap precondition, main.tex:1407);
 *   - ||[A,B]|| <= eps  and  ||[B,C]|| <= eps   (the hypotheses, main.tex:1408).
 * It does NOT itself return ||[A,C]||; the test computes that independently (the
 * frozen rac_2x2_commutator_norm_d) and asserts it does not exceed the bound, and
 * that the EMPIRICAL max ratio ||[A,C]||/bound <= 1 (Rule 6).
 *
 * PINCH WITNESS (makes the proof explicit, main.tex:1414). rac_transitivity_almost
 * _pinch_residual_d(A,B) forms A' = P_B(A) via the frozen rac_2x2_pinch_d and
 * returns ||A - A'||, which by thm:pinch EQUALS ||[A,B]||/Delta(B) and is <= eps/xi
 * under the hypotheses — the eps/xi quantity the bound is built from. The test
 * certifies the equality and the <= eps/xi bound.
 *
 * STORAGE CONVENTION (rac.h). Every 2x2 operator is a length-4 ROW-MAJOR
 * `double _Complex` buffer [A00, A01, A10, A11], i.e. A[i*2 + j] = entry (i,j).
 *
 * PRECISION. The bound is an explicit polynomial in op-norms and the two scalars
 * eps, xi — no spectral gap appears in the DENOMINATOR of the returned bound (xi
 * is a caller-supplied MACROSCOPIC threshold, not a computed near-zero gap), so the
 * double path is well-conditioned (CLAUDE.md "Elsewhere the bounds are explicit
 * polynomials in eps, so the double path suffices and arb is the certificate").
 * The pinch witness ||A - P_B(A)|| does carry the thm:pinch ~DBL_EPSILON/Delta(B)
 * conditioning (FINDINGS §C7), but Delta(B) > xi macroscopic keeps it benign. The
 * arb path certifies the bound and the pinch-residual equality; on a near-zero
 * pinch residual it uses arb_sqrtpos (FINDINGS §C8) for the certified ||A - A'||.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): the fast prec=53 anchor (rac_transitivity_almost.c).
 *  - arb  path (suffix _arb): FLINT acb/arb certified balls
 *    (rac_transitivity_almost_arb.c). The primary cross-check is double vs
 *    arb@prec=53 with certified containment + tight radius
 *    (tests/test_transitivity_almost.c).
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG): every assert checks a
 * paper (in)equality (a value), never "no crash" (Rule 5).
 */
#ifndef RAC_TRANSITIVITY_ALMOST_H
#define RAC_TRANSITIVITY_ALMOST_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* The right-hand side of lem:transitivity-almost (main.tex:1409):
 *   bound = (2*eps/xi) * (||A|| + ||C|| + eps/xi),
 * with ||A||, ||C|| the HERMITIAN op-norm (A, B, C Hermitian). Asserts A, B, C
 * Hermitian, eps >= 0, xi > 0, the ESSENTIAL gap precondition Delta(B) > xi
 * (main.tex:1407), and the commutation hypotheses ||[A,B]||, ||[B,C]|| <= eps
 * (main.tex:1408). Certifies the paper inequality ||[A,C]|| <= bound; the test
 * asserts that and that the empirical ratio ||[A,C]||/bound never exceeds 1. */
double rac_transitivity_almost_bound_d(const double _Complex A[4],
                                       const double _Complex B[4],
                                       const double _Complex C[4],
                                       double eps, double xi);

/* The thm:pinch WITNESS quantity of the proof (main.tex:1414): pinch X by the
 * gapped Hermitian pivot B (X' = P_B(X), frozen rac_2x2_pinch_d) and return
 * ||X - X'||, which by thm:pinch (main.tex:1232) EQUALS ||[X,B]||/Delta(B). Under
 * the hypothesis ||[X,B]|| <= eps and Delta(B) > xi this is <= eps/xi — the
 * quantity the bound is built from. Asserts X, B Hermitian and (via rac_2x2_pinch_d)
 * Delta(B) > 0. The test certifies the equality and the <= eps/xi bound. */
double rac_transitivity_almost_pinch_residual_d(const double _Complex X[4],
                                                const double _Complex B[4]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* Certified mirror of rac_transitivity_almost_bound_d: returns the bound
 * (2*eps/xi)*(||A||+||C||+eps/xi) as a verified arb ball `bound` (initialized).
 * eps, xi are exact arb_t scalars. Asserts A, B, C (numerically) Hermitian, eps
 * provably >= 0, xi provably > 0, Delta(B) PROVABLY > xi (a ball merely straddling
 * xi is rejected), and ||[A,B]||, ||[B,C]|| not PROVABLY above eps. */
void rac_transitivity_almost_bound_arb(arb_t bound, const acb_mat_t A,
                                       const acb_mat_t B, const acb_mat_t C,
                                       const arb_t eps, const arb_t xi,
                                       slong prec);

/* Certified mirror of rac_transitivity_almost_pinch_residual_d: ||X - P_B(X)|| as
 * a verified arb ball `res` (initialized), via the frozen rac_2x2_pinch_arb. On a
 * near-zero residual it uses arb_sqrtpos (FINDINGS §C8). Asserts X, B (numerically)
 * Hermitian and Delta(B) > 0. */
void rac_transitivity_almost_pinch_residual_arb(arb_t res, const acb_mat_t X,
                                                const acb_mat_t B, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_TRANSITIVITY_ALMOST_H */
