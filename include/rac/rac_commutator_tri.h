/* rac_commutator_tri.h — the commutator triangle / sub-multiplicativity bound
 * (Layer 0 leaf of paper/DEPENDENCY_GRAPH.md). This is the elementary inequality
 * the robust-transitivity lemma (lem:transitivity-almost, main.tex:1406) and the
 * main rounding theorem (thm:transforming-hamiltonian, main.tex:1601, at
 * main.tex:1684/1686/1694) stand on; it reduces commutator-distance accounting to
 * the operator-norm triangle inequality and sub-multiplicativity.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *  - lem:transitivity-of-almost-commutatitivty (main.tex:999-1004, "TransitivityLeadingFact").
 *    VERBATIM (main.tex:1000-1003):
 *      "Let A,B,C in C^{d x d} be arbitrary matrices. Then,
 *           || [A,C] || <= 2 . ||A-B|| . ||C|| + || [B,C] ||."
 *    PROOF (main.tex:1006-1019), verbatim chain:
 *      [A,C] = [A-B,C] + [B,C]                                  (linearity, L1009)
 *      ||[A,C]|| = ||[A-B,C] + [B,C]||                          (L1013)
 *               <= ||[A-B,C]|| + ||[B,C]||                      (triangle ineq, L1014)
 *               = ||(A-B)C - C(A-B)|| + ||[B,C]||               (L1015)
 *               <= ||(A-B)C|| + ||C(A-B)|| + ||[B,C]||          (triangle ineq, L1016)
 *               <= 2 . ||A-B|| . ||C|| + ||[B,C]||.             (sub-mult, L1017)
 *    The constant 2 and the OPERATOR norm are EXACT (CLAUDE.md "Domain
 *    hallucination-risk callouts": this paper is operator-norm throughout,
 *    main.tex:993-997). Do NOT loosen the 2 to O(1): test (3) below exhibits the
 *    witness A=X, B=0, C=Y where ||[X,Y]|| = 2 = 2.||X||.||Y|| makes the bound
 *    exactly tight (ratio LHS/bound = 1), so the 2 cannot be lowered.
 *
 * REALIZATION. A, B, C are ARBITRARY 2x2 complex matrices (NOT necessarily
 * Hermitian, per main.tex:1000), so every norm here is the GENERAL singular-value
 * operator norm:
 *     bound(A,B,C) = 2 . ||A-B|| . ||C|| + ||[B,C]||,
 * with ||.|| = rac_2x2_opnorm_d (largest singular value, NOT the Hermitian
 * max|lambda|; reused FROZEN primitive) and ||[.,.]|| = rac_2x2_commutator_norm_d
 * (which routes through rac_2x2_opnorm_d). The CERTIFICATION the test asserts is
 *     || [A,C] || <= bound(A,B,C)     for all A,B,C.
 * This is an INEQUALITY oracle (Law 3 "the bound IS the spec"), not an equality:
 * the bound is tight only in special configurations (test (2): B=A gives equality
 * to ~1e-13; test (3): the X,0,Y witness gives ratio 1).
 *
 * STORAGE CONVENTION (rac.h). Each 2x2 operator is a length-4 ROW-MAJOR
 * `double _Complex` buffer [A00, A01, A10, A11], i.e. A[i*2 + j] = entry (i,j).
 *
 * PRECISION. The bound is an explicit polynomial in operator norms — no spectral
 * gap, no near-singular denominator — so the double path is well-conditioned
 * everywhere (each op-norm is a benign 2x2 singular-value computation; CLAUDE.md
 * "Elsewhere the bounds are explicit polynomials in eps, so the double path
 * suffices and arb is the certificate"). The arb path is the certificate: it
 * recomputes bound(A,B,C) and ||[A,C]|| as acb balls and proves
 *     bound - ||[A,C]|| >= 0
 * as an arb ball whose lower bound is provably non-negative.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): the fast prec=53 anchor (rac_commutator_tri.c).
 *  - arb  path (suffix _arb): FLINT acb/arb certified balls (rac_commutator_tri_arb.c).
 * The primary cross-check is double vs arb@prec=53 (tests/test_commutator_tri.c).
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). The lemma is stated for
 * ARBITRARY matrices (main.tex:1000), so there is NO Hermiticity or gap
 * precondition to assert here: every input is admissible. The defensive invariant
 * that IS load-bearing is the inequality itself — the test asserts (via assert,
 * with concrete numbers) that the realized ||[A,C]|| never exceeds the realized
 * bound, on random and adversarial near-boundary triples.
 */
#ifndef RAC_COMMUTATOR_TRI_H
#define RAC_COMMUTATOR_TRI_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* The right-hand side of lem:transitivity-of-almost-commutatitivty
 * (main.tex:1002): bound = 2 . ||A-B|| . ||C|| + ||[B,C]||, with ||.|| the
 * GENERAL singular-value operator norm (A,B,C arbitrary 2x2 complex, row-major
 * [.,.,.,.]). Certifies the paper inequality ||[A,C]|| <= bound for every A,B,C;
 * the test asserts that. */
double rac_commutator_tri_bound_d(const double _Complex A[4],
                                  const double _Complex B[4],
                                  const double _Complex C[4]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* The same bound 2 . ||A-B|| . ||C|| + ||[B,C]|| as a certified arb ball, A,B,C
 * being 2x2 acb_mat_t. `bound` must be an initialized arb_t. The general op-norm
 * is ||M|| = sqrt(lambda_max(M^dagger M)) (M^dagger M Hermitian PSD); the
 * commutator [B,C] = BC - CB is formed with acb_mat_mul. The cross-check
 * (tests/test_commutator_tri.c) certifies bound - ||[A,C]|| >= 0 as an arb ball
 * provably >= 0, and certifies this arb bound contains the double bound. */
void rac_commutator_tri_bound_arb(arb_t bound, const acb_mat_t A,
                                  const acb_mat_t B, const acb_mat_t C,
                                  slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_COMMUTATOR_TRI_H */
