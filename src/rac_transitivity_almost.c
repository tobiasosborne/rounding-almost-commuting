/* rac_transitivity_almost.c — double-path ROBUST transitivity of ALMOST-
 * commutativity through a gapped qubit pivot, lem:transitivity-almost
 * (main.tex:1406-1422). Layer "rac-iu1.6". The arb (certified) path lives in
 * rac_transitivity_almost_arb.c so each file stays under the ~200 LOC limit
 * (CLAUDE.md Rule 10).
 *
 * LEMMA (main.tex:1407-1411, VERBATIM):
 *   "Let A,B,C \in Herm(C^2) and suppose that B has non-zero spectral gap
 *    Delta(B) = lambda_max(B) - lambda_min(B) > xi. Then,
 *      ||[A,B]|| <= eps  and  ||[B,C]|| <= eps  implies
 *      ||[A,C]|| <= (2 eps / xi) ( ||A|| + ||C|| + eps/xi )."
 * (FINDINGS §C3: doubled Delta(B)=Delta(B) typo in the .tex; read once.)
 *
 * REALIZATION (the BOUND is the spec, Law 3). This INEQUALITY lemma is realized as
 * its certified RIGHT-HAND SIDE: bound = (2 eps / xi)(||A|| + ||C|| + eps/xi), with
 * ||A||, ||C|| the HERMITIAN op-norm (A,B,C Hermitian, main.tex:1406). The routine
 * fail-loud asserts the lemma's parameters and hypotheses, then returns the bound;
 * the test asserts ||[A,C]|| <= bound and that the empirical ratio never exceeds 1.
 *
 * The proof (main.tex:1414-1422) pinches A,C by the gapped B (A'=P_B(A),
 * C'=P_B(C)), uses thm:pinch ||A-A'|| = ||[A,B]||/Delta(B) <= eps/xi, lem:transitivity
 * [A',C']=0, and the commutator triangle lem:transitivity-of-almost twice. The
 * eps/xi self-term in the bound is the ||A-A'|| building block (||A'|| <= ||A|| +
 * eps/xi, FINDINGS §C4: the .tex margin annotation should be "<=", triangle ineq);
 * dropping it under-bounds (the mutation in tests/test_transitivity_almost.c).
 *
 * PINCH WITNESS. rac_transitivity_almost_pinch_residual_d(X,B) returns ||X-P_B(X)||
 * via the frozen rac_2x2_pinch_d; thm:pinch (main.tex:1232) makes it equal
 * ||[X,B]||/Delta(B), <= eps/xi under the hypotheses — the building block above.
 *
 * REUSE (CLAUDE.md Law 2): the Hermitian op-norms ||A||,||C|| from
 * rac_2x2_opnorm_herm_d, the gap Delta(B) from rac_2x2_gap_d, the commutator
 * hypotheses from rac_2x2_commutator_norm_d, and the pinch P_B from
 * rac_2x2_pinch_d. All FROZEN. No bespoke linear algebra.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): the parameter, gap, and commutation asserts ARE
 * the spec; each checks a paper (in)equality (a value), never "no crash" (Rule 5).
 */
#include "rac/rac_transitivity_almost.h"

#include <assert.h>
#include <complex.h>

#include "rac/rac_pinch.h"
#include "rac/rac_qubit2x2.h"

double rac_transitivity_almost_bound_d(const double _Complex A[4],
                                       const double _Complex B[4],
                                       const double _Complex C[4],
                                       double eps, double xi)
{
    /* Parameters: eps >= 0 (a commutator-norm budget), xi > 0 (a gap threshold,
     * implied positive by Delta(B) > xi but asserted directly for a clear msg). */
    assert(eps >= 0.0 && "rac_transitivity_almost: eps < 0 (invalid budget)");
    assert(xi > 0.0 && "rac_transitivity_almost: xi <= 0 (invalid gap threshold)");

    /* The ESSENTIAL gap precondition Delta(B) > xi (main.tex:1407; STRICT — the
     * footnote main.tex:1382 makes the lemma false at Delta(B)=0, and the pinch
     * denominator Delta(B) must clear xi). rac_2x2_gap_d asserts B Hermitian. */
    double dB = rac_2x2_gap_d(B);
    assert(dB > xi &&
           "rac_transitivity_almost: Delta(B) <= xi (gap precondition, main.tex:1407)");

    /* The commutation hypotheses ||[A,B]||, ||[B,C]|| <= eps (main.tex:1408).
     * rac_2x2_opnorm_herm_d asserts A, C Hermitian as a side effect. */
    double nA = rac_2x2_opnorm_herm_d(A);
    double nC = rac_2x2_opnorm_herm_d(C);
    double cAB = rac_2x2_commutator_norm_d(A, B);
    double cBC = rac_2x2_commutator_norm_d(B, C);
    /* a tiny relative slack absorbs the op-norm rounding floor (each is a 2x2
     * singular value ~ a few ulp); the budget eps is the paper hypothesis. */
    double htol = 1e-12 * (1.0 + eps);
    assert(cAB <= eps + htol &&
           "rac_transitivity_almost: ||[A,B]|| > eps (hypothesis violated)");
    assert(cBC <= eps + htol &&
           "rac_transitivity_almost: ||[B,C]|| > eps (hypothesis violated)");

    /* bound = (2 eps / xi) ( ||A|| + ||C|| + eps/xi )  (main.tex:1409). The eps/xi
     * SELF-TERM is the ||A'|| <= ||A|| + eps/xi building block — load-bearing. */
    double ex = eps / xi;
    return (2.0 * ex) * (nA + nC + ex);
}

double rac_transitivity_almost_pinch_residual_d(const double _Complex X[4],
                                                const double _Complex B[4])
{
    /* X' = P_B(X) (def:pinching-operator, main.tex:1213) via the frozen pinch;
     * rac_2x2_pinch_d asserts B Hermitian and Delta(B) > 0. */
    double _Complex Xp[4], D[4];
    rac_2x2_pinch_d(Xp, B, X);
    for (int k = 0; k < 4; k++) D[k] = X[k] - Xp[k];
    /* ||X - P_B(X)|| (thm:pinch: == ||[X,B]||/Delta(B), main.tex:1232). X - P_B(X)
     * is the off-diagonal block in B's eigenbasis (not Hermitian), so the GENERAL
     * singular-value op-norm rac_2x2_opnorm_d applies, not the Hermitian one. */
    return rac_2x2_opnorm_d(D);
}
