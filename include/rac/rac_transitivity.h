/* rac_transitivity.h — TRANSITIVITY OF COMMUTATIVITY through a gapped qubit
 * pivot, lem:transitivity (main.tex:1373-1396). Layer "rac-iu1.4" of
 * paper/DEPENDENCY_GRAPH.md: it sits directly on fact:sim-diag (rac_simdiag.h)
 * and the 2x2 spectral primitive (rac_qubit2x2.h), and is the EXACT predecessor
 * of the robust lem:transitivity-almost (main.tex:1406) and of step 1 of
 * lemma:double-extra-cheese in the rounding theorem.
 *
 * GROUND TRUTH (paper/src/main.tex:1373-1378, VERBATIM):
 *   "\begin{lemma}[Gapped spectra imply transitivity of commutativity]
 *    \label{lem:transitivity}
 *    Let A,B,C \in \mathrm{Herm}(\mathbb{C}^{2}) and suppose that B has non-zero
 *    spectral gap \Delta(B)=\lambda_{\max}(B) - \lambda_{\min}(B) > 0. Then,
 *        [A,B] = 0  and  [B,C] = 0  implies  [A,C]=0."
 *
 * PROOF (main.tex:1379-1396, the realization mirrors it). Since Delta(B) > 0, B
 * admits a UNIQUE eigenbasis {Pi, Pi^perp}. A commutes with B and C commutes with
 * B, so by simultaneous diagonalization (fact:sim-diag) BOTH diagonalize in that
 * one basis: A = a1 Pi + a2 Pi^perp, B = b1 Pi + b2 Pi^perp, C = c1 Pi + c2 Pi^perp.
 * Orthogonality of {Pi, Pi^perp} ([Pi,Pi]=[Pi,Pi^perp]=[Pi^perp,Pi^perp]=0) then
 * forces [A,C] = a1c2[Pi,Pi^perp] + a2c1[Pi^perp,Pi] + ... = 0.
 *
 * LOAD-BEARING FOOTNOTE (main.tex:1381-1382, the gap is ESSENTIAL). "If B is a
 * multiple of the identity, then any two non-commuting matrices will be a
 * counterexample." With Delta(B) = 0 (B propto I) every basis diagonalizes B, so
 * A and C need not share one: e.g. A = X, C = Z give [A,B]=[B,C]=0 (B commutes
 * with everything) yet [A,C] = [X,Z] != 0 (||[X,Z]|| = 2). Thus Delta(B) > 0 is
 * the hypothesis that makes the implication true; we FAIL LOUD when it is violated
 * (Rule 4) rather than return a meaningless residual.
 *
 * REALIZATION (this is an IMPLICATION theorem — realized as a CHECKED residual).
 * rac_transitivity_residual_d(A,B,C):
 *   (i)  asserts A,B,C Hermitian (via the FROZEN 2x2 primitives);
 *   (ii) FAIL-LOUD asserts the theorem's hypotheses at the boundary:
 *          Delta(B) > RAC_TRANS_GAP_TOL          (the ESSENTIAL gap precondition),
 *          ||[A,B]|| <= ctol  and  ||[B,C]|| <= ctol   (the commutation hypotheses,
 *          ctol scaled by input magnitude like rac_simdiag's COMM_TOL);
 *   (iii) RETURNS ||[A,C]|| in operator norm. The lemma GUARANTEES this is 0 under
 *         the hypotheses; the test certifies it is ~0 (<= ~1e-12 for O(1) inputs).
 * So the routine is the witness that the implication holds: it refuses the
 * hypothesis boundary (gap, commutation) and returns the conclusion's residual.
 *
 * WITNESS (optional, makes the proof explicit). rac_transitivity_witness_d also
 * returns B's UNIQUE eigenprojector Pi (from rac_2x2_herm_eig_d, gapped) and the
 * paired eigenvalues a1,a2,c1,c2 of A,C in that basis (via rac_simdiag on the
 * commuting pairs (A,B) and (C,B)), so a caller can reconstruct
 * A = a1 Pi + a2 (I-Pi), C = c1 Pi + c2 (I-Pi) — the proof's diagonalization.
 *
 * STORAGE CONVENTION (rac.h). Every 2x2 operator is a length-4 ROW-MAJOR
 * `double _Complex` buffer [A00, A01, A10, A11], i.e. A[i*2 + j] = entry (i,j).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb certified balls. The cross-check is
 *    double vs arb@prec=53 (tests/test_transitivity.c).
 *
 * REUSE (CLAUDE.md Law 2): the gap Delta(B), B's eigenprojector, the commutator
 * norms, and the simultaneous diagonalization come from the FROZEN
 * rac_2x2_gap_{d,arb}, rac_2x2_herm_eig_{d,arb}, rac_2x2_commutator_norm_d /
 * acb arithmetic, and rac_simdiag_{d,arb}. No bespoke linear algebra.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG): the asserts in (ii)
 * are the spec. Every assert checks a paper (in)equality (a value), never "no
 * crash" (Rule 5).
 */
#ifndef RAC_TRANSITIVITY_H
#define RAC_TRANSITIVITY_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Commutation tolerance for the lem:transitivity hypotheses [A,B]=[B,C]=0. A
 * genuine commuting pair built in double precision carries ||[.,.]|| ~ a few *
 * eps_mach * (||.|| ||.||); 1e-9 absolute is ~7 orders above that floor for O(1)
 * inputs yet far below any meaningful non-commutation. Scaled inside by
 * max(1, ||.|| ||.||) so it tracks input magnitude. Matches RAC_SIMDIAG_COMM_TOL
 * (the same fact:sim-diag premise underlies both). */
#define RAC_TRANS_COMM_TOL 1e-9

/* Gap threshold for the ESSENTIAL precondition Delta(B) > 0 (main.tex:1374).
 * Below it B counts as a multiple of the identity and the implication FAILS
 * (footnote, main.tex:1382): we abort. Above it B's eigenprojector is unique and
 * trustworthy (operating envelope Delta >> sqrt(DBL_EPSILON) ~ 1.5e-8; FINDINGS
 * §C7). 1e-7 sits a safe ~7x above that floor. Matches RAC_SIMDIAG_GAP_TOL. */
#define RAC_TRANS_GAP_TOL 1e-7

/* ---- double path (suffix _d) --------------------------------------------- */

/* Residual ||[A,C]|| in operator norm for the lem:transitivity setup
 * (main.tex:1373-1378). Asserts A,B,C Hermitian, Delta(B) > RAC_TRANS_GAP_TOL
 * (the essential gap precondition — fail-loud on B propto I, the footnote
 * counterexample), and ||[A,B]||, ||[B,C]|| <= ctol (the commutation hypotheses,
 * ctol = RAC_TRANS_COMM_TOL * max(1, ||.||||.||)). Returns ||[A,C]||, which the
 * lemma guarantees is 0 under the hypotheses. */
double rac_transitivity_residual_d(const double _Complex A[4],
                                   const double _Complex B[4],
                                   const double _Complex C[4]);

/* Same hypotheses and same ||[A,C]|| return value, but ALSO exposes the proof
 * witness: B's unique eigenprojector Pi[4] (the {Pi, I-Pi} of main.tex:1380) and
 * the paired eigenvalues of A and C in that basis,
 *     A = (*a1) Pi + (*a2) (I-Pi),   C = (*c1) Pi + (*c2) (I-Pi)
 * (main.tex:1383,1389). Pi, a1, a2, c1, c2 may each be NULL. */
double rac_transitivity_witness_d(const double _Complex A[4],
                                  const double _Complex B[4],
                                  const double _Complex C[4],
                                  double _Complex Pi[4], double *a1, double *a2,
                                  double *c1, double *c2);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* Certified mirror of rac_transitivity_residual_d: returns ||[A,C]|| as a
 * verified arb ball `res` (initialized). Asserts A,B,C (numerically) Hermitian,
 * that Delta(B) is PROVABLY > RAC_TRANS_GAP_TOL (a lower bound above the
 * threshold — a ball straddling it is rejected: the gap must be certified), and
 * that ||[A,B]||, ||[B,C]|| are not PROVABLY above ctol. */
void rac_transitivity_residual_arb(arb_t res, const acb_mat_t A,
                                   const acb_mat_t B, const acb_mat_t C,
                                   slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_TRANSITIVITY_H */
