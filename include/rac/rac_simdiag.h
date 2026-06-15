/* rac_simdiag.h — simultaneous diagonalization of two EXACTLY-COMMUTING 2x2
 * Hermitian matrices (Layer "rac-iu1.1" of paper/DEPENDENCY_GRAPH.md). Realizes
 * fact:sim-diag (main.tex:1022-1028), a "well-known fact about commuting
 * Hermitian matrices" the paper cites when reasoning about a gapped pivot's
 * eigenbasis (the whole rounding rests on a gapped pivot diagonalizing every
 * operator it commutes with; CLAUDE.md "Transitivity is a qubit-only miracle").
 *
 * GROUND TRUTH (paper/src/main.tex:1022-1028, VERBATIM):
 *   "\begin{fact}[Simultaneous Diagonalization]\label{fact:sim-diag}
 *    Let A,B \in Herm(C^2) be exactly commuting Hermitian matrices. Then, A and B
 *    can be simultaneously diagonalized in the following sense: there exists a
 *    spectral decomposition via common eigenspace projectors Pi and (I-Pi) such
 *    that
 *        A = a_1 Pi + a_2 (I-Pi)   and   B = b_1 Pi + b_2 (I-Pi),
 *    where a_1,a_2 \in R and b_1,b_2 \in R are the eigenvalues of A and B,
 *    respectfully."
 *
 * REALIZATION (the finite procedure). The fact's hypothesis is EXACT commutation
 * [A,B] = 0; we fail loud if ||[A,B]|| exceeds a documented finite-precision
 * tolerance (Rule 4 — the fact is FALSE for non-commuting A,B). Then we pick a
 * GAPPED pivot whose eigenprojector is unique (paper/FINDINGS.md §C1):
 *   - if Delta(A) > gaptol: Pi = the lambda_min eigenspace projector of A. Since
 *     [A,B] = 0 and A has a NONDEGENERATE spectrum, every B commuting with A is
 *     diagonal in A's eigenbasis (fact:sim-diag's content) — so the SAME Pi
 *     spectrally splits B too. (rac_2x2_herm_eig_d's Pi.)
 *   - elif Delta(B) > gaptol: A is degenerate (A = a*I), so ANY orthonormal basis
 *     diagonalizes A; use B's lambda_min projector, which splits B and trivially A.
 *   - else BOTH A,B are degenerate (each proportional to I): any basis works; take
 *     Pi = |0><0| = diag(1,0).
 * Eigenvalues are then read off the (Pi, I-Pi) split as a_1 = Tr[Pi A] = <pi|A|pi>
 * (EXACT because Pi is the rank-1 projector |pi><pi| with Tr[Pi] = <pi|pi> = 1, so
 * the Rayleigh-quotient denominator is identically 1 and never formed) and
 * a_2 = Tr[(I-Pi) A] on the complement (and likewise b_1, b_2). For the chosen
 * pivot itself this reproduces its own lambda_min, lambda_max; for the OTHER
 * matrix it reads its eigenvalue on each common eigenspace.
 *
 * EIGENVALUE-ORDERING CAVEAT (load-bearing for callers/tests). Pi is the
 * lambda_min projector of WHICHEVER matrix was gapped, so the returned {Pi, I-Pi}
 * may be the swap of a caller's expected {Pi0, I-Pi0}. The decomposition
 *   A = a1 Pi + a2 (I-Pi),   B = b1 Pi + b2 (I-Pi)
 * is correct as a SET / via the reconstructions; do not assume Pi equals any
 * particular caller projector. (a1,b1) are paired on Pi's range, (a2,b2) on the
 * complement — the pairing is what fact:sim-diag asserts.
 *
 * STORAGE CONVENTION (rac.h). A 2x2 operator is a length-4 ROW-MAJOR
 * `double _Complex` buffer [A00,A01,A10,A11], A[i*2+j] = entry (i,j).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/arb certified balls. The cross-check is
 *    double vs arb@prec=53 (tests/test_simdiag.c).
 *
 * REUSE (CLAUDE.md Law 2): the gap Delta and the lambda_min projector come from
 * the FROZEN rac_2x2_gap_d/_arb and rac_2x2_herm_eig_d/_arb; the commutator-norm
 * precondition from rac_2x2_commutator_norm_d (double) and acb arithmetic (arb).
 * No bespoke eigendecomposition.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG): assert A,B Hermitian
 * (via the eig primitive) AND ||[A,B]|| <= RAC_SIMDIAG_COMM_TOL. The fact's whole
 * premise is exact commutation; a non-commuting pair has NO common eigenbasis, so
 * we abort rather than return a meaningless Pi.
 */
#ifndef RAC_SIMDIAG_H
#define RAC_SIMDIAG_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Commutation tolerance for the fact:sim-diag hypothesis [A,B] = 0. A genuine
 * commuting pair built in double precision carries ||[A,B]|| ~ a few * eps_mach
 * * (||A|| ||B||); 1e-9 absolute is ~7 orders above that floor for O(1) inputs
 * yet far below any meaningful non-commutation. Scaled inside by max(1, ||A||
 * ||B||) so it tracks input magnitude. */
#define RAC_SIMDIAG_COMM_TOL 1e-9

/* Gap threshold below which a matrix counts as degenerate (proportional to I)
 * for pivot selection. Above it, rac_2x2_herm_eig_d's projector is trustworthy
 * (the operating envelope Delta >> sqrt(DBL_EPSILON) ~ 1.5e-8; FINDINGS §C7).
 * 1e-7 sits a safe ~7x above that floor. */
#define RAC_SIMDIAG_GAP_TOL 1e-7

/* ---- double path (suffix _d) --------------------------------------------- */

/* Simultaneously diagonalize exactly-commuting 2x2 Hermitians A, B (row-major).
 * On return Pi[4] is a rank-1 (or, in the both-degenerate case, the canonical
 * diag(1,0)) common eigenspace projector and
 *     A = (*a1) Pi + (*a2) (I-Pi),   B = (*b1) Pi + (*b2) (I-Pi)   (main.tex:1025).
 * a1,a2 are A's eigenvalues and b1,b2 are B's, PAIRED on Pi's range vs its
 * complement. Asserts A,B Hermitian and ||[A,B]|| <= RAC_SIMDIAG_COMM_TOL
 * (fail-loud on a non-commuting pair). Any of a1,a2,b1,b2 may be NULL. */
void rac_simdiag_d(const double _Complex A[4], const double _Complex B[4],
                   double _Complex Pi[4], double *a1, double *a2, double *b1,
                   double *b2);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* Certified mirror of rac_simdiag_d. Pi is an initialized 2x2 acb_mat_t; a1,a2,
 * b1,b2 are initialized arb_t (each may be NULL). Asserts A,B (numerically)
 * Hermitian and that ||[A,B]|| does not provably exceed RAC_SIMDIAG_COMM_TOL. */
void rac_simdiag_arb(const acb_mat_t A, const acb_mat_t B, acb_mat_t Pi,
                     arb_t a1, arb_t a2, arb_t b1, arb_t b2, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_SIMDIAG_H */
