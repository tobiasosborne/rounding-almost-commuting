/* rac_simdiag.c — double-path SIMULTANEOUS DIAGONALIZATION of two exactly-
 * commuting 2x2 Hermitians (Layer "rac-iu1.1"). Realizes fact:sim-diag
 * (main.tex:1022-1028). The arb (certified) path lives in rac_simdiag_arb.c so
 * each file stays under the ~200 LOC limit (CLAUDE.md Rule 10).
 *
 * FACT (main.tex:1023-1027, VERBATIM):
 *   "Let A,B \in Herm(C^2) be exactly commuting Hermitian matrices. Then A and B
 *    can be simultaneously diagonalized: there exist common eigenspace projectors
 *    Pi and (I-Pi) such that A = a_1 Pi + a_2 (I-Pi) and B = b_1 Pi + b_2 (I-Pi),
 *    where a_1,a_2,b_1,b_2 \in R are the eigenvalues of A and B."
 *
 * ALGORITHM (the finite procedure; pivot selection by spectral gap).
 *   0. Fail loud unless ||[A,B]|| <= RAC_SIMDIAG_COMM_TOL (the fact's hypothesis;
 *      a non-commuting pair has NO common eigenbasis — Rule 4).
 *   1. Pick the LARGER-GAP pivot (unique eigenprojector, FINDINGS §C1):
 *        Delta := max(Delta(A), Delta(B)).
 *        Delta(A) >= Delta(B) and Delta(A) > gaptol -> Pi = lambda_min proj of A;
 *        else Delta(B) > gaptol                     -> Pi = lambda_min proj of B;
 *        else (A,B both propto I)                   -> Pi = diag(1,0) (any basis).
 *      Because [A,B] = 0 and the gapped pivot has a NONDEGENERATE spectrum, its
 *      lambda_min projector is the COMMON eigenprojector: the other matrix, being
 *      block-diagonal in the pivot's unique eigenbasis, is also diagonalized by it.
 *      WHY the LARGER gap (not the first one above threshold): the projector
 *      conditioning is ~DBL_EPSILON/Delta(pivot) (FINDINGS §C7), so picking the
 *      better-gapped of the two valid pivots minimizes the reconstruction error.
 *      Both pivots are mathematically valid (either diagonalizes the commuting
 *      pair); the choice is purely numerical and strengthens the algorithm.
 *   2. Read eigenvalues as Rayleigh quotients against the rank-1 Pi (Tr[Pi]=1):
 *        a_1 = Tr[Pi A],  a_2 = Tr[(I-Pi) A],  b_1 = Tr[Pi B],  b_2 = Tr[(I-Pi) B].
 *      Since Pi (and I-Pi) project onto A's and B's eigenspaces, these traces are
 *      exactly the eigenvalues of A and B PAIRED on Pi's range vs complement. (For
 *      the gapped pivot itself this reproduces its own lambda_min, lambda_max.)
 *
 * REUSE (CLAUDE.md Law 2): Delta from rac_2x2_gap_d, the lambda_min projector from
 * rac_2x2_herm_eig_d, ||[A,B]|| from rac_2x2_commutator_norm_d — all FROZEN
 * Layer-0 primitives. No bespoke eigendecomposition.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): the eig/gap/commutator primitives assert A,B
 * Hermitian; this file additionally asserts the commutation precondition.
 */
#include "rac/rac_simdiag.h"

#include <assert.h>
#include <complex.h>
#include <math.h>

#include "rac/rac_qubit2x2.h"

/* Tr[P M] for row-major 2x2 P, M: sum_{i,k} P_{ik} M_{ki}
 *  = P00 M00 + P01 M10 + P10 M01 + P11 M11. With P, M Hermitian this is real; we
 * return its real part (the small imaginary residue is rounding). */
static double trace_prod(const double _Complex P[4], const double _Complex M[4])
{
    double _Complex tr = P[0] * M[0] + P[1] * M[2] + P[2] * M[1] + P[3] * M[3];
    return creal(tr);
}

void rac_simdiag_d(const double _Complex A[4], const double _Complex B[4],
                   double _Complex Pi[4], double *a1, double *a2, double *b1,
                   double *b2)
{
    /* Step 0: the fact requires EXACT commutation. Scale the tolerance by the
     * input magnitude so it tracks ||A|| ||B|| (rac_2x2_opnorm_herm_d asserts A,B
     * Hermitian as a side effect, the fail-loud Hermiticity check). */
    double nA = rac_2x2_opnorm_herm_d(A);
    double nB = rac_2x2_opnorm_herm_d(B);
    double scale = nA * nB;
    double ctol = RAC_SIMDIAG_COMM_TOL * (scale > 1.0 ? scale : 1.0);
    assert(rac_2x2_commutator_norm_d(A, B) <= ctol &&
           "rac_simdiag: ||[A,B]|| > tol (fact:sim-diag needs [A,B] = 0)");

    /* Step 1: choose the LARGER-GAP pivot's lambda_min projector as the common Pi.
     * Conditioning is ~DBL_EPSILON/Delta(pivot) (FINDINGS §C7); the larger gap is
     * the best-conditioned valid pivot. Both diagonalize the commuting pair. */
    double gA = rac_2x2_gap_d(A);
    double gB = rac_2x2_gap_d(B);
    if (gA >= gB && gA > RAC_SIMDIAG_GAP_TOL) {
        rac_2x2_herm_eig_d(A, NULL, NULL, Pi);       /* A is the better pivot */
    } else if (gB > RAC_SIMDIAG_GAP_TOL) {
        rac_2x2_herm_eig_d(B, NULL, NULL, Pi);       /* B is the better pivot */
    } else {
        Pi[0] = 1.0; Pi[1] = 0.0; Pi[2] = 0.0; Pi[3] = 0.0;  /* both propto I */
    }

    /* I - Pi (row-major; subtract 1 on the diagonal only). */
    double _Complex iPi[4] = {1.0 - Pi[0], -Pi[1], -Pi[2], 1.0 - Pi[3]};

    /* Step 2: eigenvalues as Rayleigh quotients against the rank-1 Pi. */
    if (a1) *a1 = trace_prod(Pi, A);
    if (a2) *a2 = trace_prod(iPi, A);
    if (b1) *b1 = trace_prod(Pi, B);
    if (b2) *b2 = trace_prod(iPi, B);
}
