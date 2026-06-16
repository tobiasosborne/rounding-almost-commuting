/* rac_partition_commuting.c — the CLASSICAL exact-Z routine for an EXACTLY
 * COMMUTING 2-local qubit Hamiltonian Hhat (rac_partition.h). bead rac-gf8.6
 * (M6 of the condensed-matter comparison study, epic rac-gf8). This is the
 * linear-algebra-LIGHT headline of Objective 3: it computes Z(beta) = Tr[e^{-beta Hhat}]
 * with ONE eigendecomposition (vs the m-term dense rac_partition_Z_d, which is its
 * independent cross-check), exploiting that the rounding OUTPUT commutes exactly.
 *
 * GROUND TRUTH (main.tex:1614, eq:exact-commutation): the rounded terms satisfy
 *   [hat_h_I, hat_h_J] = 0,
 * so all m terms SIMULTANEOUSLY DIAGONALIZE (fact:sim-diag, main.tex:1022) and Z
 * is a CLASSICAL partition function over the 2^n JOINT eigenstates |c>:
 *   Z(beta) = Tr e^{-beta Hhat} = sum_c e^{-beta E(c)},  E(c) = sum_I lambda_I(c),
 * where lambda_I(c) is the eigenvalue of the lifted term lift(hat_h_I) on |c>. This
 * is the reduction to classical Gibbs the rounding buys (cf. main.tex:1953,
 * hwang2025).
 *
 * REALIZATION (the generic-real-combo joint eigenbasis). Commuting Hermitians share
 * an eigenbasis, but a single term may be DEGENERATE (its eigenbasis non-unique). A
 * GENERIC real combination
 *   C = sum_I r_I lift(hat_h_I),   r_I distinct (deterministic, well-separated),
 * lifts the degeneracy: with probability 1 its eigenvalues are simple, so its
 * eigenvector matrix V (from zheev('V')) is THE joint eigenbasis (up to the harmless
 * phase/ordering freedom that does not affect diagonal energies). Then for each term
 *   lambda_I(c) = real (V^dag lift(hat_h_I) V)_cc      (off-diagonals ~0 since V
 *                                                       diagonalises every term),
 *   E(c)        = sum_I lambda_I(c),
 *   Z           = exp( logsumexp_c(-beta E(c)) )       (lambda_min-shifted, the SAME
 *                                                       overflow-safe primitive as
 *                                                       rac_partition_Z_d).
 * We DEFENSIVELY assert each V^dag lift V is diagonal to a tight tolerance (Rule 4:
 * a non-commuting input that slipped the precondition would leave large off-diagonals
 * -> loud failure, not a silently-wrong Z).
 *
 * LIFT REUSE (Law 2). Each lift(hat_h_I) is built by the FROZEN rac_aclh_assemble_full_d
 * on a single-term Hamiltonian (same row-major, qubit-0-HIGH tensor convention as the
 * dense path), so the M6 path and the M5 dense path lift IDENTICALLY -- the only
 * difference is M6 sums per-config energies through the joint basis, M5 sums the
 * assembled spectrum.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): ASSERTS the commutation precondition FIRST --
 *   max over overlapping pairs ||[hat_h_I, hat_h_J]|| < 1e-10
 * (via rac_round_max_pair_comm_d) -- then beta > 0, 1 <= n <= RAC_ACLH_MAX_QUBITS,
 * each V^dag lift V diagonal (joint-basis sanity), and Z > 0.
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_partition.h"
#include "rac/rac_aclh.h"
#include "rac/rac_round.h"
#include "rac_partition_internal.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

#include <lapacke.h>

/* off-diagonal tolerance for the "V diagonalises every term" sanity check. The
 * joint basis is exact up to LAPACK noise (~1e-12) and the residual commutator
 * (< 1e-10 by the precondition), so a loose-but-non-vacuous 1e-7 catches a genuine
 * non-diagonalisation (a real non-commuting input would leave O(1) off-diagonals). */
#define RAC_PCOMM_OFFDIAG_TOL 1e-7

/* Lift a single 2-local term (s,r,h) of `Hhat` into the full 2^n space via the
 * FROZEN assembler (single-term Hamiltonian => assemble == lift). */
static void lift_term(double _Complex *L, const rac_hamiltonian_t *Hhat, int e)
{
    rac_term_t one = Hhat->terms[e];
    rac_hamiltonian_t H1 = {Hhat->n, 1, &one};
    rac_aclh_assemble_full_d(L, &H1);   /* asserts Hermiticity, 0<=s<r<n, n cap */
}

double rac_partition_commuting_d(const rac_hamiltonian_t *Hhat, double beta)
{
    assert(Hhat != NULL && "rac_partition_commuting: null argument");
    assert(beta > 0.0 && "rac_partition_commuting: beta > 0 (partition function)");
    int n = Hhat->n, m = Hhat->m;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS &&
           "rac_partition_commuting: n out of [1, RAC_ACLH_MAX_QUBITS]");

    /* PRECONDITION FIRST (Rule 4): the input must commute exactly. The independent
     * 8x8-lift oracle rac_round_max_pair_comm_d is the SAME checker the rounding API
     * uses for eq:exact-commutation; a non-commuting input aborts here, loudly. */
    double comm = rac_round_max_pair_comm_d(Hhat);
    assert(comm < 1e-10 &&
           "rac_partition_commuting: input must commute exactly "
           "(max ||[hat_h_I,hat_h_J]|| < 1e-10)");

    int dim = 1 << n;
    double _Complex *C = calloc((size_t)dim * dim, sizeof(*C));   /* generic combo */
    double _Complex **lifts = malloc((size_t)m * sizeof(*lifts)); /* all lifts     */
    assert(C != NULL && lifts != NULL &&
           "rac_partition_commuting: allocation failed");

    /* C = sum_I r_I lift(hat_h_I) with DETERMINISTIC well-separated distinct r_I
     * (irrational-step coefficients avoid accidental level coincidences). */
    for (int e = 0; e < m; e++) {
        lifts[e] = malloc((size_t)dim * dim * sizeof(double _Complex));
        assert(lifts[e] != NULL && "rac_partition_commuting: allocation failed");
        lift_term(lifts[e], Hhat, e);
        double r = 1.0 + (double)e * 0.6180339887498949;   /* 1 + e*(golden frac) */
        for (int k = 0; k < dim * dim; k++) C[k] += r * lifts[e][k];
    }

    /* joint eigenbasis V (eigenvectors, row-major: V[i*dim+k] = V_{ik}). zheev('V')
     * clobbers C with the eigenvectors. (If m == 0, C == 0 -> V = I, E(c) = 0,
     * Z = dim; the loop below produces that correctly.) */
    double *wc = malloc((size_t)dim * sizeof(double));
    assert(wc != NULL && "rac_partition_commuting: allocation failed");
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'U', dim, C, dim, wc);
    assert(info == 0 && "rac_partition_commuting: zheev('V') failed");
    double _Complex *V = C;   /* C now holds the eigenvectors */

    /* per-config energy E(c) = sum_I real (V^dag lift_I V)_cc. We need only the
     * DIAGONAL of V^dag L V, but compute the full transform per term so the
     * off-diagonal sanity check (Rule 4) is genuine. */
    double *E = calloc((size_t)dim, sizeof(double));
    double _Complex *VL = malloc((size_t)dim * dim * sizeof(*VL));
    double _Complex *M2 = malloc((size_t)dim * dim * sizeof(*M2));
    assert(E != NULL && VL != NULL && M2 != NULL &&
           "rac_partition_commuting: allocation failed");
    double max_off = 0.0;
    for (int e = 0; e < m; e++) {
        const double _Complex *Le = lifts[e];
        /* VL = V^dag L  (V^dag_{ki} = conj(V_{ik}) = conj(V[i*dim+k])). */
        for (int k = 0; k < dim; k++)
            for (int j = 0; j < dim; j++) {
                double _Complex acc = 0;
                for (int i = 0; i < dim; i++)
                    acc += conj(V[i * dim + k]) * Le[i * dim + j];
                VL[k * dim + j] = acc;
            }
        /* M2 = VL V  (= V^dag L V). */
        for (int k = 0; k < dim; k++)
            for (int c = 0; c < dim; c++) {
                double _Complex acc = 0;
                for (int j = 0; j < dim; j++)
                    acc += VL[k * dim + j] * V[j * dim + c];
                M2[k * dim + c] = acc;
            }
        for (int c = 0; c < dim; c++) {
            E[c] += creal(M2[c * dim + c]);
            for (int k = 0; k < dim; k++)
                if (k != c) {
                    double off = cabs(M2[k * dim + c]);
                    if (off > max_off) max_off = off;
                }
        }
    }
    assert(max_off < RAC_PCOMM_OFFDIAG_TOL &&
           "rac_partition_commuting: V^dag lift V must be diagonal (joint basis)");

    /* Z = exp(logsumexp_c(-beta E(c))) -- the SAME lambda_min-shifted primitive as
     * the dense path (E plays the role of the spectrum). */
    double Z = exp(rac_part_logsumexp(E, dim, beta));
    assert(Z > 0.0 && "rac_partition_commuting: Z must be positive");

    for (int e = 0; e < m; e++) free(lifts[e]);
    free(lifts); free(C); free(wc); free(E); free(VL); free(M2);
    return Z;
}
