/* rac_partition.c — double-path partition function Z(beta) = Tr[e^{-beta H}] and
 * free energy f = -(1/beta) ln Z of an assembled 2-local qubit Hamiltonian
 * (rac_partition.h). Realizes the bead rac-gf8.5 deliverable of the condensed-
 * matter comparison study (rac-gf8). NO new paper bound -- it is dense linear
 * algebra (Law 2: diagonalise via LAPACKE_zheev, NEVER hand-roll expm) sharing the
 * SAME lambda_min-shifted logsumexp the Gibbs builder uses (rac_partition_internal.h,
 * factored out of rac_gibbs.c).
 *
 * GROUND TRUTH (main.tex:1907-1911, eq:Gibbs-state, VERBATIM):
 *   "rho_beta(H) = e^{-beta H} / Tr[e^{-beta H}]"
 * whose normalizer Z(beta) = Tr[e^{-beta H}] = sum_k e^{-beta lambda_k} (real,
 * positive). Free energy f = -(1/beta) ln Z (statistical mechanics; Pfeuty 1970 /
 * Sachdev TFIM baseline of the study).
 *
 * REALIZATION.
 *   rac_partition_Z_d:  assemble H_full = sum lift(h_{s,r}) (rac_aclh_assemble_full_d),
 *     ascending spectrum {lambda_k} via LAPACKE_zheev('N'), then
 *       Z = exp( ln Z ),   ln Z = rac_part_logsumexp(w, dim, beta)
 *         = -beta lambda_min + ln( sum_k e^{-beta(lambda_k - lambda_min)} ).
 *     The shift CANCELS so Z is exact; Z may legitimately be +inf for huge beta*||H||
 *     (Z is genuinely astronomically large) -- the overflow-safe consumer is f.
 *   rac_free_energy_d:  f = -(1/beta) * rac_part_logsumexp(w, dim, beta). FINITE even
 *     where the naive Z = sum e^{-beta lambda_k} overflows (the whole point of the
 *     shift): ln(naive Z) = +inf, but the shifted ln Z is finite.
 *
 * WHY Z IS CLASSICAL FOR THE ROUNDED MODEL. Hhat commutes exactly
 * (eq:exact-commutation, main.tex:1614), so the m terms simultaneously diagonalize:
 * the assembled spectrum IS the set of joint-eigenstate energies E(config), and
 * Z_round = sum_config e^{-beta E(config)} -- a classical partition function (the
 * study's transfer-matrix comparison point; the O(n) classical evaluation that does
 * NOT build the 2^n matrix is bead rac-gf8.6). Here n is small (dense path).
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): asserts beta > 0 (a partition function needs
 * beta > 0), 1 <= n <= RAC_ACLH_MAX_QUBITS (the dense assembly cap), and inherits
 * the Hermiticity / support asserts of rac_aclh_assemble_full_d. Z asserted > 0.
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_partition.h"
#include "rac/rac_aclh.h"
#include "rac_partition_internal.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

#include <lapacke.h>

/* Assemble the full Hermitian and return its ascending spectrum w[0..dim-1] (dim =
 * 2^n) via LAPACKE_zheev('N'). Caller provides w of length >= 2^n. */
static int partition_spectrum(double *w, const rac_hamiltonian_t *H)
{
    int n = H->n;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS &&
           "rac_partition: n out of [1, RAC_ACLH_MAX_QUBITS]");
    int dim = 1 << n;
    double _Complex *full = malloc((size_t)dim * dim * sizeof(*full));
    assert(full != NULL && "rac_partition: allocation failed");
    rac_aclh_assemble_full_d(full, H);                 /* asserts Hermiticity etc. */
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', dim, full, dim, w);
    assert(info == 0 && "rac_partition: zheev('N') failed");
    free(full);
    return dim;
}

double rac_partition_Z_d(const rac_hamiltonian_t *H, double beta)
{
    assert(H != NULL && "rac_partition: null argument");
    assert(beta > 0.0 && "rac_partition: beta > 0 (partition function)");
    double w[1 << RAC_ACLH_MAX_QUBITS];
    int dim = partition_spectrum(w, H);
    double Z = exp(rac_part_logsumexp(w, dim, beta));
    assert(Z > 0.0 && "rac_partition: Z must be positive");
    return Z;
}

double rac_free_energy_d(const rac_hamiltonian_t *H, double beta)
{
    assert(H != NULL && "rac_partition: null argument");
    assert(beta > 0.0 && "rac_partition: beta > 0 (free energy)");
    double w[1 << RAC_ACLH_MAX_QUBITS];
    int dim = partition_spectrum(w, H);
    /* f = -(1/beta) ln Z from the shifted logsumexp -> finite even if Z overflows. */
    return -(1.0 / beta) * rac_part_logsumexp(w, dim, beta);
}

/* ---- shared lambda_min-shifted primitives (rac_partition_internal.h) ------- */

double rac_part_boltzmann_shifted(double *p, const double *w, int dim, double beta)
{
    assert(p != NULL && w != NULL && "rac_part: null argument");
    assert(dim >= 1 && "rac_part: dim >= 1");
    assert(beta > 0.0 && "rac_part: beta > 0");
    /* w is ascending (zheev), so lmin = w[0]; recompute the min defensively in case
     * an unsorted spectrum is ever passed (the shift is correct for any ordering). */
    double lmin = w[0];
    for (int k = 1; k < dim; k++) if (w[k] < lmin) lmin = w[k];
    for (int k = 0; k < dim; k++) p[k] = exp(-beta * (w[k] - lmin));
    return lmin;
}

double rac_part_logsumexp(const double *w, int dim, double beta)
{
    assert(w != NULL && "rac_part: null argument");
    assert(dim >= 1 && "rac_part: dim >= 1");
    assert(beta > 0.0 && "rac_part: beta > 0");
    double lmin = w[0];
    for (int k = 1; k < dim; k++) if (w[k] < lmin) lmin = w[k];
    double s = 0.0;                                    /* sum e^{-beta(w_k - lmin)} */
    for (int k = 0; k < dim; k++) s += exp(-beta * (w[k] - lmin));
    assert(s > 0.0 && "rac_part: shifted partition sum must be positive");
    /* ln Z = -beta lmin + ln(s); the shift cancels so this is the exact ln Z. */
    return -beta * lmin + log(s);
}
