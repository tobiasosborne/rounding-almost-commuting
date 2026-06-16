/* rac_partition_internal.h — the shared lambda_min-shifted Boltzmann/logsumexp
 * primitives used by BOTH the partition path (rac_partition.c) and the Gibbs state
 * builder (rac_gibbs.c). Factored here (CLAUDE.md Rule 2: reuse before reinvention)
 * so the overflow-safe shift exists in ONE place. NOT a public header (lives in
 * src/, not include/); the public surfaces are rac_partition.h / rac_gibbs.h.
 *
 * GROUND TRUTH (eq:Gibbs-state, main.tex:1909-1911): rho_beta(H) = e^{-beta H} /
 * Tr[e^{-beta H}], with the normalizer Z = Tr[e^{-beta H}] = sum_k e^{-beta lambda_k}
 * over the spectrum of a Hermitian H. The lambda_min shift (FINDINGS §F4) keeps the
 * Boltzmann weights in (0,1] and ln Z finite at large beta*||H|| -- the shift
 * cancels, so the Z / ln Z / rho are the SAME, just overflow-safe.
 */
#ifndef RAC_PARTITION_INTERNAL_H
#define RAC_PARTITION_INTERNAL_H

/* Shifted Boltzmann weights p[k] = exp(-beta (w[k] - lmin)), lmin = min_k w[k],
 * for an ASCENDING-sorted spectrum w[0..dim-1] (so lmin = w[0]). Fills p[k] in
 * (0, 1] (no overflow) and returns lmin. Used by rac_gibbs_state_d for the density
 * matrix rho = U diag(p/Z) U^dag (the shift cancels in p_k/Z) and available to the
 * partition path. Asserts dim >= 1, beta > 0. */
double rac_part_boltzmann_shifted(double *p, const double *w, int dim, double beta);

/* The lambda_min-shifted log-partition
 *   ln Z = -beta lmin + ln( sum_k exp(-beta (w[k] - lmin)) ),   lmin = min_k w[k],
 * for an ASCENDING-sorted spectrum w[0..dim-1] (lmin = w[0]). FINITE even where the
 * naive Z = sum exp(-beta w_k) overflows. Returns ln Z. Asserts dim >= 1, beta > 0.
 * Z = exp(ln Z) (may overflow for huge Z); the free energy f = -(1/beta) ln Z is the
 * overflow-safe consumer. */
double rac_part_logsumexp(const double *w, int dim, double beta);

#endif /* RAC_PARTITION_INTERNAL_H */
