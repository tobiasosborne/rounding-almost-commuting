/* rac_partition.h — the partition function Z(beta) = Tr[e^{-beta H}] and the
 * (Helmholtz) free energy f = -(1/beta) ln Z of an assembled 2-local qubit
 * Hamiltonian. A NUMERIC primitive of the condensed-matter comparison study
 * (bead rac-gf8, "rounding vs PT vs exact"): it supplies the thermodynamic
 * potential whose ERROR under the rounding (|f_round - f_exact|) is the headline
 * quantitative deliverable. NOT a new paper bound -- straight dense linear algebra
 * (Law 2: diagonalise, NEVER hand-roll a matrix exponential), reusing the SAME
 * lambda_min-shifted logsumexp the Gibbs builder already uses (rac_gibbs.c).
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *  - The Gibbs state (eq:Gibbs-state, main.tex:1909-1911, VERBATIM):
 *      "rho_beta(H) = e^{-beta H} / Tr[e^{-beta H}]"
 *    whose normalizer is the partition function Z(beta) = Tr[e^{-beta H}]. For a
 *    HERMITIAN H = U diag(lambda) U^dag, Tr[e^{-beta H}] = sum_k e^{-beta lambda_k}
 *    (a real, positive scalar). The free energy is the standard thermodynamic
 *    potential f = -(1/beta) ln Z (statistical mechanics; cf. Sachdev,
 *    "Quantum Phase Transitions", and the Pfeuty 1970 TFIM baseline used by the
 *    study's exact comparison).
 *  - WHY Z IS EXACT (CLASSICAL) FOR THE ROUNDED MODEL. The rounding output Hhat
 *    commutes exactly ([hat_h_I, hat_h_J] = 0, eq:exact-commutation, main.tex:1614),
 *    so all m terms simultaneously diagonalize and Z_round = sum over the 2^n JOINT
 *    eigenstates of e^{-beta E(config)} -- a CLASSICAL partition function (a
 *    transfer-matrix product in O(n) for a chain). Here we evaluate the DENSE
 *    spectrum (n small); the classical structure is the study's analytic comparison
 *    point (cf. the reduction to classical Gibbs of hwang2025, main.tex:1953).
 *
 * THE NUMERIC CORE (the lambda_min-shifted logsumexp; FINDINGS §F4 / the Gibbs
 * overflow note). Computing Z = sum_k e^{-beta lambda_k} naively OVERFLOWS at large
 * beta*||H|| (e^{-beta lambda_min} blows up when lambda_min < 0). Shift by
 * lambda_min = min_k lambda_k:
 *   Z   = e^{-beta lambda_min} * sum_k e^{-beta (lambda_k - lambda_min)},  each
 *         summand e^{-beta(lambda_k - lambda_min)} in (0, 1] (no overflow), and
 *   ln Z = -beta lambda_min + ln( sum_k e^{-beta(lambda_k - lambda_min)} ).
 * The shift CANCELS, so this is the SAME Z / ln Z, just overflow-safe. This is
 * exactly the move rac_gibbs_state_d already makes for the Boltzmann weights; the
 * shared internal rac_part_logsumexp (src/rac_partition_internal.h) factors it out
 * so the Gibbs path and this partition path use ONE implementation.
 *
 * STORAGE (rac.h, row-major; qubit 0 = HIGH-order tensor factor). The input is a
 * rac_hamiltonian_t (rac_round.h): n qubits, m 2-local 4x4 Hermitian terms on
 * ORDERED pairs (s,r). The full 2^n x 2^n Hermitian is assembled by the FROZEN
 * rac_aclh_assemble_full_d (tensor-lift each term with I on absent qubits), then
 * diagonalised via LAPACKE_zheev('N'). n is small (n <= RAC_ACLH_MAX_QUBITS = 4 =>
 * 2^n <= 16): the dense path is the comparison/certification engine. (The O(n)
 * transfer-matrix evaluation for the commuting rounded model -- which does NOT need
 * the 2^n dense matrix and scales past n=4 -- is bead rac-gf8.6.)
 *
 * THE CLASSICAL (LINEAR-ALGEBRA-LIGHT) PATH (bead rac-gf8.6, M6). For an EXACTLY
 * COMMUTING Hhat the m terms simultaneously diagonalize (eq:exact-commutation),
 * so Z is a CLASSICAL partition function over the 2^n JOINT eigenstates:
 *   Z_round(beta) = sum_c e^{-beta E(c)},   E(c) = sum_I lambda_I(c).
 * rac_partition_commuting_d realizes this with ONE eigendecomposition: form a
 * GENERIC real combination C = sum_I r_I lift(hat_h_I) (distinct random r_I), get
 * its joint eigenbasis V via zheev('V'), read off each term's diagonal energy
 *   lambda_I(c) = real (V^dag lift(hat_h_I) V)_cc      (off-diagonals ~0: V is the
 *                                                       SHARED eigenbasis),
 * sum to E(c), and apply the SAME lambda_min-shifted logsumexp. This is the
 * structure the rounding buys (a classical 2-local spin model; cf. main.tex:1953,
 * reduction to classical Gibbs of hwang2025), and the dense rac_partition_Z_d is
 * its independent cross-check (they agree to ~1e-15; verified scope prediction).
 *
 * RETURN VALUES (the quantities the test pins, Rule 5):
 *   rac_partition_Z_d         returns Z(beta) = Tr[e^{-beta H}] > 0 (overflow-safe).
 *   rac_free_energy_d         returns f(beta) = -(1/beta) ln Z (overflow-safe).
 *   rac_partition_commuting_d returns Z(beta) of an EXACTLY-COMMUTING Hhat via the
 *                              joint eigenbasis; equals rac_partition_Z_d to ~1e-12.
 *                              ASSERTS max ||[hat_h_I,hat_h_J]|| < 1e-10 FIRST.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, no -DNDEBUG): asserts beta > 0 (a partition function
 * is defined for beta > 0; statistical mechanics), 1 <= n <= RAC_ACLH_MAX_QUBITS
 * (the dense assembly cap), and inherits the Hermiticity / support asserts of
 * rac_aclh_assemble_full_d. Z is asserted positive (a sum of positive exponentials).
 *
 * DOUBLE PATH ONLY (suffix _d). The certified-arb companion for the SCALAR budget
 * lives with the Gibbs reduction (rac_gibbs_budget_arb); the partition function
 * itself is a dense eigendecomposition (LAPACK), the fast prec=53 anchor of the
 * study's comparison plots. No new bound to certify here -- the inequality content
 * (Capel envelope vs Peierls) is the Gibbs reduction's, already certified there.
 */
#ifndef RAC_PARTITION_H
#define RAC_PARTITION_H

#include "rac/rac_round.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* THE PARTITION FUNCTION Z(beta) = Tr[e^{-beta H}] = sum_k e^{-beta lambda_k} of
 * the 2-local qubit Hamiltonian H at inverse temperature beta > 0. Assembles the
 * full 2^n x 2^n Hermitian (rac_aclh_assemble_full_d), extracts the ascending
 * spectrum (LAPACKE_zheev('N')), and evaluates the lambda_min-shifted sum
 *   Z = e^{-beta lambda_min} * sum_k e^{-beta(lambda_k - lambda_min)}
 * (overflow-safe; the shift cancels). Returns Z > 0. Asserts beta > 0,
 * 1 <= n <= RAC_ACLH_MAX_QUBITS, H Hermitian (via the assembler). */
double rac_partition_Z_d(const rac_hamiltonian_t *H, double beta);

/* THE FREE ENERGY f(beta) = -(1/beta) ln Z(beta) of H at inverse temperature
 * beta > 0. Computed directly from the lambda_min-shifted logsumexp
 *   ln Z = -beta lambda_min + ln( sum_k e^{-beta(lambda_k - lambda_min)} )
 * so f stays FINITE even where the naive Z would overflow (large beta*||H||).
 * Returns f. Asserts beta > 0, 1 <= n <= RAC_ACLH_MAX_QUBITS, H Hermitian. */
double rac_free_energy_d(const rac_hamiltonian_t *H, double beta);

/* THE CLASSICAL EXACT-Z for an EXACTLY-COMMUTING 2-local qubit Hamiltonian Hhat
 * (the rounding output, [hat_h_I, hat_h_J] = 0). Computes Z(beta) = Tr[e^{-beta Hhat}]
 * via the JOINT eigenbasis: a generic real combo C = sum_I r_I lift(hat_h_I) is
 * diagonalised ONCE (zheev('V')) into V, each term's per-config energy
 * lambda_I(c) = real(V^dag lift(hat_h_I) V)_cc is read off, E(c) = sum_I lambda_I(c),
 * and Z = sum_c e^{-beta E(c)} via the lambda_min-shifted sum (overflow-safe).
 *
 * Returns Z(beta) > 0 (the SAME value as rac_partition_Z_d for a commuting Hhat,
 * agreeing to ~1e-12; the dense path is its independent cross-check). FAIL-LOUD
 * (Rule 4): ASSERTS first that max over overlapping pairs of ||[hat_h_I,hat_h_J]||
 * < 1e-10 (the commutation precondition; via rac_round_max_pair_comm_d), then
 * beta > 0 and 1 <= n <= RAC_ACLH_MAX_QUBITS (the dense assembly cap), and inherits
 * the Hermiticity / support asserts of rac_aclh_assemble_full_d. */
double rac_partition_commuting_d(const rac_hamiltonian_t *Hhat, double beta);

/* THE O(n) CHAIN TRANSFER-MATRIX Z for an EXACTLY-COMMUTING 1D OPEN-CHAIN
 * Hamiltonian Hhat = sum_{i} hat_h_{i,i+1} (edges exactly (i, i+1), i = 0..n-2,
 * each support 2-local; bead rac-gf8.7, M7). For a commuting chain the matrix
 * exponential FACTORISES into a product of per-term exponentials (the identity
 * lem:com-ham-fast uses, main.tex:1967-1968: "e^{iHt} = prod_i e^{i h_i t}"), so
 *   Z(beta) = Tr[ e^{-beta hat_h_{01}} e^{-beta hat_h_{12}} ... e^{-beta hat_h_{n-2,n-1}} ].
 * Each factor M_e = e^{-beta hat_h_e} is a 4x4 operator on the ADJACENT pair (e,e+1),
 * so this trace is a 1D MATRIX-PRODUCT-OPERATOR contraction with the shared qubit as
 * a bond index (dimension 2): a 2x2 environment is contracted along the chain and the
 * trace is then closed -- an O(n) sweep that NEVER builds the 2^n dense matrix, so it
 * scales far past n = 4. This holds for ANY exactly-commuting chain, NOT only
 * computational-basis-diagonal ones (the rounded TFIM bonds -ZZ - cX_s commute across
 * the chain yet are not product-diagonal). The classical transfer-matrix payoff of the
 * rounding for 1D systems (cf. main.tex:1953, reduction to classical Gibbs of
 * hwang2025; Pfeuty 1970, Sachdev "Quantum Phase Transitions").
 *
 * Returns Z(beta) > 0, EQUAL to rac_partition_commuting_d / rac_partition_Z_d to
 * ~1e-10 on a rounded chain for small n (the independent cross-checks; verified
 * scope "Z_round(commuting) = classical sum = transfer-matrix O(n), exact to
 * 1e-12"). NOT capped at n <= 4 (the whole point is O(n) past the dense cap), but the
 * cross-check against the dense path runs only for n <= RAC_ACLH_MAX_QUBITS. Z may
 * legitimately overflow to +inf at large n (extensive ln Z), the same overflow the
 * dense path documents. Each M_e = U diag(e^{-beta(lam-lam_min)}) U^dag via zheev
 * (Law 2: diagonalise + exponentiate, never a hand-rolled expm), overflow-safe via the
 * per-bond lambda_min shift + a renormalised environment. FAIL-LOUD (Rule 4): ASSERTS
 * the input is a 1D chain (each term on (i,i+1), every consecutive bond present exactly
 * once), exact commutation of every ADJACENT bond pair (||[hat_h_e,hat_h_{e+1}]|| <
 * 1e-10 -- the sole overlapping pairs on a chain, an O(n) check; otherwise the
 * product-of-exponentials factorisation is INVALID and Z silently wrong), beta > 0,
 * n >= 1, and Z > 0. */
double rac_partition_transfer_d(const rac_hamiltonian_t *Hhat, double beta);

#ifdef __cplusplus
}
#endif

#endif /* RAC_PARTITION_H */
