/* rac_gibbs.h — thm:gibbs-reduction (main.tex:1935, UNLABELED; synthetic handle
 * per paper/shards/shard-F-applications.md) + prop:continuity (main.tex:1925,
 * Capel 2025, EXTERNAL). The second APPLICATION of the locality-preserving
 * rounding (rac_round.h, thm:transforming-hamiltonian): a reduction of quantum
 * Gibbs sampling for an eps-almost-commuting 2-local qubit Hamiltonian H to Gibbs
 * sampling for a NEARBY EXACTLY COMMUTING 2-local qubit Hamiltonian Hhat. Sibling
 * of rac_aclh.h (NP-containment): same composition pattern (run THE HEADLINE, then
 * an external bound consumes the 216 m eps^{1/6} rounding error). DEPTH: MODERATE.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *
 *  - The Gibbs state (eq:Gibbs-state, main.tex:1909-1911, VERBATIM):
 *      "rho_beta(H) = e^{-beta H} / Tr[e^{-beta H}]"
 *    and the (H,beta,delta)-Gibbs sampling task (main.tex:1913-1916): output rho
 *    with || rho - rho_beta(H) ||_1 <= delta (||.||_1 the TRACE norm).
 *
 *  - prop:continuity (main.tex:1925-1931, Capel 2025, EXTERNAL, VERBATIM):
 *      "Let H, Hhat be Hermitian operators acting on a finite-dimensional complex
 *       vector space. Then, for any inverse temperature beta > 0,
 *         || rho_beta(H) - rho_beta(Hhat) ||_1 <= e^{2 beta || H - Hhat || } - 1.
 *       In particular, if || H - Hhat || <= ln(1+delta)/2beta, then it holds that
 *         || rho_beta(H) - rho_beta(Hhat) ||_1 <= delta."
 *
 *  - thm:gibbs-reduction (main.tex:1935-1941, UNLABELED, VERBATIM hypothesis +
 *    conclusion):
 *      "Let H = sum_{i=1}^m h_i be an eps-almost-commuting 2-local qubit
 *       Hamiltonian with || [h_i,h_j] || <= eps, for all i,j. Then, for any inverse
 *       temperature beta > 0 and precision delta > 0 such that
 *         216 m eps^{1/6} <= ln(1 + delta/2)/2beta              (eq:paramrters @1938)
 *       there exists a reduction from the task of (H,beta,delta)-Gibbs sampling to
 *       the task of (Hhat,beta,delta/2)-Gibbs sampling for a 2-local commuting qubit
 *       Hamiltonian Hhat. Moreover, if the Gibbs sampler for Hhat runs in time T,
 *       then the resulting Gibbs sampler for H runs in time T + O(m)."
 *    PROOF (main.tex:1943-1951): round H -> Hhat (|| H - Hhat || <= 216 m eps^{1/6});
 *    a (Hhat,beta,delta/2)-sampler output rho has, by the triangle inequality,
 *      || rho - rho_beta(H) ||_1
 *        <= || rho - rho_beta(Hhat) ||_1 + || rho_beta(Hhat) - rho_beta(H) ||_1
 *        <= delta/2 + (e^{2 beta || H - Hhat || } - 1)            (Capel)
 *        <= delta/2 + delta/2 = delta.                            (eq:paramrters)
 *
 * EXTERNAL BOUNDARY (CLAUDE.md "external ingredients"; FINDINGS §F1). prop:continuity
 * is EXTERNAL: cited from Capel 2025 [Prop 15], we RELY on it, we do NOT reprove it.
 * What this module IMPLEMENTS is the NUMERIC content we CAN certify:
 *   (a) the Gibbs-state builder rho_beta(H_full) and the trace norm, exact dense
 *       matrix-exponential linear algebra (NO new bound — straight LAPACK);
 *   (b) a numeric SANITY-CHECK of the EXTERNAL Capel inequality
 *         || rho_beta(H) - rho_beta(Hhat) ||_1 <= e^{2 beta || H - Hhat || } - 1
 *       on concrete (H,Hhat,beta) -- we VERIFY it holds, we do NOT claim to prove
 *       Capel (a single numeric witness can never prove an operator inequality);
 *   (c) the reduction ACCOUNTING: under eq:paramrters the two halves
 *       delta/2 (inner sampler) + (e^{2 beta ||H-Hhat||} - 1) <= delta/2 (Capel)
 *       sum to <= delta -- pure scalar bookkeeping over the certified rounding
 *       error || H - Hhat || <= 216 m eps^{1/6} (THE HEADLINE).
 * The Gibbs SAMPLER for Hhat is a BLACK BOX (not implemented): the reduction's
 * content is the error budget, not the sampler.
 *
 * THE GIBBS BUILDER (the numeric core; Law 2 — diagonalise, do NOT hand-roll expm).
 * For a 2^n x 2^n Hermitian H_full = U diag(lambda) U^dag (LAPACKE_zheev('V')),
 *   e^{-beta H} = U diag(e^{-beta lambda}) U^dag,
 *   rho_beta(H) = e^{-beta H} / Tr[e^{-beta H}],  Tr = sum_k e^{-beta lambda_k}.
 * rho_beta is PSD (eigenvalues e^{-beta lambda_k}/Z > 0) with trace 1 (a valid
 * density matrix; asserted). The OVERFLOW guard subtracts lambda_min before
 * exponentiating: e^{-beta(lambda_k - lambda_min)} in [0,1], Z' = sum, identical
 * rho (the lambda_min shift cancels in the ratio) -- so large beta * ||H|| does not
 * overflow (FINDINGS §F4 / shard-F numerical note).
 *
 * THE TRACE NORM (||.||_1, the metric of the Gibbs task). For a HERMITIAN A,
 *   || A ||_1 = sum_k |mu_k(A)|   (mu_k the real eigenvalues),
 * via LAPACKE_zheev('N'). The Gibbs DIFFERENCE rho_beta(H) - rho_beta(Hhat) is
 * Hermitian (a difference of Hermitian density matrices), so this exact formula
 * applies -- NOT ||.||_2 (that mutation is the one this module's test traps).
 *
 * STORAGE (rac.h, row-major; qubit 0 = HIGH-order tensor factor). The input is a
 * rac_hamiltonian_t (rac_round.h): n qubits, m 2-local 4x4 Hermitian terms on
 * ORDERED pairs (s,r). The full 2^n x 2^n Hermitian H_full is assembled by the
 * FROZEN rac_aclh_assemble_full_d (tensor-lift each term with I on absent qubits).
 * n is small (n <= RAC_ACLH_MAX_QUBITS = 4 => 2^n <= 16): the dense Gibbs state is
 * the test/certification engine, NOT the asymptotically-linear reduction itself
 * (the reduction's O(m) claim is about EMITTING Hhat, which rac_round does).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): the dense Gibbs state via LAPACKE_zheev('V') and the
 *    trace norm via LAPACKE_zheev('N'); runs the reduction and the Capel sanity.
 *    The fast prec=53 anchor.
 *  - arb path (suffix _arb): a CERTIFIED check of the reduction's SCALAR accounting
 *    -- e^{2 beta * (216 m eps^{1/6}) } - 1 <= delta/2 under eq:paramrters -- with
 *    rigorous arb arithmetic on the 216 m eps^{1/6} bound and the exp/log. The
 *    DENSE eigendecomposition (the Gibbs state itself) is DOUBLE-ONLY (LAPACK), and
 *    the arb path certifies the BOUND that governs it (the trace-norm distance is
 *    bounded by the certified scalar e^{2 beta ||H-Hhat||} - 1, not recomputed in
 *    arb): the operator-norm Capel inequality is the EXTERNAL fact, so the certified
 *    object is the scalar budget, consistent with the external boundary.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, no -DNDEBUG): asserts 0 < eps <= 1 (theorem range;
 * see below), beta > 0 (prop:continuity / thm:gibbs-reduction require beta > 0),
 * delta > 0 (the precision is positive), 1 <= n <= RAC_ACLH_MAX_QUBITS, that
 * rho_beta is a valid density matrix (trace 1, PSD), and -- when eq:paramrters holds
 * -- the certified total Gibbs error <= delta. Returns VALUES the test pins (Rule 5).
 *
 * THE eps=0 BOUNDARY (main.tex:1882/§F2 range note; the theorem hypothesis is
 * eps > 0 via thm:transforming-hamiltonian, but the reduction is trivially valid at
 * eps=0). rac_gibbs_reduction_d special-cases eps == 0.0: Hhat = H (identity round,
 * || H - Hhat || = 0), so rho_beta(Hhat) == rho_beta(H) (trace-norm 0) and the
 * condition holds for ALL beta, delta -- the inner delta/2-sampler already gives a
 * delta-sampler for H. Avoids routing eps=0 into rac_round (which asserts eps > 0).
 */
#ifndef RAC_GIBBS_H
#define RAC_GIBBS_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/arb.h>

#include "rac/rac_aclh.h"
#include "rac/rac_round.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The Gibbs reduction verdict + the certification scalars the test pins (Rule 5).
 * Returned by rac_gibbs_reduction_d so every load-bearing quantity is inspectable,
 * not just a boolean. */
typedef struct {
    int    param_ok;       /* eq:paramrters: 216 m eps^{1/6} <= ln(1+delta/2)/2beta. */
    double rounding_err;   /* || H - Hhat || (assembled), <= round_bound. */
    double round_bound;    /* 216 m eps^{1/6} (the HEADLINE op-norm bound). */
    double capel_rhs;      /* e^{2 beta || H - Hhat || } - 1 (the Capel RHS). */
    double gibbs_dist;     /* || rho_beta(H) - rho_beta(Hhat) ||_1 (measured). */
    double total_err;      /* delta/2 + capel_rhs (the composed budget). */
    double delta;          /* the outer target precision. */
} rac_gibbs_t;

/* ---- double path (suffix _d) --------------------------------------------- */

/* THE GIBBS STATE rho_beta(H_full) = e^{-beta H_full} / Tr[e^{-beta H_full}]
 * (eq:Gibbs-state, main.tex:1909) for a dim x dim HERMITIAN H_full (row-major,
 * length dim^2). Diagonalises via LAPACKE_zheev('V'), exponentiates the (shifted)
 * eigenvalues, and reassembles U diag(.) U^dag normalised by the trace. Writes the
 * dim x dim row-major density matrix into `rho` (caller-allocated, length dim^2).
 * Asserts dim >= 1, beta > 0, H_full Hermitian, and that the output is a valid
 * density matrix (Hermitian, trace 1 to ~1e-12, PSD). The lambda_min shift guards
 * overflow at large beta*||H|| (cancels in the ratio). */
void rac_gibbs_state_d(double _Complex *rho, const double _Complex *H_full,
                       int dim, double beta);

/* TRACE NORM of a dim x dim HERMITIAN A (row-major): || A ||_1 = sum_k |mu_k(A)|,
 * the real eigenvalues via LAPACKE_zheev('N'). This is the metric of the Gibbs
 * task (main.tex:1915). Asserts dim >= 1 and A Hermitian. Used on the Hermitian
 * difference rho_beta(H) - rho_beta(Hhat). */
double rac_gibbs_trace_norm_d(const double _Complex *A, int dim);

/* CAPEL CONTINUITY SANITY-CHECK (prop:continuity, EXTERNAL -- VERIFY, do not prove).
 * For two 2-local Hamiltonians H, Hhat on the SAME n qubits and inverse temperature
 * beta > 0: assemble both full 2^n Hermitians (rac_aclh_assemble_full_d), build both
 * Gibbs states (rac_gibbs_state_d), and compute
 *   dist = || rho_beta(H) - rho_beta(Hhat) ||_1   (the Hermitian-difference trace norm),
 *   rhs  = e^{2 beta || H - Hhat || } - 1.
 * ASSERTS the EXTERNAL Capel inequality dist <= rhs (+ a tiny eigenvalue-noise
 * slack) and returns the NONNEGATIVE certified margin rhs - dist >= 0 (the slack by
 * which Capel holds on this witness). Asserts beta > 0, matching n, 1 <= n <=
 * RAC_ACLH_MAX_QUBITS. At H == Hhat: rhs = e^0 - 1 = 0 and dist = 0 (margin 0). */
double rac_gibbs_continuity_check_d(const rac_hamiltonian_t *H,
                                    const rac_hamiltonian_t *Hhat, double beta);

/* THE GIBBS REDUCTION (thm:gibbs-reduction, main.tex:1935). For the
 * eps-almost-commuting 2-local qubit Hamiltonian H, inverse temperature beta > 0,
 * and outer precision delta > 0:
 *   1. round H -> Hhat (THE HEADLINE, rac_round_hamiltonian_d): exactly commuting,
 *      || H - Hhat || <= 216 m eps^{1/6};
 *   2. assemble both full Hermitians, measure rounding_err = || H - Hhat || and
 *      gibbs_dist = || rho_beta(H) - rho_beta(Hhat) ||_1 (via rho_beta builders),
 *      and SANITY-CHECK Capel: gibbs_dist <= e^{2 beta rounding_err} - 1 (asserted);
 *   3. EVALUATE eq:paramrters: param_ok = (216 m eps^{1/6} <= ln(1+delta/2)/2beta);
 *      compute the composed budget total_err = delta/2 + (e^{2 beta rounding_err}-1).
 *      When param_ok, ASSERT capel_rhs <= delta/2 + slack and total_err <= delta +
 *      slack (the delta/2 + delta/2 = delta accounting): a (Hhat,beta,delta/2)-sampler
 *      composes to a (H,beta,delta)-sampler.
 * Fills *out (param_ok + rounding_err + round_bound + capel_rhs + gibbs_dist +
 * total_err + delta). Allocates an internal rounded instance freed before return
 * (the caller owns nothing). Returns out->param_ok. Asserts 0 < eps <= 1 OR eps == 0
 * (identity boundary), beta > 0, delta > 0, 1 <= n <= RAC_ACLH_MAX_QUBITS, the Capel
 * sanity, and (when param_ok) the budget accounting. At eps == 0: Hhat = H,
 * rounding_err = 0, gibbs_dist = 0, capel_rhs = 0, param_ok = 1 for all beta,delta. */
int rac_gibbs_reduction_d(rac_gibbs_t *out, const rac_hamiltonian_t *H, double eps,
                          double beta, double delta);

/* ---- arb path (suffix _arb; certified scalar accounting at precision `prec`) -- */

/* CERTIFIED reduction-budget check (the SCALAR accounting of thm:gibbs-reduction;
 * the dense Gibbs eigendecomposition is double-only, this certifies the BOUND that
 * governs it). Given m, eps, beta, delta with eq:paramrters assumed to hold, fills:
 *   `capel`  = certified enclosure of e^{2 beta * (216 m eps^{1/6}) } - 1
 *              (the Capel RHS at the WORST-CASE rounding error 216 m eps^{1/6}),
 *   `half`   = delta/2.
 * RIGOROUSLY asserts sup(capel) <= half + 1e-12 (so the Capel half of the budget is
 * certified <= delta/2, hence total <= delta). capel, half must be initialized
 * arb_t. eps=0 is special-cased (bound 0 => capel 0 <= delta/2). Asserts beta > 0,
 * delta > 0, 0 <= eps <= 1. */
void rac_gibbs_budget_arb(arb_t capel, arb_t half, int m, double eps,
                          double beta, double delta, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_GIBBS_H */
