/* rac_comham.h — lem:com-ham-fast (main.tex:1959, "essentially folklore"). The
 * THIRD APPLICATION of the locality-preserving rounding (rac_round.h,
 * thm:transforming-hamiltonian): fast time-evolution of an O(1)-local COMMUTING
 * Hamiltonian H = sum_i h_i. The whole lemma rests on ONE exact algebraic fact —
 * BECAUSE the terms commute, the matrix exponential FACTORS into a product of
 * term exponentials:
 *      e^{iHt} = e^{i sum_i h_i t} = prod_i e^{i h_i t}.
 * Each local e^{i h_i t} is then synthesized to precision via Solovay-Kitaev. The
 * factorization is the CERTIFIABLE NUMERIC ORACLE this file realizes; the gate
 * synthesis is EXTERNAL. DEPTH: MODERATE (clean exact oracle; SK is external).
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096), lem:com-ham-fast
 * (main.tex:1959-1973), VERBATIM hypothesis + conclusion:
 *   "Suppose H = sum_{i=1}^m h_i is an O(1)-local commuting Hamiltonian on n
 *    qubits, with m = Omega(n), and delta > 0. Then there exists a unitary quantum
 *    circuit on n qubits of gate complexity O(m poly(log(m/delta), log t)) that
 *    implements a unitary U such that ||U - e^{iHt}||_inf <= delta. Moreover, this
 *    circuit can be computed from a classical description of H and t in classical
 *    time scaling as O(m poly(log 1/(m delta), log t))."
 * PROOF (main.tex:1966-1973, VERBATIM core):
 *   "Using the commutativity of the terms of H, we may write the exponential of H
 *    as a product of exponentials of individual terms as follows:
 *        e^{iHt} = e^{i sum_{i=1}^m h_i t} = prod_{i=1}^m e^{i h_i t}.
 *    So to simulate the time evolution, it suffices to simulate e^{i h_i t} for
 *    each term h_i. To do this, since h_i acts locally on a constant number of
 *    qubits, we can explicitly compute e^{ih_i t}, up to some appropriate finite
 *    precision, and then apply the Solovay-Kitaev theorem, in the algorithmic form
 *    of [dawson2006solovay], to simulate it [by] a sequence of ... elementary
 *    gates. ... In order to implement e^{iHt} up to error delta, we need to
 *    implement each e^{i h_i t} up to error delta/m. ... if each term h_i is
 *    k-local, it suffices to compute each entry of the matrix e^{i h_i t} up to
 *    error delta/100mk^2 ... and then apply the Solovay-Kitaev theorem to simulate
 *    the resulting unitary up to error delta/100m."
 *
 * THE LOAD-BEARING EXACT FACT (Law 3, the spec the test asserts). Two operators
 * with [A,B]=0 satisfy e^{A+B} = e^A e^B (a standard identity, valid PRECISELY
 * because they commute — the BCH series truncates: all higher commutators vanish).
 * Applied term-by-term to a set of pairwise-commuting Hermitian terms,
 *      e^{iHt} = prod_i e^{i (lift h_i) t}   EXACTLY (residual = 0 up to ~1e-12).
 * This factorization is the entire numeric content of the lemma; it is a CLEAN
 * EXACT ORACLE that DISTINGUISHES commuting from non-commuting Hamiltonians: for a
 * NON-commuting H the product formula FAILS (residual >> 0). The non-vacuity of
 * the oracle is exactly this distinguishing power.
 *
 * EXTERNAL BOUNDARY (CLAUDE.md "external ingredients"; FINDINGS §F1). The
 * Solovay-Kitaev / Dawson-Nielsen gate-synthesis [dawson2006solovay] is EXTERNAL:
 * cited for the GATE COUNT O(m poly(log(m/delta), log t)) and the per-term
 * O(log^c(1/eps)) gate cost, we RELY on it, we do NOT reprove it. What this module
 * IMPLEMENTS is the NUMERIC content we CAN certify: the EXACT factorization
 * e^{iHt} = prod_i e^{i h_i t} for commuting H, the residual measurement, and the
 * commuting-vs-non-commuting discrimination. The per-term matrix exponentials are
 * computed EXACTLY (diagonalise + exponentiate eigenvalues; Law 2 — NO hand-rolled
 * Pade/Taylor): the e^{i h_i t} of the proof "computed up to finite precision" is
 * here computed to machine precision, and SK's finite-gate realization of it is the
 * external piece, left as a DOCUMENTED gate-count (rac_comham_sk_gate_count).
 *
 * THE TWO UNITARIES (the numeric cores; Law 2 — diagonalise, do NOT hand-roll expm).
 *   FULL:    H_full = U diag(lambda) U^dag (LAPACKE_zheev('V')) =>
 *            e^{i H_full t} = U diag(e^{i lambda t}) U^dag.
 *   PRODUCT: for each term, lift h_i to the full 2^n space (tensor I on absent
 *            qubits, rac_aclh_assemble_full_d on a 1-term Hamiltonian), exponentiate
 *            the LIFTED term by the SAME diagonalise route, and MULTIPLY the factors
 *            in index order: P = e^{i (lift h_{m-1}) t} ... e^{i (lift h_0) t}.
 *   RESIDUAL: ||e^{iHt} - P||, the GENERAL (non-Hermitian) singular-value op-norm
 *            ||D|| = sqrt(lambda_max(D^dag D)) (D^dag D Hermitian PSD =>
 *            rac_opnxn_opnorm_herm_d; main.tex:970-973). For commuting H this is ~0;
 *            for non-commuting H it is bounded BELOW (the oracle bites).
 * ORDER INDEPENDENCE: when the terms commute the product is order-independent (any
 * permutation gives the SAME P up to ~1e-12); the API multiplies in stored order.
 *
 * STORAGE (rac.h, row-major; qubit 0 = HIGH-order tensor factor). The input is a
 * rac_hamiltonian_t (rac_round.h): n qubits, m 2-local 4x4 Hermitian terms on
 * ORDERED pairs (s,r). The full 2^n x 2^n Hermitian H_full and each lifted term are
 * assembled by the FROZEN rac_aclh_assemble_full_d. n is small (n <=
 * RAC_ACLH_MAX_QUBITS = 4 => 2^n <= 16): the dense unitaries are the
 * test/certification engine, NOT the asymptotically-linear circuit (the lemma's
 * O(m) claim is about EMITTING the circuit, which composes per-term SK syntheses).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): the dense full + product unitaries via LAPACKE_zheev,
 *    the residual via the frozen op-norm. The fast prec=53 anchor.
 *  - arb path (suffix _arb): a CERTIFIED enclosure of the factorization residual
 *    ||e^{iHt} - prod_i e^{i h_i t}|| via FLINT acb_mat_exp (rigorous certified
 *    matrix exponential — Law 2, NOT hand-rolled) on i*t*H_full and on each
 *    i*t*(lift h_i), the rigorous product, the difference, and the general
 *    singular-value op-norm sqrt(lambda_max(D^dag D)) (rac_opnxn_opnorm_herm_arb;
 *    arb_sqrtpos, no zero-straddling sqrt — FINDINGS §C8). For commuting H the
 *    certified residual ball contains 0 with a tight radius; the double-vs-arb
 *    cross-check pins the double residual inside it.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, no -DNDEBUG): asserts 1 <= n <= RAC_ACLH_MAX_QUBITS,
 * m >= 1, each term Hermitian + support 0 <= s < r < n, that the FULL and each
 * PRODUCT factor are unitary (U U^dag = I to ~1e-12), and — when the caller asserts
 * the COMMUTING contract via rac_comham_factorize_d's require_commuting flag — that
 * the factorization residual is ~0 (the exact oracle). Returns VALUES the test pins
 * (Rule 5), never a bare boolean.
 */
#ifndef RAC_COMHAM_H
#define RAC_COMHAM_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/arb.h>

#include "rac/rac_aclh.h"
#include "rac/rac_round.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The factorization verdict + certification scalars the test pins (Rule 5).
 * Returned by rac_comham_factorize_d so every load-bearing quantity is inspectable. */
typedef struct {
    double residual;       /* ||e^{iHt} - prod_i e^{i h_i t}|| (the exact oracle). */
    double max_pair_comm;  /* max_{i,j} ||[h_i,h_j]|| of the INPUT (commuting <=> ~0). */
    int    commuting;      /* 1 iff max_pair_comm <= comm_tol (the input commutes). */
    double t;              /* the evolution time used. */
} rac_comham_t;

/* ---- double path (suffix _d) --------------------------------------------- */

/* THE FULL UNITARY  e^{i H_full t}  for a dim x dim HERMITIAN H_full (row-major,
 * length dim^2), via LAPACKE_zheev('V'): H_full = U diag(lambda) U^dag =>
 * e^{i H_full t} = U diag(e^{i lambda t}) U^dag. Writes the dim x dim row-major
 * unitary into `U` (caller-allocated, length dim^2). Asserts dim >= 1, H_full
 * Hermitian, and U U^dag = I to ~1e-12 (a genuine unitary; Rule 4). */
void rac_comham_unitary_d(double _Complex *U, const double _Complex *H_full,
                          int dim, double t);

/* THE PRODUCT UNITARY  prod_i e^{i (lift h_i) t}  for the 2-local Hamiltonian H,
 * lifting each term to the full 2^n space (rac_aclh_assemble_full_d on a 1-term
 * Hamiltonian), exponentiating the lifted term via rac_comham_unitary_d, and
 * multiplying the factors in STORED ORDER:
 *      P = e^{i (lift h_{m-1}) t} ... e^{i (lift h_1) t} e^{i (lift h_0) t}.
 * Writes the 2^n x 2^n row-major unitary into `P` (caller-allocated, length
 * (2^n)^2). Asserts 1 <= n <= RAC_ACLH_MAX_QUBITS, m >= 1, each term Hermitian +
 * support, and P unitary to ~1e-12. When the terms commute, P is order-independent
 * (the test checks a permuted product agrees). */
void rac_comham_term_product_d(double _Complex *P, const rac_hamiltonian_t *H,
                               double t);

/* GENERAL op-norm of a dim x dim (NOT necessarily Hermitian) matrix D:
 *   ||D|| = sqrt(lambda_max(D^dag D))   (the largest singular value; main.tex:970).
 * D^dag D is Hermitian PSD, so lambda_max via the frozen rac_opnxn_opnorm_herm_d.
 * Asserts dim >= 1. Used on the factorization residual e^{iHt} - prod e^{ih_i t}. */
double rac_comham_opnorm_general_d(const double _Complex *D, int dim);

/* THE FACTORIZATION ORACLE (lem:com-ham-fast, main.tex:1968). For the 2-local
 * qubit Hamiltonian H and time t:
 *   1. assemble H_full, build the FULL unitary e^{i H_full t} (rac_comham_unitary_d);
 *   2. build the PRODUCT unitary prod_i e^{i (lift h_i) t} (rac_comham_term_product_d);
 *   3. measure residual = ||e^{iHt} - prod_i e^{i h_i t}|| (rac_comham_opnorm_general_d
 *      on the difference) and max_pair_comm = max_{i,j} ||[h_i,h_j]|| (the input
 *      commutator via rac_round_max_pair_comm_d), set commuting = (max_pair_comm <=
 *      comm_tol).
 * Fills *out (residual, max_pair_comm, commuting, t) and writes the PRODUCT unitary
 * into `prod_out` (caller-allocated, length (2^n)^2; the simulated time-evolution).
 * When `require_commuting` is nonzero, ASSERTS the input commutes (max_pair_comm <=
 * comm_tol) AND the factorization is EXACT (residual <= res_tol): the e^{iHt} =
 * prod e^{ih_i t} oracle. When `require_commuting` is zero, runs on ANY H (used to
 * demonstrate non-vacuity: a non-commuting H yields residual >> 0). Returns
 * out->residual. Asserts 1 <= n <= RAC_ACLH_MAX_QUBITS, m >= 1, each term Hermitian.
 *   comm_tol / res_tol are the commuting / exact-factorization thresholds (e.g.
 *   1e-10 / 1e-9): kept as parameters so the test can probe the boundary. */
double rac_comham_factorize_d(rac_comham_t *out, double _Complex *prod_out,
                              const rac_hamiltonian_t *H, double t,
                              int require_commuting,
                              double comm_tol, double res_tol);

/* EXTERNAL (Solovay-Kitaev, [dawson2006solovay]) gate-count SANITY estimate. For m
 * k-local terms and target precision delta, the per-term unitary is synthesized to
 * error delta/(100 m) [main.tex:1972], each needing O(log^c (1/(delta/100m))) gates
 * (Dawson-Nielsen c ~ 3.97). The TOTAL gate count is m times that. This is a
 * DOCUMENTED ESTIMATE of the EXTERNAL SK bound (we do NOT prove SK): it returns the
 * scaling O(m poly(log(m/delta), log t)) as a concrete number for the test to pin
 * the MONOTONICITY/shape (grows in m, grows as delta shrinks), NOT to certify SK.
 * Asserts m >= 1, 0 < delta < 1, t >= 0. */
double rac_comham_sk_gate_count(int m, double delta, double t);

/* ---- arb path (suffix _arb; certified residual ball at precision `prec`) -- */

/* CERTIFIED factorization residual  ||e^{iHt} - prod_i e^{i h_i t}||  as a verified
 * arb ball `res`. Uses FLINT acb_mat_exp (rigorous certified matrix exponential —
 * Law 2) on i*t*H_full and on each i*t*(lift h_i), the rigorous product (multiplied
 * in stored order), the difference D, and the general singular-value op-norm
 * sqrt(lambda_max(D^dag D)) via rac_opnxn_opnorm_herm_arb (arb_sqrtpos; FINDINGS
 * §C8). For commuting H the returned ball contains 0 with a tight radius. `res` must
 * be an initialized arb_t. Asserts 1 <= n <= RAC_ACLH_MAX_QUBITS, m >= 1. */
void rac_comham_residual_arb(arb_t res, const rac_hamiltonian_t *H, double t,
                             slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_COMHAM_H */
