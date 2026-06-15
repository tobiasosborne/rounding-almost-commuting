/* rac_pauli.h — the Pauli basis, single-qubit Pauli-coefficient extraction, and
 * the 2-qubit LOCAL Pauli decomposition (Layer "rac-bsi.2" of
 * paper/DEPENDENCY_GRAPH.md). This is the bridge that the local-to-global
 * framework (Section 4) stands on.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *
 *  - The four Pauli matrices (main.tex:1078-1081), row-major 2x2:
 *      sigma^(0) = I = [[1,0],[0,1]]      sigma^(1) = X = [[0,1],[1,0]]
 *      sigma^(2) = Y = [[0,-i],[i,0]]     sigma^(3) = Z = [[1,0],[0,-1]]
 *    All Hermitian (main.tex:1082).
 *
 *  - fact:pauli-properties (main.tex:1084-1094): Tr[sigma^a sigma^b] = 2 delta_ab.
 *    Hence the single-qubit Pauli expansion is
 *      A = sum_{a=0}^3 c_a sigma^a,   c_a = (1/2) Tr[sigma^a A].
 *    !!! LOAD-BEARING: the printed expansion at main.tex:1092 OMITS the 1/2 and
 *    therefore reconstructs 2A, not A (paper/FINDINGS.md §B1). The CORRECT
 *    coefficient carries the 1/2: c_a = (1/2) Tr[sigma^a A]. The downstream proof
 *    of algebra-fact-pauli-decomposition (main.tex:1452-1454) derives
 *    Tr_r[(I (x) sigma^a) h] = 2 A_s^a and divides by 2, confirming the 1/2 is
 *    correct and the L1092 print is the slip. Every routine here carries the 1/2;
 *    tests/test_pauli.c FAILS (2x) if it is dropped.
 *
 *  - algebra-fact-pauli-decomposition (main.tex:1437-1467): a linear two-qubit
 *    operator h on qubits s (first factor) and r (second factor) decomposes as
 *      h_{s,r} = sum_{a=0}^3 A_s^(a) (x) sigma_r^(a),   (eqn:local-pauli-decomposition, L1440)
 *      A_s^(a) = (1/2) Tr_r[(I_s (x) sigma_r^(a)) h_{s,r}]   (eqn:A-S-Alpha, L1457-1459)
 *    where each A_s^(a) is a 2x2 matrix on qubit s and Tr_r is the partial trace
 *    over qubit r. A_s^(a) is Hermitian for all a IFF h_{s,r} is Hermitian (L1442).
 *
 * STORAGE CONVENTION (rac.h row-major; pinned here, load-bearing).
 *  - A single 2x2 operator is a length-4 row-major `double _Complex` buffer
 *      [A00, A01, A10, A11],  A[i*2 + j] = entry (i,j).
 *  - A 2-qubit operator is a length-16 row-major `double _Complex` buffer over
 *    the basis |i_s i_r> with
 *      row = 2*i_s + i_r,   col = 2*j_s + j_r,   h[row*4 + col] = <i_s i_r|h|j_s j_r>,
 *    so qubit s is the HIGH bit (first tensor factor) and qubit r is the LOW bit
 *    (second factor). This is the standard tensor-product index layout: for
 *    P (x) Q (each 2x2),  (P (x) Q)[(2 i_s + i_r)*4 + (2 j_s + j_r)] = P_{i_s j_s} Q_{i_r j_r}.
 *
 * INDEX ALGEBRA OF THE EXTRACTION (derived from eqn:A-S-Alpha, L1457).
 *   (A_s^(a))_{i_s j_s}
 *     = (1/2) sum_{k_r} <i_s k_r| (I_s (x) sigma^(a)) h |j_s k_r>
 *     = (1/2) sum_{k_r, l_r} (sigma^(a))_{k_r l_r} * <i_s l_r| h |j_s k_r>
 *     = (1/2) sum_{k_r, l_r} (sigma^(a))_{k_r l_r} * h[(2 i_s + l_r)*4 + (2 j_s + k_r)].
 *   (The (I_s (x) sigma^(a)) factor forces the s-index of h's bra to equal i_s and
 *    contracts sigma^(a) against the r-indices; Tr_r sets the outgoing r-index of
 *    h equal to the incoming one, k_r.) RECOMPOSITION inverts this exactly:
 *     h[(2 i_s + i_r)*4 + (2 j_s + j_r)] = sum_a (A_s^(a))_{i_s j_s} (sigma^(a))_{i_r j_r}.
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): C99 `double _Complex`, the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb/acb_mat, certified balls at precision prec.
 * The cross-check is double vs arb@prec=53 (tests/test_pauli.c).
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, compiled WITHOUT -DNDEBUG). The Pauli accessor
 * asserts 0 <= a <= 3. The decomposition/extraction are exact linear algebra with
 * no degeneracy branch, so they impose no spectral precondition; they do NOT
 * assert Hermiticity (the lemma is stated for general linear h, main.tex:1438).
 */
#ifndef RAC_PAULI_H
#define RAC_PAULI_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* out = sigma^(a), the a-th Pauli (main.tex:1078-1081), row-major 2x2:
 * a=0 -> I, a=1 -> X, a=2 -> Y, a=3 -> Z. Asserts 0 <= a <= 3. */
void rac_pauli_d(double _Complex out[4], int a);

/* The a-th single-qubit Pauli coefficient of a 2x2 operator A (row-major):
 *   c_a = (1/2) Tr[sigma^(a) A]   (fact:pauli-properties, main.tex:1086-1092,
 * WITH the 1/2 correction of paper/FINDINGS.md §B1). Asserts 0 <= a <= 3. */
double _Complex rac_pauli_coeff_d(const double _Complex A[4], int a);

/* A = sum_{a=0}^3 c[a] sigma^(a) (the inverse of rac_pauli_coeff_d over a=0..3).
 * Recovers A exactly when c[a] = rac_pauli_coeff_d(A, a). */
void rac_pauli_expand_d(double _Complex A[4], const double _Complex c[4]);

/* Local Pauli decomposition about qubit s (algebra-fact-pauli-decomposition,
 * main.tex:1437-1459). Given a 4x4 row-major two-qubit operator h (basis
 * |i_s i_r>, qubit s = high bit), fills As[a] (a=0..3) with the 2x2 component
 *   A_s^(a) = (1/2) Tr_r[(I_s (x) sigma_r^(a)) h]   (each row-major [.,.,.,.]).
 * Exact: rac_local_pauli_recompose_d(rac_local_pauli_decompose_d(h)) == h. */
void rac_local_pauli_decompose_d(double _Complex As[4][4],
                                 const double _Complex h[16]);

/* Recomposition h = sum_{a=0}^3 As[a] (x) sigma_r^(a) (eqn:local-pauli-decomposition,
 * main.tex:1440), 4x4 row-major in the |i_s i_r> basis. The inverse of
 * rac_local_pauli_decompose_d. As is read-only; it is not declared
 * `const ... [4][4]` because ISO C (pre-C2x) then rejects passing a plain
 * `double _Complex[4][4]` without a cast (the nested-array qualifier rule). */
void rac_local_pauli_recompose_d(double _Complex h[16],
                                 double _Complex As[4][4]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* out = sigma^(a) as an exact (zero-radius) 2x2 acb_mat_t. out must be an
 * initialized 2x2 acb_mat_t. Asserts 0 <= a <= 3. */
void rac_pauli_arb(acb_mat_t out, int a);

/* c = (1/2) Tr[sigma^(a) A] as a certified acb ball (FINDINGS §B1's 1/2).
 * A is a 2x2 acb_mat_t; c must be initialized. Asserts 0 <= a <= 3. */
void rac_pauli_coeff_arb(acb_t c, const acb_mat_t A, int a, slong prec);

/* A = sum_{a=0}^3 c[a] sigma^(a), A an initialized 2x2 acb_mat_t, c a length-4
 * array of acb_t. */
void rac_pauli_expand_arb(acb_mat_t A, const acb_t c[4], slong prec);

/* Local Pauli decomposition about s: As[a] (a=0..3) each an initialized 2x2
 * acb_mat_t, filled with A_s^(a) = (1/2) Tr_r[(I_s (x) sigma_r^(a)) h]. h is a
 * 4x4 acb_mat_t (|i_s i_r> basis, qubit s = high bit). */
void rac_local_pauli_decompose_arb(acb_mat_t As[4], const acb_mat_t h,
                                   slong prec);

/* Recomposition h = sum_a As[a] (x) sigma_r^(a), h an initialized 4x4 acb_mat_t,
 * As a length-4 array of 2x2 acb_mat_t (read-only; not `const`-qualified for the
 * same nested-array ISO C reason as rac_local_pauli_recompose_d). Inverse of the
 * decomposition. */
void rac_local_pauli_recompose_arb(acb_mat_t h, acb_mat_t As[4], slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_PAULI_H */
