/* rac_round.h — thm:transforming-hamiltonian (main.tex:1601-1800), THE HEADLINE
 * (Layer 3-5 of paper/DEPENDENCY_GRAPH.md). The deterministic, locality-
 * preserving, O(m) classical rounding of a 2-local qubit Hamiltonian whose terms
 * pairwise eps-almost commute to a NEARBY EXACTLY COMMUTING 2-local qubit
 * Hamiltonian. It assembles the four algorithm stages from the FROZEN primitives:
 *   STEP A snap 2-local terms (gap eta_2 = eps^{1/3})         rac_snap_2local
 *   STEP B snap 1-local terms (gap eta_1 = sqrt(eps+16 eta_2)) rac_snap
 *   STEP C pivot selection per qubit (R_i, kappa_i, zeta_i)    rac_gapped_pauli,
 *                                                              rac_pauli
 *   STEP D global pinch by all R_i (the multi-qubit lemma)     rac_double_cheese
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096),
 * thm:transforming-hamiltonian (main.tex:1601-1626), VERBATIM hypothesis +
 * conclusion:
 *   "Let H = sum_{I in I} h_I be a 2-local Hamiltonian on n qubits ... each term
 *    h_I ... acts as non-identity on at most two qubits (|I| <= 2), of unit norm
 *    ||h_I|| <= 1, and all terms pairwise eps-almost commute with 0 < eps <= 1
 *    such that ||[h_I, h_J]|| <= eps. ... it is possible to compute in classical
 *    deterministic time O(m) the description of a nearby exactly commuting
 *    Hamiltonian Hhat = sum_I hat_h_I such that Hhat is 2-local, Hhat is a qubit
 *    Hamiltonian, [hat_h_I, hat_h_J] = 0 (eq:exact-commutation), ||hat_h_I - h_I||
 *    <= 216 eps^{1/6} (eq:overall-rounding-term-error), and ||Hhat - H|| <=
 *    216 m eps^{1/6} (eq:rounding-error)."
 *
 * PARAMETER SCHEDULE (main.tex:1779-1784; FINDINGS §E1, the VERIFIED chase):
 *   eps_2 = eps;            eta_2 = eps^{1/3};
 *   eps_1 = eps + 16 eta_2; eta_1 = sqrt(eps_1) = sqrt(eps + 16 eps^{1/3}) <= 5 eps^{1/6}.
 * The pinch error is 8 max{eps_1/eta_1, 24 eps_2/eta_2^2} <= 192 eps^{1/6}
 * (main.tex:1777), and the total per-term error 192 eps^{1/6} + 4 eta_2 + 4 eta_1
 * <= 216 eps^{1/6} (main.tex:1794). TWO DISTINCT small parameters: eps (commutator)
 * and eta (gap); never identify them (CLAUDE.md callout).
 *
 * THE T_2/T_1/T_0 BOOKKEEPING (FINDINGS §B3, §E5; the .tex H_1 vs H^snp_1 slip).
 * Each term carries a LEVEL in {2,1,0} tracking how many snapping rounds it saw:
 *   level 2  (H^snp_2): unchanged, identical to input, rounding err 0;
 *   level 1  (H^snp_1): one snap (gap eta_2), 1-local g_i (x) I_j, err <= 4 eta_2;
 *   level 0  (H^snp_0): two snaps (eta_2 then eta_1), ~c I, err <= 4 eta_2 + 4 eta_1.
 * A 1-local / 0-local term is STILL stored 4x4 (def:k-LH, |I| <= 2): it acts as a
 * multiple of I on the absent factor.
 *
 * PIVOT SELECTION (STEP C, main.tex:1701-1773; FINDINGS §E2 kappa-vs-ratio):
 *   Case 1 (deg_i <= 1):      R_i = I,  kappa_i = 0,            zeta_i = 1.
 *   Case 2a (some 1-local on i): R_i = g_i, kappa_i = eps_1,    zeta_i = eta_1.
 *   Case 2b (all 2-local on i): R_i = a gapped Pauli component A_i^alpha
 *                              (Delta >= eta_2), kappa_i = 24 eps_2/eta_2,
 *                              zeta_i = eta_2; RATIO kappa_i/zeta_i = 24 eps_2/eta_2^2.
 * Property 3 (main.tex:1719): kappa_i/zeta_i <= max{eps_1/eta_1, 24 eps_2/eta_2^2}.
 *
 * THE PINCH (STEP D, main.tex:1774): Hhat = P(H^snp), the global pinch by all R_i.
 * lemma:double-extra-cheese gives ||hat_h - h^snp|| <= 4(kappa_s/zeta_s +
 * kappa_r/zeta_r); the lemma's parameter eta_i is bound to the theorem's zeta_i at
 * the call site (FINDINGS §E6). So we pass eta_i := zeta_i to rac_double_cheese_term_d
 * (which divides kappa_i by eta_i), reproducing the ratio kappa_i/zeta_i correctly.
 *
 * SIDE CONDITIONS (FINDINGS §E3, both met for eps <= 1 since eta_2 = eps^{1/3}):
 *   eta_2 <= 6 (main.tex:1755) and eps_2 <= eta_2 (main.tex:1772). We ASSERT
 *   0 < eps <= 1 (Rule 4): an eps > 1 caller breaks the schedule.
 *
 * STORAGE (rac.h, row-major; qubit s = HIGH bit). A term is a 4x4 row-major
 * `double _Complex` h[16] in the |i_s i_r> basis (rac_pauli.h layout) on an ORDERED
 * pair (s,r), 0 <= s < r < n. A pivot R_i is a 2x2 row-major buffer.
 *
 * THE §A3 PIVOT DIVERGENCE (FINDINGS §A3; verified). The worked triangle
 * (main.tex:748-910) uses HAND-CHOSEN "convenient" pivots (A_1 = X, etc.,
 * main.tex:876-879), which the mechanical Case-2b argmax does NOT reproduce: the
 * mechanical pivot of h_{1,2} about qubit 1 is (1/2)(X + (1/100) Z) (gap 1.0), a
 * valid gapped choice giving a DIFFERENT, equally-valid rounding that differs from
 * the published hat_h by ~0.01. So the full algorithm (mechanical pivots) is
 * certified against the WEAKER theorem guarantees (exact commutation + 216 eps^{1/6});
 * the EXACT published terms (main.tex:905-909) are reproduced only when the paper
 * pivots are injected (rac_double_cheese_apply_d directly, see tests/test_round.c).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): the fast prec=53 anchor, runs the full algorithm.
 *  - arb  path (suffix _arb): certifies the per-term 216 eps^{1/6} error ball and
 *    the exact-commutation residual ball for the rounded terms.
 */
#ifndef RAC_ROUND_H
#define RAC_ROUND_H

#include <complex.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* A single 2-local term on the ORDERED qubit pair (s,r), 0 <= s < r < n, as a
 * 4x4 row-major Hermitian h (|i_s i_r> basis, qubit s = HIGH bit; rac_pauli.h
 * layout). A formally 1-local/0-local term is still stored 4x4 (def:k-LH,
 * |I| <= 2). ||h|| <= 1 is asserted at round time. */
typedef struct {
    int s, r;                 /* qubit indices, 0 <= s < r < n. */
    double _Complex h[16];    /* 4x4 Hermitian term, ||h|| <= 1. */
} rac_term_t;

/* A 2-local qubit Hamiltonian H = sum_{(s,r) in E} h_{s,r}: n qubits, m terms,
 * at most one term per unordered pair. */
typedef struct {
    int n;                    /* number of qubits, n >= 1. */
    int m;                    /* number of terms = |E|. */
    rac_term_t *terms;        /* length-m. */
} rac_hamiltonian_t;

/* The rounded exactly-commuting output Hhat plus the Law-3 certification data.
 * Hhat preserves locality (same s,r per term). The caller frees via
 * rac_rounded_clear. */
typedef struct {
    rac_hamiltonian_t Hhat;   /* the rounded terms hat_h_{s,r}, same supports. */
    double *term_err;         /* length-m: realized ||hat_h_I - h_I||. */
    double bound;             /* 216 eps^{1/6}, the per-term/total spec. */
    double max_term_err;      /* max_I ||hat_h_I - h_I|| (<= bound, asserted). */
    double max_pair_comm;     /* max_{I,J} ||[hat_h_I, hat_h_J]|| (~0, asserted). */
} rac_rounded_t;

/* ---- double path (suffix _d) --------------------------------------------- */

/* THE ROUNDING API. Runs STEPS A,B,C,D of thm:transforming-hamiltonian on H with
 * pairwise-commutator bound eps (0 < eps <= 1, ASSERTED — §E3 side conditions).
 * Allocates out->Hhat.terms (length m) and out->term_err (length m); the caller
 * frees them via rac_rounded_clear. ASSERTS the paper inequalities at each stage
 * and the final per-term error
 *     ||hat_h_I - h_I|| <= 216 eps^{1/6}   (eq:overall-rounding-term-error)
 * and exact commutation
 *     ||[hat_h_I, hat_h_J]|| ~ 0           (eq:exact-commutation, tol ~1e-10).
 * Returns out->max_term_err. Asserts each input term Hermitian, ||h|| <= 1, and
 * 0 <= s < r < n. Does NOT verify the input pairwise-eps hypothesis (the caller's
 * contract; tests construct instances that provably satisfy it). */
double rac_round_hamiltonian_d(rac_rounded_t *out,
                               const rac_hamiltonian_t *H, double eps);

/* Free the buffers allocated by rac_round_hamiltonian_d. Safe on a zeroed out. */
void rac_rounded_clear(rac_rounded_t *out);

/* The maximum over all overlapping rounded pairs of ||[hat_h_I, hat_h_J]||
 * (eq:exact-commutation residual). Terms sharing no qubit commute trivially
 * (contribute 0); terms sharing one qubit are lifted to 8x8, terms on the same
 * pair to 4x4. The headline guarantees this is EXACTLY 0. Used by the API for
 * out->max_pair_comm and exposed for the cross-check. */
double rac_round_max_pair_comm_d(const rac_hamiltonian_t *Hhat);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* CERTIFIED per-term error: for term index `idx` of the ALREADY-ROUNDED output
 * `out` against the input `H`, fills `err` with the certified ball
 * ||hat_h_idx - h_idx|| and `bound` with 216 eps^{1/6}. Asserts err <= bound
 * (rigorous). err, bound must be initialized arb_t. */
void rac_round_term_err_arb(arb_t err, arb_t bound, const rac_rounded_t *out,
                            const rac_hamiltonian_t *H, int idx, double eps,
                            slong prec);

/* CERTIFIED exact-commutation residual: max over overlapping rounded pairs of
 * ||[hat_h_I, hat_h_J]|| as a verified arb ball `res` (the lemma's exact-zero
 * residual). res must be initialized. */
void rac_round_max_pair_comm_arb(arb_t res, const rac_hamiltonian_t *Hhat,
                                 slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_ROUND_H */
