/* rac_npc.h — corollary:NP-Containment (main.tex:1896), the headline complexity
 * consequence: the (gamma,eps)-2-ACLH promise problem is in NP once the rounded
 * relative gap stays inverse-polynomial. A LIGHT corollary (DEPTH: LIGHT): it
 * introduces NO new linear algebra and NO new numeric bound. It is a
 * COMPLEXITY-THRESHOLD COMPOSITION of two prior results:
 *   (i)  thm:aclh-to-clh-reduction (bead .3, rac_aclh.h, rac_aclh_to_clh_d):
 *        the linear-time map (gamma,eps)-2-ACLH -> (gamma')-2-CLH with
 *        gamma' = gamma - 432 eps^{1/6}, producing an EXACTLY COMMUTING Hhat; and
 *   (ii) thm:clh-in-np (main.tex:1186, Bravyi-Vyalyi) — EXTERNAL, cited NOT
 *        reproved: the gamma-2-CLH promise problem is in NP for any ADMISSIBLE
 *        gamma (footnote main.tex:1188: "Our definition of gamma-2-CLH requires
 *        gamma >= 1/poly(n)").
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096),
 * corollary:NP-Containment (main.tex:1896-1902), VERBATIM:
 *   "The (gamma, eps)-2-ACLH promise problem is in NP when
 *        gamma - 432 eps^{1/6} >= 1/poly(n)."
 *   PROOF (main.tex:1900-1902, VERBATIM): "This is a direct consequence of
 *   [thm:aclh-to-clh-reduction] and [thm:clh-in-np]."
 *
 * THE LOGIC, MADE EXPLICIT (Law 1; shard-F-applications.md L87-L120).
 *   gamma = (b-a)/m is the RELATIVE promise gap of the ACLH instance (H,a,b)
 *   (defn:k-LH, main.tex:1111: "the gap Gamma = b - a is the absolute promise gap
 *   and gamma = Gamma/m the relative promise gap"). Run the reduction (.3): it
 *   emits an EXACTLY COMMUTING Hhat (eq:exact-commutation) and the reduced gap
 *       gammap = gamma - 432 eps^{1/6}                       (main.tex:1882; §A6).
 *   The reduced (gammap)-2-CLH instance is fed to the EXTERNAL Bravyi-Vyalyi
 *   verifier (thm:clh-in-np), which places it in NP PROVIDED gammap is ADMISSIBLE,
 *   i.e. gammap >= 1/poly(n) (footnote main.tex:1188). That admissibility
 *   condition is EXACTLY the corollary's hypothesis
 *       gamma - 432 eps^{1/6} >= 1/poly(n).                  (main.tex:1898)
 *   A linear-time many-one reduction to an NP problem keeps the source problem in
 *   NP, so the ACLH instance is in NP. The NP WITNESS for the ACLH instance is
 *   the NP witness for the rounded CLH instance Hhat (the Bravyi-Vyalyi
 *   common-eigenspace certificate); its EXISTENCE rests on Hhat commuting exactly,
 *   which the headline (bead THE HEADLINE) already guarantees and which this module
 *   re-certifies on the assembled output (max pair commutator ~ 0).
 *
 * THE CONSTANT IS 432, NOT 216 (paper/FINDINGS.md §A6). BOTH thresholds move
 * inward by 216 m eps^{1/6} (a' = a + 216 m eps^{1/6}, b' = b - 216 m eps^{1/6}),
 * so the ABSOLUTE gap shrinks by 2*216 m eps^{1/6} and the RELATIVE gap by
 * 2*216 eps^{1/6} = 432 eps^{1/6}. We DELEGATE gammap to rac_aclh_to_clh_d (which
 * computes it as gamma - 432 eps^{1/6}); using 216 here would be the classic slip
 * that this whole module-chain refuses (bead .3 header, §A6). The borderline
 * decision gammap >= thr is what a 216-vs-432 mutation flips.
 *
 * EXTERNAL BOUNDARY (CLAUDE.md "external ingredients"; this is THE crux of this
 * leaf). thm:clh-in-np (Bravyi-Vyalyi, main.tex:1186) is EXTERNAL: we RELY on it,
 * we do NOT reprove it (no CLH NP-verifier is implemented). We implement ONLY the
 * numeric content WE CAN CERTIFY:
 *   (a) the reduction (.3) yields a VALID CLH instance: Hhat EXACTLY commutes
 *       (NP witness existence; certified here via the assembled-output pairwise
 *       commutator ~ 0, rac_round_max_pair_comm_d);
 *   (b) the threshold ARITHMETIC gammap = gamma - 432 eps^{1/6} (from .3);
 *   (c) the NP DECISION gammap >= thr (the admissibility / 1/poly(n) condition).
 * We do NOT claim to verify Bravyi-Vyalyi's verifier; we SANITY-CHECK only that
 * the reduced instance is a bona fide CLH instance (admissible gap + exact
 * commutation), which is the precondition their EXTERNAL theorem consumes.
 *
 * NO ARB PATH (task spec): this is a complexity-threshold COMPOSITION, not a new
 * numeric bound. The certified-ball work all lives upstream in rac_aclh_*_arb /
 * rac_round_*_arb (the shift bound and the per-term error). The gammap arithmetic
 * and the gammap >= thr comparison are exact double arithmetic; the
 * exact-commutation re-certification reuses the (already arb-backed) headline.
 *
 * THE 1/poly(n) THRESHOLD. defn:k-LH (main.tex:1110) fixes m = poly(n) and entries
 * to poly(n) bits; admissibility (main.tex:1188) is gammap >= 1/poly(n). "poly(n)"
 * is a family parameter, not a fixed function, so the CALLER supplies the concrete
 * threshold thr = 1/poly(n) for its instance family (e.g. 1/n^c). rac_npc_in_np_d
 * takes thr as an explicit argument (fail-loud asserts thr > 0); the convenience
 * helper rac_npc_poly_threshold(n, c) returns 1.0/pow(n, c) for the common n^{-c}
 * family (the KKR baseline gap form, main.tex:1181 "gamma = O(m^{-c})").
 *
 * STORAGE (rac.h, row-major; qubit 0 = HIGH-order tensor factor). Input is a
 * rac_hamiltonian_t (rac_round.h): n qubits (1 <= n <= RAC_ACLH_MAX_QUBITS for the
 * assembled re-certification), m 2-local terms. Inherited from rac_aclh.h.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4, no -DNDEBUG): asserts 0 <= eps <= 1 (theorem
 * range), a < b (defn:k-LH promise), thr > 0 (a 1/poly(n) threshold is positive),
 * and inherits every assert of rac_aclh_to_clh_d (the shift inequality, the
 * Hermiticity / unit-norm / pairwise-commutation guards of the composed headline).
 * The decision returned is a VALUE the test pins, never a "no crash" (Rule 5).
 */
#ifndef RAC_NPC_H
#define RAC_NPC_H

#include "rac/rac_aclh.h"
#include "rac/rac_round.h"

#ifdef __cplusplus
extern "C" {
#endif

/* The NP-containment verdict plus the certification data the decision rests on.
 * Returned by rac_npc_in_np_d so a test can pin every load-bearing scalar
 * (not just the boolean), per Rule 5. */
typedef struct {
    int    in_np;          /* the verdict: gammap >= thr (=> in NP via CLH-in-NP). */
    double gamma;          /* input relative gap (b-a)/m (defn:k-LH). */
    double gammap;         /* reduced gap gamma - 432 eps^{1/6} (from bead .3). */
    double thr;            /* the 1/poly(n) admissibility threshold tested against. */
    double margin;         /* gammap - thr (>= 0 iff in_np; the decision distance). */
    double max_pair_comm;  /* max ||[hat_h_I, hat_h_J]|| of the reduced Hhat (~0:
                            * the NP-witness existence certificate, exact comm.). */
} rac_npc_t;

/* ---- double path (suffix _d) --------------------------------------------- */

/* THE NP-CONTAINMENT DECISION (corollary:NP-Containment). For the (gamma,eps)-2-
 * ACLH instance (H,a,b) with pairwise-commutator bound eps and a 1/poly(n)
 * admissibility threshold thr:
 *   1. run the reduction (bead .3, rac_aclh_to_clh_d) to get the EXACTLY
 *      COMMUTING Hhat and gammap = (b-a)/m - 432 eps^{1/6};
 *   2. CERTIFY the reduced instance is a bona fide CLH instance: re-assemble
 *      Hhat's pairwise commutators (rac_round_max_pair_comm_d) and ASSERT ~ 0
 *      (NP-witness existence; the Bravyi-Vyalyi precondition);
 *   3. DECIDE gammap >= thr: TRUE => the reduced instance is admissible, so by the
 *      EXTERNAL thm:clh-in-np it is in NP, hence the ACLH instance is in NP.
 * Fills *out (verdict + gamma + gammap + thr + margin + max_pair_comm) and returns
 * out->in_np (1 = in NP, 0 = condition not met / corollary does not apply).
 * Allocates an internal rounded instance which is freed before return (the caller
 * owns nothing). Asserts 0 <= eps <= 1, a < b, thr > 0, 1 <= n <=
 * RAC_ACLH_MAX_QUBITS, and the reduced exact-commutation residual. At eps == 0 the
 * reduction is the identity (gammap == gamma; H already commutes), so the verdict
 * reduces to gamma >= thr (the ACLH instance is already a CLH instance). */
int rac_npc_in_np_d(rac_npc_t *out, const rac_hamiltonian_t *H, double eps,
                    double a, double b, double thr);

/* Convenience 1/poly(n) threshold for the n^{-c} family: returns 1.0/pow(n, c)
 * (the KKR relative-gap form gamma = O(m^{-c}), main.tex:1181, the baseline against
 * which the NP collapse is stated). Asserts n >= 1 and c > 0; the result is a
 * positive admissibility threshold suitable for rac_npc_in_np_d's thr argument.
 * This is a HELPER for the common family, not the only admissible thr — any
 * 1/poly(n) > 0 is valid (the caller's instance family fixes poly). */
double rac_npc_poly_threshold(int n, double c);

#ifdef __cplusplus
}
#endif

#endif /* RAC_NPC_H */
