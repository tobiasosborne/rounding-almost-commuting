/* rac_npc.c — double-path of corollary:NP-Containment (main.tex:1896), the
 * (gamma,eps)-2-ACLH in NP when gamma - 432 eps^{1/6} >= 1/poly(n). A LIGHT
 * corollary (DEPTH: LIGHT): NO new linear algebra, NO new numeric bound. It is a
 * COMPLEXITY-THRESHOLD COMPOSITION of bead .3 (the reduction) and the EXTERNAL
 * Bravyi-Vyalyi CLH-in-NP. There is no arb path (task spec): the certified-ball
 * work lives upstream in rac_aclh_*_arb / rac_round_*_arb; here the gammap
 * arithmetic and the gammap >= thr comparison are exact double arithmetic, and the
 * exact-commutation re-certification reuses the (arb-backed) headline.
 *
 * GROUND TRUTH (main.tex:1896-1902, VERBATIM):
 *   "The (gamma, eps)-2-ACLH promise problem is in NP when
 *    gamma - 432 eps^{1/6} >= 1/poly(n)."
 *   "This is a direct consequence of [thm:aclh-to-clh-reduction] and
 *    [thm:clh-in-np]."
 *
 * REALIZATION.
 *   1. Hp, gammap <- rac_aclh_to_clh_d(H, eps, a, b, ...)   (bead .3). This emits
 *      the EXACTLY COMMUTING reduced Hamiltonian Hp and gammap = (b-a)/m -
 *      432 eps^{1/6} (the §A6 doubling: BOTH thresholds move in by 216 m eps^{1/6}).
 *   2. CERTIFY the reduced instance is a bona fide CLH instance (Law 3, the
 *      Bravyi-Vyalyi precondition): re-assemble Hp's pairwise commutators
 *      (rac_round_max_pair_comm_d) and ASSERT ~ 0 — the NP-WITNESS existence
 *      certificate (a common eigenbasis exists, so a Bravyi-Vyalyi witness exists).
 *   3. DECIDE gammap >= thr: TRUE => gammap is ADMISSIBLE (footnote main.tex:1188:
 *      gamma-2-CLH requires gamma >= 1/poly(n)), so by the EXTERNAL thm:clh-in-np
 *      the reduced instance is in NP, hence (a linear-time many-one reduction to
 *      an NP problem) the ACLH instance is in NP.
 *
 * EXTERNAL BOUNDARY. thm:clh-in-np (Bravyi-Vyalyi, main.tex:1186) is EXTERNAL: we
 * RELY on it, we do NOT reprove it (no CLH NP-verifier is implemented). We certify
 * only what we CAN: the reduced instance is a valid CLH instance (admissible gap +
 * exact commutation), which is the precondition their theorem consumes.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): asserts 0 <= eps <= 1 (theorem range), a < b
 * (defn:k-LH), thr > 0 (a 1/poly(n) threshold is positive), and inherits every
 * assert of rac_aclh_to_clh_d (the shift inequality, the headline's Hermiticity /
 * unit-norm guards). The verdict is a VALUE the test pins (Rule 5).
 */
#include "rac/rac_npc.h"

#include <assert.h>
#include <math.h>

/* The reduced exact-commutation residual is the headline's eq:exact-commutation
 * (~0 up to ~1e-10 LAPACK noise); rac_aclh_to_clh_d already asserts the per-term
 * error and shift, and the headline asserts max_pair_comm internally, but we
 * RE-CERTIFY it on the assembled output here because it IS the NP-witness existence
 * certificate this corollary rests on (Law 3). */
#define RAC_NPC_COMM_TOL 1e-9

double rac_npc_poly_threshold(int n, double c)
{
    assert(n >= 1 && "rac_npc: poly_threshold requires n >= 1");
    assert(c > 0.0 && "rac_npc: poly_threshold requires c > 0");
    /* 1/n^c, the KKR relative-gap form gamma = O(m^{-c}) (main.tex:1181); strictly
     * positive, so it is an admissible 1/poly(n) threshold. */
    return 1.0 / pow((double)n, c);
}

int rac_npc_in_np_d(rac_npc_t *out, const rac_hamiltonian_t *H, double eps,
                    double a, double b, double thr)
{
    assert(out != NULL && H != NULL && "rac_npc: null argument");
    assert(0.0 <= eps && eps <= 1.0 && "rac_npc: eps out of [0,1]");
    assert(a < b && "rac_npc: require a < b (defn:k-LH promise)");
    assert(thr > 0.0 && "rac_npc: thr (1/poly(n)) must be positive");

    /* STEP 1: the reduction (bead .3). Emits the EXACTLY COMMUTING reduced Hp and
     * gammap = (b-a)/m - 432 eps^{1/6}. The reduction itself asserts 0<=eps<=1,
     * a<b, 1<=n<=RAC_ACLH_MAX_QUBITS, and the |dlambda_min| <= 216 m eps^{1/6}
     * shift. At eps == 0 it is the identity map (gammap == gamma, Hp == H). */
    rac_rounded_t Hp = {0};
    double ap, bp, gammap;
    rac_aclh_to_clh_d(H, eps, a, b, &Hp, &ap, &bp, &gammap);

    /* STEP 2: CERTIFY the reduced instance is a bona fide CLH instance — its
     * pairwise commutators vanish, so a Bravyi-Vyalyi common-eigenbasis NP witness
     * exists (the precondition the EXTERNAL thm:clh-in-np consumes). */
    double mpc = rac_round_max_pair_comm_d(&Hp.Hhat);
    assert(mpc <= RAC_NPC_COMM_TOL &&
           "rac_npc: reduced Hhat must EXACTLY commute (NP witness existence)");

    /* STEP 3: the NP DECISION. gammap >= thr is INCLUSIVE (main.tex:1898 "gamma -
     * 432 eps^{1/6} >= 1/poly(n)"); TRUE => admissible => in NP via CLH-in-NP. */
    double gamma = (b - a) / (double)H->m;
    int in_np = (gammap >= thr) ? 1 : 0;

    out->in_np = in_np;
    out->gamma = gamma;
    out->gammap = gammap;
    out->thr = thr;
    out->margin = gammap - thr;        /* >= 0 iff in_np (the decision distance) */
    out->max_pair_comm = mpc;

    rac_rounded_clear(&Hp);
    return in_np;
}
