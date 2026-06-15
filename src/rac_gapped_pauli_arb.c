/* rac_gapped_pauli_arb.c — certified (arb/acb) path of the (s,eta)-gapped /
 * (r,eta)-gapped DECISION (def:gapped-pauli-decomp, main.tex:1470-1477). Computes
 * the SAME g* = max_alpha Delta(component_alpha) as the double path
 * (rac_gapped_pauli.c) with FLINT arb arithmetic, returning a verified enclosure
 * of g* and a CERTIFIED comparison g* >= eta.
 *
 * GROUND TRUTH + REALIZATION: see rac_gapped_pauli.h / rac_gapped_pauli.c. The
 * four components come from the FROZEN rac_local_pauli_decompose_arb
 * (algebra-fact-pauli-decomposition, main.tex:1437); each gap from
 * rac_2x2_gap_arb (main.tex:983-985). g* = max over the four gap balls
 * (arb_max gives a correct enclosure of the maximum).
 *
 * THE TRI-STATE (CLAUDE.md gap-vs-eta). The comparison g* >= eta is decided
 * against the WHOLE ball: YES iff the ball is provably >= eta (lower bound >= eta),
 * NO iff provably < eta (upper bound < eta), UNDECIDED iff the ball straddles eta
 * at this precision. The double path makes a hard call at the boundary; the arb
 * path reports the boundary honestly. The argmax (witness component) is the index
 * with the largest gap MIDPOINT — a stable tiebreak that mirrors the double argmax
 * (which compares midpoint-equivalent double values).
 *
 * FAIL-LOUD (Rule 4): assert h (numerically) Hermitian (rac_2x2_gap_arb's own
 * Hermiticity assert on each component is then satisfied, main.tex:1442).
 */
#include "rac/rac_gapped_pauli.h"

#include <assert.h>

#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"

/* Hermiticity of the 4x4 acb_mat input: h[i][j] overlaps conj(h[j][i]) and the
 * diagonal is (possibly) real (acb_overlaps is the right predicate for balls,
 * mirroring rac_qubit2x2_arb.c's assert_hermitian_acb). */
static void assert_hermitian_acb16(const acb_mat_t h)
{
    acb_t c;
    acb_init(c);
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < 4; j++) {
            acb_conj(c, acb_mat_entry(h, j, i));
            assert(acb_overlaps(acb_mat_entry(h, i, j), c) &&
                   "rac_gapped_pauli_arb: h not Hermitian");
        }
    }
    acb_clear(c);
}

/* Swap the two tensor factors of a 4x4 acb_mat (qubit s <-> r):
 * out[2 i_r + i_s][2 j_r + j_s] = h[2 i_s + i_r][2 j_s + j_r]. */
static void swap_factors_acb(acb_mat_t out, const acb_mat_t h)
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++)
                    acb_set(acb_mat_entry(out, 2 * ir + is, 2 * jr + js),
                            acb_mat_entry(h, 2 * is + ir, 2 * js + jr));
}

/* Core: g* = max over the four s-component gaps of h4 (a certified arb ball), with
 * argmax by gap midpoint, then the tri-state comparison against eta. */
static rac_gapped_decision_t gapped_core_arb(const acb_mat_t h4, double eta,
                                             arb_t max_gap, int *argmax,
                                             slong prec)
{
    acb_mat_t As[4];
    for (int a = 0; a < 4; a++) acb_mat_init(As[a], 2, 2);
    rac_local_pauli_decompose_arb(As, h4, prec);

    arb_t g, best;
    arb_init(g); arb_init(best);
    int best_a = 0;
    /* seed with alpha=0, then take the certified max and track the midpoint argmax. */
    rac_2x2_gap_arb(best, As[0], prec);
    double best_mid = arf_get_d(arb_midref(best), ARF_RND_NEAR);
    for (int a = 1; a < 4; a++) {
        rac_2x2_gap_arb(g, As[a], prec);
        double mid = arf_get_d(arb_midref(g), ARF_RND_NEAR);
        if (mid > best_mid) { best_mid = mid; best_a = a; }
        arb_max(best, best, g, prec);   /* certified enclosure of max(best, g) */
    }

    if (max_gap) arb_set(max_gap, best);
    if (argmax) *argmax = best_a;

    /* tri-state g* >= eta against the WHOLE ball (CLAUDE.md gap-vs-eta). */
    arb_t etab, lo, hi;
    arb_init(etab); arb_init(lo); arb_init(hi);
    arb_set_d(etab, eta);
    arb_sub(lo, best, etab, prec);   /* lo encloses g* - eta */
    rac_gapped_decision_t dec;
    if (arb_is_nonnegative(lo))      dec = RAC_GAPPED_YES;      /* g* >= eta proven */
    else if (arb_is_negative(lo))    dec = RAC_GAPPED_NO;       /* g* <  eta proven */
    else                             dec = RAC_GAPPED_UNDECIDED;/* straddles eta    */
    (void)hi;

    arb_clear(etab); arb_clear(lo); arb_clear(hi);
    arb_clear(g); arb_clear(best);
    for (int a = 0; a < 4; a++) acb_mat_clear(As[a]);
    return dec;
}

rac_gapped_decision_t rac_2x2_s_gapped_arb(const acb_mat_t h, double eta,
                                           arb_t max_gap, int *argmax, slong prec)
{
    assert_hermitian_acb16(h);
    return gapped_core_arb(h, eta, max_gap, argmax, prec);
}

rac_gapped_decision_t rac_2x2_r_gapped_arb(const acb_mat_t h, double eta,
                                           arb_t max_gap, int *argmax, slong prec)
{
    assert_hermitian_acb16(h);
    acb_mat_t hsw;
    acb_mat_init(hsw, 4, 4);
    swap_factors_acb(hsw, h);
    rac_gapped_decision_t dec = gapped_core_arb(hsw, eta, max_gap, argmax, prec);
    acb_mat_clear(hsw);
    return dec;
}
