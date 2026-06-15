/* rac_round_snap.c — STEPS A and B of thm:transforming-hamiltonian
 * (main.tex:1638-1653): the two snapping rounds that demote a 2-local term to
 * 1-local (gap eta_2) and then to 0-local (gap eta_1). Split out of rac_round.c
 * for the <=200-LOC limit (Rule 10).
 *
 * STEP A (main.tex:1638-1645): eta_2 = eps^{1/3}. If (s,eta_2)-gapped AND
 *   (r,eta_2)-gapped -> level 2 (H^snp_2, unchanged). Else snap the NOT-gapped
 *   factor away (rac_snap_2local) -> a 1-local term g_i (x) I_j, ||h'-h|| <= 4 eta_2.
 * STEP B (main.tex:1646-1653): eta_1 = sqrt(eps + 16 eta_2). For a 1-local term:
 *   if (i,eta_1)-gapped -> level 1 (H^snp_1). Else snap g_i to c I (rac_2x2_snap),
 *   cost Delta(g_i) <= 4 eta_1 -> level 0 (H^snp_0, ~c I_4).
 *
 * SNAP CONVENTION (rac_snap_2local.h): rac_snap_2local_d asserts h is NOT
 * (s,eta)-gapped and snaps away the s-factor -> 1-local on r. To snap a NOT-(r)-
 * gapped factor we SWAP the two factors, snap, swap back (mirrors
 * rac_gapped_pauli.c's r-version).
 */
#include "rac/rac_gapped_pauli.h"
#include "rac/rac_opnxn.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_snap.h"
#include "rac/rac_snap_2local.h"

#include "rac_round_internal.h"

#include <assert.h>
#include <complex.h>

void rac_round_swap_factors16(double _Complex out[16], const double _Complex h[16])
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++)
                    out[(2 * ir + is) * 4 + (2 * jr + js)] =
                        h[(2 * is + ir) * 4 + (2 * js + jr)];
}

/* STEP A on one term: gapped-both -> level 2; else snap one factor -> level 1. */
void rac_round_step_a_term(rac_work_term_t *wt, const double _Complex hin[16],
                           int s, int r, double eta_2)
{
    int gs = rac_2x2_s_gapped_d(hin, eta_2, NULL, NULL);
    int gr = rac_2x2_r_gapped_d(hin, eta_2, NULL, NULL);
    wt->s = s; wt->r = r;
    if (gs && gr) {                       /* gapped on both -> level 2 */
        wt->level = 2;
        for (int k = 0; k < 16; k++) wt->h[k] = hin[k];
        return;
    }
    /* snap the NOT-gapped factor away. Prefer snapping s (snap_2local directly)
     * when NOT-(s,eta_2)-gapped; else snap r (swap, snap, swap back). */
    double cost;
    if (!gs) {                            /* snap away s -> 1-local on r */
        cost = rac_snap_2local_d(hin, eta_2, wt->h);
        wt->loc = r;
        /* g_r = top-left 2x2 block (h = I_s (x) g_r). */
        wt->g[0] = wt->h[0]; wt->g[1] = wt->h[1];
        wt->g[2] = wt->h[4]; wt->g[3] = wt->h[5];
    } else {                              /* (s)-gapped but NOT (r)-gapped: snap r */
        double _Complex hsw[16], hr[16];
        rac_round_swap_factors16(hsw, hin);
        cost = rac_snap_2local_d(hsw, eta_2, hr);   /* 1-local on the swapped-r=s */
        rac_round_swap_factors16(wt->h, hr);        /* back: 1-local on s */
        wt->loc = s;
        /* g_s such that h = g_s (x) I_r: entries where r-index = 0. */
        wt->g[0] = wt->h[0];  wt->g[1] = wt->h[2];
        wt->g[2] = wt->h[8];  wt->g[3] = wt->h[10];
    }
    wt->level = 1;
    assert(cost <= 4.0 * eta_2 + 1e-9 &&
           "step A: snap-2-local cost <= 4 eta_2 (main.tex:1643)");
}

/* STEP B on one level-1 term: (i,eta_1)-gapped -> keep level 1; else snap to c I. */
void rac_round_step_b_term(rac_work_term_t *wt, double eta_1)
{
    if (wt->level != 1) return;
    double gap = rac_2x2_gap_d(wt->g);
    if (gap >= eta_1) return;             /* (i,eta_1)-gapped -> stay level 1 */
    /* snap g to c I -> the whole 4x4 becomes c I_4 (0-local). */
    double _Complex cI[4];
    double c = rac_2x2_snap_d(cI, wt->g); /* cI = lambda_max(g) I_2 */
    assert(gap <= 4.0 * eta_1 + 1e-9 &&
           "step B: snap-to-identity cost Delta(g) <= 4 eta_1 (main.tex:1651)");
    for (int k = 0; k < 16; k++) wt->h[k] = 0.0;
    for (int d = 0; d < 4; d++) wt->h[d * 4 + d] = c;
    wt->level = 0;
}
