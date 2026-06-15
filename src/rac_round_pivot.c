/* rac_round_pivot.c — STEP C of thm:transforming-hamiltonian (main.tex:1701-1773),
 * per-qubit pivot selection. For each qubit i assign (R_i, kappa_i, zeta_i):
 *   Case 1  (deg_i <= 1):         R_i = I,   kappa_i = 0,           zeta_i = 1.
 *   Case 2a (some level-1 on i):  R_i = g_i, kappa_i = eps_1,       zeta_i = eta_1.
 *   Case 2b (all level-2 on i):   R_i = a gapped Pauli component A_i^alpha
 *                                 (Delta >= eta_2), kappa_i = 24 eps_2/eta_2,
 *                                 zeta_i = eta_2.
 *
 * GROUND TRUTH (VERBATIM, main.tex:1714-1719, the three properties):
 *   "1. For any term h^snp_{i,j}, ||[h^snp_{i,j}, R_i (x) I_j]|| <= kappa_i ...
 *    2. For each i, either R_i is identity or the spectral gap of R_i >= zeta_i.
 *    3. For each i, kappa_i/zeta_i <= max{eps_1/eta_1, 24 eps_2/eta_2^2}."
 *
 * deg_i = number of H^snp terms acting NON-IDENTITY on i. A level-2 term touching
 * i counts (it is (i,eta_2)-gapped on both factors, hence non-identity on i; a
 * multiple of I has gap 0 < eta_2 so could not be level 2). A level-1 term counts
 * only on its `loc` qubit. A level-0 term (~c I_4) counts on NEITHER (FINDINGS §B3).
 *
 * FINDINGS §E2 (kappa vs ratio): Case 2b sets kappa_i = 24 eps_2/eta_2 (ONE
 * eta_2), but with zeta_i = eta_2 the RATIO kappa_i/zeta_i = 24 eps_2/eta_2^2.
 * Do not hard-code the ratio as kappa.
 *
 * Case 2b pivot: decompose the lex-first level-2 term h^snp_{i,k} about i (i on the
 * FIRST tensor slot -- swap if i is the r-factor), and pick any component with gap
 * >= eta_2. It is (i,eta_2)-gapped (it survived STEP A in H^snp_2), so such a
 * component EXISTS (Rule 4: assert we found one).
 */
#include "rac_round_internal.h"

#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"

#include <assert.h>
#include <complex.h>

/* does work-term wt act non-identity on qubit i? (deg_i counter, main.tex:1703). */
static int touches(const rac_work_term_t *wt, int i)
{
    if (wt->level == 0) return 0;                 /* ~c I_4: identity on both */
    if (wt->level == 1) return wt->loc == i;      /* 1-local: only its loc qubit */
    return wt->s == i || wt->r == i;              /* level 2: either factor */
}

/* Case 2b: set R_i to a gapped Pauli component of the lex-first level-2 term on i.
 * Returns 1 on success (a gapped component found), asserts otherwise. */
static void pick_2b(rac_pivot_t *p, int i, const rac_work_term_t *wt, int m,
                    double eta_2)
{
    for (int e = 0; e < m; e++) {
        if (wt[e].level != 2) continue;
        if (wt[e].s != i && wt[e].r != i) continue;
        /* decompose about i: i must be on the FIRST slot. */
        double _Complex hi[16];
        if (wt[e].s == i) {
            for (int k = 0; k < 16; k++) hi[k] = wt[e].h[k];
        } else {
            rac_round_swap_factors16(hi, wt[e].h);   /* put i (the r-factor) first */
        }
        double _Complex As[4][4];
        rac_local_pauli_decompose_d(As, hi);
        for (int a = 0; a < 4; a++) {
            double gap = rac_2x2_gap_d(As[a]);
            if (gap >= eta_2) {
                for (int k = 0; k < 4; k++) p->R[k] = As[a][k];
                return;
            }
        }
        /* lex-first level-2 term on i had no gapped component: contradicts that it
         * is (i,eta_2)-gapped in H^snp_2. Loud error (Rule 4). */
        assert(0 && "Case 2b: a level-2 term on i must have a (i,eta_2)-gapped "
                    "Pauli component (it survived STEP A)");
    }
    assert(0 && "Case 2b: no level-2 term touches i (deg_i contradiction)");
}

void rac_round_select_pivots(rac_pivot_t *piv, int n, const rac_work_term_t *wt,
                             int m, double eps, double eta_1, double eta_2,
                             double eps_1)
{
    const double eps_2 = eps;
    const double ratio_cap =
        (eps_1 / eta_1 > 24.0 * eps_2 / (eta_2 * eta_2))
            ? eps_1 / eta_1
            : 24.0 * eps_2 / (eta_2 * eta_2);

    for (int i = 0; i < n; i++) {
        rac_pivot_t *p = &piv[i];
        /* deg_i and whether any level-1 term touches i nontrivially. */
        int deg = 0, one_local_e = -1;
        for (int e = 0; e < m; e++) {
            if (!touches(&wt[e], i)) continue;
            deg++;
            if (wt[e].level == 1 && one_local_e < 0) one_local_e = e;
        }

        if (deg <= 1) {                           /* Case 1 */
            p->is_identity = 1;
            p->kappa = 0.0;
            p->zeta = 1.0;
        } else if (one_local_e >= 0) {            /* Case 2a */
            p->is_identity = 0;
            for (int k = 0; k < 4; k++) p->R[k] = wt[one_local_e].g[k];
            p->kappa = eps_1;
            p->zeta = eta_1;
            /* property 2: Delta(R_i) >= eta_1 (g_i passed the STEP B gap test). */
            assert(rac_2x2_gap_d(p->R) >= eta_1 - 1e-9 &&
                   "Case 2a: R_i = g_i must be (i,eta_1)-gapped (property 2)");
        } else {                                  /* Case 2b */
            p->is_identity = 0;
            pick_2b(p, i, wt, m, eta_2);
            p->kappa = 24.0 * eps_2 / eta_2;
            p->zeta = eta_2;
            assert(rac_2x2_gap_d(p->R) >= eta_2 - 1e-9 &&
                   "Case 2b: R_i must be (eta_2)-gapped (property 2)");
        }

        /* property 3 (main.tex:1719): kappa_i/zeta_i <= max{eps_1/eta_1,
         * 24 eps_2/eta_2^2}. */
        assert(p->zeta > 0.0 && "pivot: zeta_i must be > 0");
        assert(p->kappa / p->zeta <= ratio_cap + 1e-9 &&
               "pivot property 3: kappa_i/zeta_i <= max{eps_1/eta_1, 24 eps_2/eta_2^2}");
    }
}
