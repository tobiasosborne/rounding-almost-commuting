/* rac_round.c — double-path realization of thm:transforming-hamiltonian
 * (main.tex:1601-1800), THE HEADLINE. Orchestrates the four stages from the
 * FROZEN primitives. STEPS A/B (snapping) live in rac_round_snap.c, STEP C (pivot
 * selection) in rac_round_pivot.c, the exact-commutation verification in
 * rac_round_verify.c, and the arb certifiers in rac_round_arb.c (Rule 10, <=200
 * LOC/file).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1638-1777, the algorithm):
 *  STEP A (main.tex:1638-1645): eta_2 = eps^{1/3}. Snap a non-gapped factor away
 *    into a 1-local term, ||h'-h|| <= 4 eta_2 (rac_round_snap.c).
 *  STEP B (main.tex:1646-1653): eta_1 = sqrt(eps + 16 eta_2). Snap a non-gapped
 *    1-local term to c I, error Delta(g_i) <= 4 eta_1 (rac_round_snap.c).
 *  STEP C (main.tex:1701-1773): per qubit assign (R_i, kappa_i, zeta_i)
 *    (rac_round_pivot.c).
 *  STEP D (main.tex:1774-1777): Hhat = P(H^snp), the global pinch by all R_i
 *    (lemma:double-extra-cheese / rac_double_cheese_term_d). ||hat_h - h^snp|| <=
 *    4(kappa_s/zeta_s + kappa_r/zeta_r) <= 192 eps^{1/6}.
 *  FINAL (main.tex:1788-1797): ||hat_h - h|| <= 192 eps^{1/6} + 4 eta_2 + 4 eta_1
 *    <= 216 eps^{1/6}; ||Hhat - H|| <= 216 m eps^{1/6}.
 */
#include "rac/rac_round.h"

#include "rac/rac_double_cheese.h"
#include "rac/rac_opnxn.h"

#include "rac_round_internal.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

/* ||h|| for a 4x4 Hermitian via the frozen n=4 op-norm. */
static double opnorm16(const double _Complex h[16])
{
    return rac_opnxn_opnorm_herm_d(h, 4);
}

/* assert h is Hermitian and ||h|| <= 1 (the theorem hypothesis, Rule 4). */
static void check_input_term(const double _Complex h[16])
{
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            assert(cabs(h[i * 4 + j] - conj(h[j * 4 + i])) < 1e-9 &&
                   "round: input term must be Hermitian");
    assert(opnorm16(h) <= 1.0 + 1e-9 && "round: input term must have ||h|| <= 1");
}

double rac_round_hamiltonian_d(rac_rounded_t *out,
                               const rac_hamiltonian_t *H, double eps)
{
    assert(out && H && "round: NULL argument");
    assert(eps > 0.0 && eps <= 1.0 &&
           "round: 0 < eps <= 1 (thm:transforming-hamiltonian; §E3 side conditions)");
    assert(H->n >= 1 && H->m >= 1 && "round: need n>=1, m>=1");

    const int n = H->n, m = H->m;
    const double eta_2 = pow(eps, 1.0 / 3.0);
    const double eps_1 = eps + 16.0 * eta_2;
    const double eta_1 = sqrt(eps_1);
    const double bound = 216.0 * pow(eps, 1.0 / 6.0);

    rac_work_term_t *wt = malloc((size_t)m * sizeof(rac_work_term_t));
    assert(wt && "round: OOM");

    /* STEP A then STEP B per term. */
    for (int e = 0; e < m; e++) {
        const rac_term_t *t = &H->terms[e];
        assert(0 <= t->s && t->s < t->r && t->r < n &&
               "round: term support must satisfy 0 <= s < r < n");
        check_input_term(t->h);
        rac_round_step_a_term(&wt[e], t->h, t->s, t->r, eta_2);
        rac_round_step_b_term(&wt[e], eta_1);
    }

    /* STEP C: per-qubit pivot selection. */
    rac_pivot_t *piv = malloc((size_t)n * sizeof(rac_pivot_t));
    assert(piv && "round: OOM");
    rac_round_select_pivots(piv, n, wt, m, eps, eta_1, eta_2, eps_1);

    /* allocate output. */
    out->Hhat.n = n; out->Hhat.m = m;
    out->Hhat.terms = malloc((size_t)m * sizeof(rac_term_t));
    out->term_err = malloc((size_t)m * sizeof(double));
    out->bound = bound;
    assert(out->Hhat.terms && out->term_err && "round: OOM");

    /* STEP D: global pinch. For each H^snp term, pinch by R_s, R_r (zeta = eta_i
     * at the lemma call site, FINDINGS §E6). Measure ||hat_h - h_input||. */
    double max_err = 0.0;
    for (int e = 0; e < m; e++) {
        int s = wt[e].s, r = wt[e].r;
        const double _Complex *Rs = piv[s].is_identity ? NULL : piv[s].R;
        const double _Complex *Rr = piv[r].is_identity ? NULL : piv[r].R;
        double zeta_s = piv[s].zeta, zeta_r = piv[r].zeta;
        double _Complex hh[16];
        /* pinch H^snp term; internal assert checks property-2 bound. */
        rac_double_cheese_term_d(hh, wt[e].h, Rs, Rr, zeta_s, zeta_r);

        out->Hhat.terms[e].s = s; out->Hhat.terms[e].r = r;
        for (int k = 0; k < 16; k++) out->Hhat.terms[e].h[k] = hh[k];

        /* realized total error vs the ORIGINAL input term. */
        double _Complex D[16];
        for (int k = 0; k < 16; k++) D[k] = hh[k] - H->terms[e].h[k];
        double err = opnorm16(D);
        out->term_err[e] = err;
        if (err > max_err) max_err = err;
        assert(err <= bound + 1e-9 &&
               "round: ||hat_h_I - h_I|| <= 216 eps^{1/6} (eq:overall-rounding-term-error)");
    }
    out->max_term_err = max_err;

    /* exact commutation (eq:exact-commutation). */
    out->max_pair_comm = rac_round_max_pair_comm_d(&out->Hhat);
    assert(out->max_pair_comm <= 1e-10 &&
           "round: rounded terms must commute exactly (eq:exact-commutation)");

    free(piv);
    free(wt);
    return out->max_term_err;
}

void rac_rounded_clear(rac_rounded_t *out)
{
    if (!out) return;
    free(out->Hhat.terms); out->Hhat.terms = NULL;
    free(out->term_err);   out->term_err = NULL;
    out->Hhat.n = out->Hhat.m = 0;
}
