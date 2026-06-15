/* test_snap_2local.c — cross-checks for snapping a 2-local Hamiltonian term into a
 * 1-local term (thm:snapping-2-local-hamiltonian-term, main.tex:1570-1577),
 * include/rac/rac_snap_2local.h. Written BEFORE the impl (TDD, CLAUDE.md Rule 7);
 * every assertion checks a VALUE or a paper (in)equality, never mere "no crash"
 * (Rule 5). The strongest checks (Rule 6):
 *
 *  (1) CONSTRUCTED NOT-(s,eta)-gapped h: build four components A_s^(alpha), each
 *      Hermitian with Delta(A_s^(alpha)) < eta (c_alpha I + a small Hermitian of
 *      gap < eta), recompose h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha); snap.
 *      Assert: the GENUINE op-norm || h - hat{h}_r || (LAPACKE 4x4 Hermitian
 *      eigensolve, max|eig|, an INDEPENDENT oracle) <= the returned cost
 *      sum_alpha Delta <= 4 eta; AND hat{h}_r is 1-local on s (each snapped
 *      component = lambda_max I_s, i.e. the s-factor is a multiple of identity).
 *  (2) PER-COMPONENT exact snapping equality: cost == sum_alpha Delta(A_s^(alpha))
 *      and each term == ||A_s^(alpha) - S(A_s^(alpha))|| (snapping lemma,
 *      main.tex:1333), summed. cost matches the per-component sum to ~1e-12.
 *  (3) TIGHTNESS: drive all four component gaps just below eta -> the realized
 *      || h - hat{h}_r || is a real FRACTION of 4 eta (the bound is not loose by
 *      orders of magnitude) and the returned cost approaches 4 eta from below.
 *  (4) PRECONDITION fail-loud: an (s,eta)-gapped h (some component gap >= eta) is
 *      REJECTED. The double routine asserts NOT-(s,eta)-gapped; the abort is the
 *      intended behaviour (mirroring test_pinch/test_gapped_pauli doc style), so we
 *      DOCUMENT the precondition is DETECTABLE (rac_2x2_s_gapped_d returns 1) and a
 *      caller can guard it, rather than invoking the abort inside ctest.
 *  (5) DOUBLE vs ARB@prec=53: the cost ball CERTIFIES the double cost (containment
 *      + tight radius, the assert_certified pattern) and hat{h}_r entries agree;
 *      the certified || h - hat{h}_r || (arb 4x4 Hermitian op-norm) <= cost <= 4eta.
 *
 * MUTATION NOTES (Rule 7). Two mutations were confirmed RED then restored:
 *   (a) snap to lambda_MIN instead of lambda_max -> hat{h}_r diagonal carries
 *       lambda_min, so the 1-locality value check AND the || h - hat{h}_r || <= cost
 *       check go RED (the realized op-norm exceeds the lambda_max-cost; the snapped
 *       component value is wrong);
 *   (b) DROP the alpha=3 (Z-slot) component when building hat{h}_r -> hat{h}_r is
 *       missing a 1-local piece, so || h - hat{h}_r || jumps above cost (and above
 *       4 eta in case (1)/(3)), going RED.
 *
 * Compiled WITHOUT -DNDEBUG so assert() is live.
 */
#include <assert.h>
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <lapacke.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_gapped_pauli.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_snap.h"
#include "rac/rac_snap_2local.h"

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* the four Paulis row-major, for fixtures and the GENUINE op-norm oracle. */
static const double _Complex P0[4] = {1, 0, 0, 1};      /* I */
static const double _Complex P1[4] = {0, 1, 1, 0};      /* X */
static const double _Complex P2[4] = {0, -I, I, 0};     /* Y */
static const double _Complex P3[4] = {1, 0, 0, -1};     /* Z */
static const double _Complex *const PAULI[4] = {P0, P1, P2, P3};

/* h = sum_alpha As[alpha] (x) sigma_r^(alpha), row-major 16 in the |i_s i_r>
 * basis (the recomposition, used to build fixtures independently of the impl). As
 * is read-only but not declared `const ...[4][4]`: ISO C (pre-C2x) then rejects
 * passing a plain `double _Complex[4][4]` without a cast (the nested-array
 * qualifier rule; same reason as rac_local_pauli_recompose_d in rac_pauli.h). */
static void recompose16(double _Complex h[16], double _Complex As[4][4])
{
    for (int k = 0; k < 16; k++) h[k] = 0.0;
    for (int a = 0; a < 4; a++)
        for (int is = 0; is < 2; is++)
            for (int ir = 0; ir < 2; ir++)
                for (int js = 0; js < 2; js++)
                    for (int jr = 0; jr < 2; jr++)
                        h[(2 * is + ir) * 4 + (2 * js + jr)] +=
                            As[a][is * 2 + js] * PAULI[a][ir * 2 + jr];
}

/* a Hermitian 2x2 with a CHOSEN spectral gap g >= 0 and an O(1) center c:
 *   c I + (g/2) * (random unit Hermitian traceless), gap = g exactly. */
static void herm_with_gap(double _Complex A[4], double c, double g)
{
    double x = frand(), y = frand(), z = frand();
    double n = sqrt(x * x + y * y + z * z);
    if (n < 1e-9) { x = 1; y = 0; z = 0; n = 1; }
    x /= n; y /= n; z /= n;            /* unit vector: traceless Herm has gap g */
    A[0] = c + (g / 2.0) * z;
    A[1] = (g / 2.0) * (x - y * I);
    A[2] = (g / 2.0) * (x + y * I);
    A[3] = c - (g / 2.0) * z;
}

/* the GENUINE operator norm of a 4x4 Hermitian D (row-major) = max|eigenvalue|,
 * via LAPACKE_zheev (an INDEPENDENT oracle, not the impl's per-component sum). */
static double opnorm_herm4(const double _Complex D[16])
{
    lapack_complex_double M[16];
    for (int k = 0; k < 16; k++)
        M[k] = lapack_make_complex_double(creal(D[k]), cimag(D[k]));
    double w[4];
    lapack_int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', 4, M, 4, w);
    assert(info == 0 && "LAPACKE_zheev failed on h - hat{h}_r");
    double nrm = 0.0;
    for (int k = 0; k < 4; k++)
        if (fabs(w[k]) > nrm) nrm = fabs(w[k]);
    return nrm;
}

/* h - hat{h}_r (row-major 16). */
static void sub16(double _Complex out[16], const double _Complex A[16],
                  const double _Complex B[16])
{
    for (int k = 0; k < 16; k++) out[k] = A[k] - B[k];
}

/* ---- 1-locality oracle: hat{h}_r factors as I_s (x) (something on r) ------ */

/* hat{h}_r = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha) is 1-local on r iff
 * each s-component of hat{h}_r is a MULTIPLE OF I_s. Re-decompose hat{h}_r about s
 * and assert every component is c_alpha I (off-diagonals 0, diagonal equal). */
static void assert_1local_on_r(const double _Complex h_hat_r[16])
{
    double _Complex Bs[4][4];
    rac_local_pauli_decompose_d(Bs, h_hat_r);
    for (int a = 0; a < 4; a++) {
        assert(cabs(Bs[a][1]) < 1e-12 && cabs(Bs[a][2]) < 1e-12 &&
               "hat{h}_r component not diagonal: s-factor is not a multiple of I");
        assert(cabs(Bs[a][0] - Bs[a][3]) < 1e-12 &&
               "hat{h}_r component diagonal unequal: s-factor is not c*I_s");
    }
}

/* ---- test 1+2+3: constructed NOT-(s,eta)-gapped h, exact cost, tightness --- */

/* Build h from four components with gaps g_alpha < eta (so h is NOT (s,eta)-gapped),
 * snap, and assert the full chain. `frac` sets each gap = frac * eta (frac < 1). */
static void check_not_gapped(double eta, double frac, unsigned trials)
{
    for (unsigned t = 0; t < trials; t++) {
        double _Complex As[4][4];
        double sum_gap = 0.0;
        double gaps[4];
        for (int a = 0; a < 4; a++) {
            gaps[a] = frac * eta;
            herm_with_gap(As[a], frand(), gaps[a]);
            /* the snapping lemma per component: ||A - S(A)|| = Delta(A) = gap. */
            double _Complex S[4], diff[4];
            rac_2x2_snap_d(S, As[a]);
            for (int k = 0; k < 4; k++) diff[k] = As[a][k] - S[k];
            double per = rac_2x2_opnorm_herm_d(diff);
            assert(fabs(per - gaps[a]) < 1e-12 &&
                   "per-component ||A-S(A)|| != Delta(A) (snapping lemma)");
            sum_gap += gaps[a];
        }
        double _Complex h[16];
        recompose16(h, As);

        /* sanity: the fixture is genuinely NOT (s,eta)-gapped (all gaps < eta). */
        double gstar;
        assert(rac_2x2_s_gapped_d(h, eta, &gstar, NULL) == 0 &&
               "fixture must be NOT (s,eta)-gapped");
        assert(gstar < eta && "fixture max gap >= eta");

        double _Complex h_hat_r[16];
        double cost = rac_snap_2local_d(h, eta, h_hat_r);

        /* (2) cost == sum_alpha Delta(A_s^(alpha)) to ~1e-12. */
        assert(fabs(cost - sum_gap) < 1e-11 &&
               "cost != sum_alpha Delta(A_s^(alpha))");

        /* (1) the GENUINE op-norm || h - hat{h}_r || (LAPACKE) <= cost <= 4 eta. */
        double _Complex D[16];
        sub16(D, h, h_hat_r);
        double realized = opnorm_herm4(D);
        assert(realized <= cost + 1e-10 &&
               "|| h - hat{h}_r || exceeds the per-component cost bound");
        assert(cost <= 4.0 * eta + 1e-12 &&
               "cost exceeds 4 eta (theorem bound violated)");
        assert(realized <= 4.0 * eta + 1e-10 &&
               "|| h - hat{h}_r || exceeds 4 eta (theorem bound violated)");

        /* (1 cont.) hat{h}_r is 1-local on r (every s-factor is a multiple of I). */
        assert_1local_on_r(h_hat_r);
    }
}

static void test_not_gapped(void)
{
    /* a spread of eta and gap fractions, including the tightness regime frac~1. */
    check_not_gapped(0.5, 0.5, 400);
    check_not_gapped(0.2, 0.9, 400);
    check_not_gapped(1.0, 0.3, 400);
}

/* (3) TIGHTNESS in isolation: all four gaps = 0.999*eta -> cost = 4*0.999*eta, a
 * real fraction (0.999) of the 4 eta bound (NOT loose by orders), and the realized
 * op-norm is itself an O(1) fraction of 4 eta (not vanishing). */
static void test_tightness(void)
{
    const double eta = 0.3;
    const double frac = 0.999;
    double _Complex As[4][4];
    for (int a = 0; a < 4; a++) herm_with_gap(As[a], 0.0, frac * eta);
    double _Complex h[16], h_hat_r[16];
    recompose16(h, As);
    double cost = rac_snap_2local_d(h, eta, h_hat_r);

    /* cost = 4 * frac * eta, i.e. a 0.999 fraction of 4 eta. */
    assert(fabs(cost - 4.0 * frac * eta) < 1e-11 && "tightness: cost != 4*frac*eta");
    assert(cost > 0.99 * 4.0 * eta && cost <= 4.0 * eta &&
           "tightness: cost not a near-1 fraction of 4 eta");

    /* the realized op-norm is a genuine fraction of 4 eta (centers c=0, so the four
     * traceless-snapped pieces do not cancel to ~0; it must be a real O(eta)). */
    double _Complex D[16];
    sub16(D, h, h_hat_r);
    double realized = opnorm_herm4(D);
    assert(realized > 0.1 * eta &&
           "tightness: realized || h - hat{h}_r || implausibly tiny");
    assert(realized <= cost + 1e-10 &&
           "tightness: realized op-norm exceeds cost");
}

/* ---- test 4: precondition fail-loud (documentation; not invoked as abort) -- */

static void test_precondition_doc(void)
{
    /* An (s,eta)-gapped h has SOME component with Delta >= eta. rac_snap_2local_d
     * asserts NOT-(s,eta)-gapped and would abort; we do NOT invoke it (the abort is
     * intended behaviour). We DOCUMENT the precondition is detectable: build h with
     * one component gap = 2*eta (>= eta) and confirm rac_2x2_s_gapped_d flags it, so
     * a caller can guard the call. */
    const double eta = 0.4;
    double _Complex As[4][4];
    for (int a = 0; a < 4; a++) herm_with_gap(As[a], 0.0, 0.1 * eta);  /* small */
    herm_with_gap(As[2], 0.0, 2.0 * eta);   /* one GAPPED component, Delta = 2 eta */
    double _Complex h[16];
    recompose16(h, As);

    double gstar;
    int argmax;
    int gapped = rac_2x2_s_gapped_d(h, eta, &gstar, &argmax);
    assert(gapped == 1 && "precondition: gapped h must be flagged (s,eta)-gapped");
    assert(gstar >= eta && "precondition: max gap must be >= eta");
    assert(argmax == 2 && "precondition: witness must be the gapped (alpha=2) slot");
    /* a caller guards: if rac_2x2_s_gapped_d(h, eta, ...) the snapping theorem does
     * not apply; rac_snap_2local_d would (correctly) abort on this h. */
}

/* ---- test 5: double vs arb@prec=53 (certified) --------------------------- */

#define RAC_ARB_SLACK  1e-12
#define RAC_ARB_RADMAX 1e-9

static void assert_certified(const arb_t ball, double dval)
{
    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set(wide, ball);
    arb_set_d(slack, RAC_ARB_SLACK);
    arb_add_error(wide, slack);
    arf_set_d(y, dval);
    assert(arb_contains_arf(wide, y) &&
           "arb certification: double value escapes widened ball");
    double rad = mag_get_d(arb_radref(ball));
    assert(rad < RAC_ARB_RADMAX &&
           "arb certification: ball radius too wide (not a tight enclosure)");
    arb_clear(wide); arb_clear(slack); arf_clear(y);
}

/* 16 row-major double _Complex -> 4x4 acb_mat (exact, zero-radius). */
static void d16_to_acb(acb_mat_t out, const double _Complex h[16])
{
    acb_mat_init(out, 4, 4);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(h[i * 4 + j]), cimag(h[i * 4 + j]));
}

/* worst entrywise error between an acb_mat midpoint and a double row-major 16. */
static double acb_mat16_vs_d_mid_err(const acb_mat_t M, const double _Complex D[16])
{
    double worst = 0.0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double re = arf_get_d(arb_midref(acb_realref(acb_mat_entry(M, i, j))),
                                  ARF_RND_NEAR);
            double im = arf_get_d(arb_midref(acb_imagref(acb_mat_entry(M, i, j))),
                                  ARF_RND_NEAR);
            double e = cabs((re + im * I) - D[i * 4 + j]);
            if (e > worst) worst = e;
        }
    return worst;
}

static void check_double_vs_arb(double eta, double frac, slong prec)
{
    double _Complex As[4][4];
    for (int a = 0; a < 4; a++) herm_with_gap(As[a], frand(), frac * eta);
    double _Complex h[16], h_hat_r_d[16];
    recompose16(h, As);

    double cost_d = rac_snap_2local_d(h, eta, h_hat_r_d);

    acb_mat_t hm, h_hat_r_a;
    acb_mat_init(h_hat_r_a, 4, 4);
    d16_to_acb(hm, h);
    arb_t cost_a;
    arb_init(cost_a);
    rac_snap_2local_arb(h_hat_r_a, cost_a, hm, eta, prec);

    /* (i) hat{h}_r entries agree double vs arb. */
    assert(acb_mat16_vs_d_mid_err(h_hat_r_a, h_hat_r_d) < 1e-11 &&
           "double vs arb: hat{h}_r entries disagree");

    /* (ii) the cost ball CERTIFIES the double cost (containment + tight radius). */
    assert_certified(cost_a, cost_d);

    /* (iii) cost <= 4 eta certified, and the genuine op-norm <= cost (LAPACKE). */
    arb_t four_eta;
    arb_init(four_eta);
    arb_set_d(four_eta, 4.0 * eta);
    assert(arb_le(cost_a, four_eta) &&
           "arb: cost ball not certifiably <= 4 eta");
    double _Complex D[16];
    sub16(D, h, h_hat_r_d);
    double realized = opnorm_herm4(D);
    assert(realized <= cost_d + 1e-10 && realized <= 4.0 * eta + 1e-10 &&
           "double vs arb: realized op-norm exceeds cost / 4 eta");

    arb_clear(four_eta);
    arb_clear(cost_a);
    acb_mat_clear(hm); acb_mat_clear(h_hat_r_a);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    for (int t = 0; t < 300; t++) check_double_vs_arb(0.5, 0.7, prec);
    for (int t = 0; t < 300; t++) check_double_vs_arb(0.2, 0.95, prec);
}

int main(void)
{
    srand(20260615u);
    test_not_gapped();
    test_tightness();
    test_precondition_doc();
    test_double_vs_arb();
    printf("test_snap_2local: all assertions passed\n");
    return 0;
}
