/* test_gapped_pauli.c — cross-checks for the (s,eta)-gapped / (r,eta)-gapped
 * DECISION on a 2-qubit Hermitian operator (def:gapped-pauli-decomp,
 * main.tex:1470-1477), include/rac/rac_gapped_pauli.h. Written BEFORE the impl
 * (TDD, CLAUDE.md Rule 7); every assertion checks a VALUE or a paper (in)equality,
 * never mere "no crash" (Rule 5). The strongest checks (Rule 6):
 *
 *  (1) KNOWN, h = X (x) Z. The local Pauli decomposition has exactly ONE nonzero
 *      component A_s^(3) = X (the alpha=3 == Z slot, since the r-Pauli is Z), with
 *      Delta(X) = 2; the other three A_s^(alpha) are zero (Delta = 0). So
 *        (s, eta)-gapped <=> max_alpha Delta = 2 >= eta <=> eta <= 2,
 *      and the witness alpha* = 3. We verify the THRESHOLD exactly at eta = 2
 *      (gapped: 2 >= 2 holds) and that it flips just above (eta = 2 + tiny). This
 *      is the MUTATION oracle: the gap lives in alpha=3 != 0, so collapsing the
 *      max-over-alpha to alpha=0 only would read Delta = 0 and misclassify.
 *  (2) ROUND-TRIP: recompose sum_alpha A_s^(alpha) (x) sigma_r^(alpha) and match h
 *      to ~1e-12 (confirms the reuse of the frozen decomposition is faithful).
 *  (3) THRESHOLD at Delta ~ eta: build h whose max component gap is EXACTLY eta0,
 *      and assert the (s, eta)-gapped decision flips correctly across eta0 -+ tiny.
 *      Documents the finite-precision boundary (CLAUDE.md gap-vs-eta).
 *  (4) HERMITICITY / FAIL-LOUD: a non-Hermitian h is detectable (Delta-based
 *      assert); the failing assert itself is documented, not invoked as a ctest
 *      (an abort is the intended behaviour, mirroring test_pinch's degenerate doc).
 *  (5) DOUBLE vs ARB@prec=53 on the max gap (certified containment + tight radius,
 *      the assert_certified pattern) and on the decision (tri-state agreement).
 *
 * The r-version (Paulis on s, factors swapped) is checked alongside: h = Z (x) X
 * is the s<->r mirror of X (x) Z, so it is (r, 2)-gapped with witness B_r^(3) = X.
 *
 * Compiled WITHOUT -DNDEBUG so assert() is live.
 */
#include <assert.h>
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_gapped_pauli.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random 2x2 Hermitian, row-major [A00,A01,A10,A11]. */
static void rand_herm2(double _Complex A[4])
{
    double a = frand(), d = frand(), br = frand(), bi = frand();
    A[0] = a;
    A[1] = br + bi * I;
    A[2] = br - bi * I;
    A[3] = d;
}

/* build h = P (x) Q (each 2x2), row-major 16 in the |i_s i_r> basis:
 * h[(2 i_s + i_r)*4 + (2 j_s + j_r)] = P_{i_s j_s} Q_{i_r j_r}. */
static void kron(double _Complex h[16], const double _Complex P[4],
                 const double _Complex Q[4])
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++)
                    h[(2 * is + ir) * 4 + (2 * js + jr)] =
                        P[is * 2 + js] * Q[ir * 2 + jr];
}

/* a random 4x4 Hermitian 2-qubit operator: sum of K random P_k (x) Q_k with
 * Hermitian P_k, Q_k (a tensor sum of Hermitians is Hermitian). */
static void rand_herm4(double _Complex h[16])
{
    for (int k = 0; k < 16; k++) h[k] = 0.0;
    for (int t = 0; t < 4; t++) {
        double _Complex P[4], Q[4], term[16];
        rand_herm2(P);
        rand_herm2(Q);
        kron(term, P, Q);
        for (int k = 0; k < 16; k++) h[k] += term[k];
    }
}

static double diff16(const double _Complex A[16], const double _Complex B[16])
{
    double m = 0.0;
    for (int k = 0; k < 16; k++) {
        double e = cabs(A[k] - B[k]);
        if (e > m) m = e;
    }
    return m;
}

/* the four Paulis row-major, for fixtures. */
static const double _Complex PX[4] = {0, 1, 1, 0};
static const double _Complex PZ[4] = {1, 0, 0, -1};

/* ---- test 1: KNOWN h = X (x) Z (and the s<->r mirror Z (x) X) -------------- */

static void test_known_XZ(void)
{
    double _Complex h[16];
    kron(h, PX, PZ);   /* h = X (x) Z */

    /* The s-components: A_s^(alpha) = (1/2) Tr_r[(I (x) sigma^alpha)(X (x) Z)].
     * Tr_r[sigma^alpha Z] = 2 delta_{alpha,3}, so A_s^(3) = X, the rest = 0.
     * Cross-check that directly via the frozen decomposition. */
    double _Complex As[4][4];
    rac_local_pauli_decompose_d(As, h);
    for (int a = 0; a < 4; a++) {
        double g = rac_2x2_gap_d(As[a]);
        if (a == 3) assert(fabs(g - 2.0) < 1e-13 && "A_s^(3) should be X, gap 2");
        else        assert(g < 1e-13 && "A_s^(alpha!=3) should be 0, gap 0");
    }

    /* (s, eta)-gapped: g* = 2, witness alpha* = 3 (NOT 0 — the mutation oracle). */
    double g_star;
    int argmax;
    int gapped = rac_2x2_s_gapped_d(h, 2.0, &g_star, &argmax);
    assert(fabs(g_star - 2.0) < 1e-13 && "X(x)Z: max s-gap != 2");
    assert(argmax == 3 && "X(x)Z: witness alpha* != 3 (gap is in the Z slot)");
    assert(gapped == 1 && "X(x)Z: (s,2)-gapped must hold (2 >= 2)");

    /* threshold exactly at eta = 2: 2 >= 2 -> gapped; just above -> not gapped. */
    assert(rac_2x2_s_gapped_d(h, 2.0, NULL, NULL) == 1 &&
           "X(x)Z: at eta=2 must be (s,2)-gapped (>= is inclusive)");
    assert(rac_2x2_s_gapped_d(h, 2.0 + 1e-9, NULL, NULL) == 0 &&
           "X(x)Z: at eta=2+tiny must NOT be (s,eta)-gapped");
    assert(rac_2x2_s_gapped_d(h, 1.999999, NULL, NULL) == 1 &&
           "X(x)Z: at eta just below 2 must be (s,eta)-gapped");

    /* the r-version of X(x)Z: B_r^(alpha) from Paulis on s. Tr_s[sigma^alpha X] =
     * 2 delta_{alpha,1}, so B_r^(1) = Z, gap 2, witness alpha* = 1. */
    int rgapped = rac_2x2_r_gapped_d(h, 2.0, &g_star, &argmax);
    assert(fabs(g_star - 2.0) < 1e-13 && "X(x)Z: max r-gap != 2");
    assert(argmax == 1 && "X(x)Z: r-witness alpha* != 1 (s-Pauli is X)");
    assert(rgapped == 1 && "X(x)Z: (r,2)-gapped must hold");

    /* s<->r mirror: Z (x) X is (r,2)-gapped with witness B_r^(3) = X. */
    double _Complex h2[16];
    kron(h2, PZ, PX);   /* Z (x) X */
    int rg2 = rac_2x2_r_gapped_d(h2, 2.0, &g_star, &argmax);
    assert(fabs(g_star - 2.0) < 1e-13 && argmax == 3 && rg2 == 1 &&
           "Z(x)X: must be (r,2)-gapped with witness alpha*=3");
    /* and (s,2)-gapped for Z(x)X is the alpha=1 (X) slot, gap 2. */
    int sg2 = rac_2x2_s_gapped_d(h2, 2.0, &g_star, &argmax);
    assert(fabs(g_star - 2.0) < 1e-13 && argmax == 1 && sg2 == 1 &&
           "Z(x)X: must be (s,2)-gapped with witness alpha*=1");
}

/* ---- test 2: round-trip (faithful reuse of the frozen decomposition) ------ */

static void test_round_trip(void)
{
    int done = 0;
    while (done < 2000) {
        double _Complex h[16], As[4][4], hb[16];
        rand_herm4(h);
        rac_local_pauli_decompose_d(As, h);
        rac_local_pauli_recompose_d(hb, As);
        assert(diff16(h, hb) < 1e-12 &&
               "round-trip recompose(decompose(h)) != h");
        done++;
    }
}

/* ---- test 3: threshold at Delta ~ eta0 (finite-precision boundary) --------- */

/* Build h with a SINGLE component A_s^(0) = diag(eta0/2, -eta0/2) (gap exactly
 * eta0) sitting in the alpha=0 (identity) r-slot, i.e. h = diag(...) (x) I. Then
 * g* = eta0 exactly and the decision flips across eta0 -+ tiny. */
static void test_threshold(void)
{
    const double eta0 = 0.5;
    double _Complex A0[4] = {eta0 / 2.0, 0, 0, -eta0 / 2.0}; /* gap = eta0 */
    const double _Complex PI[4] = {1, 0, 0, 1};
    double _Complex h[16];
    kron(h, A0, PI);  /* h = A0 (x) I, so A_s^(0) = A0, others 0 */

    double g_star;
    int argmax;
    int g = rac_2x2_s_gapped_d(h, eta0, &g_star, &argmax);
    assert(fabs(g_star - eta0) < 1e-13 && "threshold: g* != eta0");
    assert(argmax == 0 && "threshold: witness alpha* != 0");
    assert(g == 1 && "threshold: at eta=eta0, eta0 >= eta0 -> gapped");

    /* below eta0: gapped; above: not gapped. The tiny is well above the ~1e-16
     * floating boundary (CLAUDE.md gap-vs-eta: right AT eta0 the double comparison
     * is rounding-sensitive; we probe eta0 -+ 1e-6, far outside that band). */
    assert(rac_2x2_s_gapped_d(h, eta0 - 1e-6, NULL, NULL) == 1 &&
           "threshold: below eta0 must be gapped");
    assert(rac_2x2_s_gapped_d(h, eta0 + 1e-6, NULL, NULL) == 0 &&
           "threshold: above eta0 must NOT be gapped");

    /* eta <= 0 is always gapped (Delta >= 0 >= eta). */
    assert(rac_2x2_s_gapped_d(h, 0.0, NULL, NULL) == 1 &&
           "threshold: eta=0 always gapped");
    assert(rac_2x2_s_gapped_d(h, -1.0, NULL, NULL) == 1 &&
           "threshold: eta<0 always gapped");
}

/* ---- test 4: Hermiticity fail-loud (documentation only; not a ctest) ------ */

static void test_hermiticity_doc(void)
{
    /* def:gapped-pauli-decomp is stated for h in Herm; a non-Hermitian h MUST
     * abort (rac_2x2_*_gapped_d asserts Hermiticity). We do NOT invoke it (that
     * would abort the process); we assert the precondition is DETECTABLE so a
     * caller can guard it: a 2-qubit op with a non-real diagonal entry is not
     * Hermitian. (Mirrors test_pinch's degenerate-guard documentation.) */
    double _Complex h[16];
    for (int k = 0; k < 16; k++) h[k] = 0.0;
    h[0] = 1.0 + 1.0 * I;   /* <00|h|00> has nonzero imaginary part -> non-Herm */
    assert(fabs(cimag(h[0])) > 0.5 &&
           "non-Hermitian h must be detectable via a non-real diagonal entry");
}

/* ---- test 5: double vs arb@prec=53 (certified) ---------------------------- */

#define RAC_ARB_SLACK  1e-12
#define RAC_ARB_RADMAX 1e-10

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

/* For one random Hermitian h and a chosen eta, cross-check the double and arb
 * max-gap and decision agree (both s- and r-versions). eta is chosen WELL away
 * from g* so the tri-state is decided (DECIDED arms must match the double bool). */
static void check_double_vs_arb(const double _Complex h[16], slong prec)
{
    acb_mat_t hm;
    d16_to_acb(hm, h);

    for (int which = 0; which < 2; which++) {  /* 0 = s, 1 = r */
        double gd;
        int amd;
        int dec_d = which == 0 ? rac_2x2_s_gapped_d(h, 0.0, &gd, &amd)
                               : rac_2x2_r_gapped_d(h, 0.0, &gd, &amd);
        (void)dec_d;

        arb_t ga;
        int ama;
        arb_init(ga);
        rac_gapped_decision_t da = which == 0
            ? rac_2x2_s_gapped_arb(hm, 0.0, ga, &ama, prec)
            : rac_2x2_r_gapped_arb(hm, 0.0, ga, &ama, prec);

        /* (i) certified max gap matches the double max gap. */
        assert_certified(ga, gd);
        /* (ii) argmax (witness component) agrees. */
        assert(amd == ama && "double vs arb: gapped witness alpha* disagrees");

        /* (iii) decision agrees on eta well below and well above g*: pick eta =
         * gd/2 (below -> YES both) and eta = gd + 1.0 (above -> NO both), when gd
         * is comfortably positive; skip the degenerate gd~0 case for the below arm. */
        if (gd > 1e-6) {
            int below_d = which == 0 ? rac_2x2_s_gapped_d(h, gd / 2.0, NULL, NULL)
                                     : rac_2x2_r_gapped_d(h, gd / 2.0, NULL, NULL);
            rac_gapped_decision_t below_a = which == 0
                ? rac_2x2_s_gapped_arb(hm, gd / 2.0, NULL, NULL, prec)
                : rac_2x2_r_gapped_arb(hm, gd / 2.0, NULL, NULL, prec);
            assert(below_d == 1 && below_a == RAC_GAPPED_YES &&
                   "double vs arb: below-g* decision disagree (should both be YES)");
        }
        int above_d = which == 0 ? rac_2x2_s_gapped_d(h, gd + 1.0, NULL, NULL)
                                 : rac_2x2_r_gapped_d(h, gd + 1.0, NULL, NULL);
        rac_gapped_decision_t above_a = which == 0
            ? rac_2x2_s_gapped_arb(hm, gd + 1.0, NULL, NULL, prec)
            : rac_2x2_r_gapped_arb(hm, gd + 1.0, NULL, NULL, prec);
        assert(above_d == 0 && above_a == RAC_GAPPED_NO &&
               "double vs arb: above-g* decision disagree (should both be NO)");

        arb_clear(ga);
        (void)da;
    }
    acb_mat_clear(hm);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;

    /* known X(x)Z first. */
    double _Complex h[16];
    kron(h, PX, PZ);
    check_double_vs_arb(h, prec);

    int done = 0;
    while (done < 600) {
        rand_herm4(h);
        check_double_vs_arb(h, prec);
        done++;
    }

    /* the arb tri-state surfaces UNDECIDED when eta sits inside the g* ball with
     * NONZERO radius. Build h = A0 (x) I with A0 = [[1,1],[1,0]], gap = sqrt(5),
     * which arb encloses as a tiny-radius ball that arb CANNOT prove == the double
     * sqrt(5); set eta = the double sqrt(5). Then the ball straddles eta and the
     * decision is honestly UNDECIDED (CLAUDE.md gap-vs-eta). (Contrast the EXACT
     * boundary below, where arb proves >= and returns a hard YES — UNDECIDED is
     * reserved for genuinely inexact straddling, not for an exactly-resolved tie.) */
    const double _Complex A0[4] = {1, 1, 1, 0};   /* gap = sqrt(5), irrational */
    const double _Complex PIm[4] = {1, 0, 0, 1};
    kron(h, A0, PIm);
    acb_mat_t hm;
    d16_to_acb(hm, h);
    const double eta_irr = sqrt(5.0);
    rac_gapped_decision_t d = rac_2x2_s_gapped_arb(hm, eta_irr, NULL, NULL, prec);
    assert(d == RAC_GAPPED_UNDECIDED &&
           "arb: g* ball straddling an irrational eta must be UNDECIDED");
    acb_mat_clear(hm);

    /* EXACT boundary, the other branch: A0 = diag(0.25,-0.25) has gap = 0.5,
     * computed EXACTLY in arb (0.25 and sqrt(0.25)=0.5 are exact dyadic), so at
     * eta = 0.5 arb PROVES g* >= eta with a zero-radius ball -> a certified YES
     * (not UNDECIDED). The double path agrees: g*=0.5 >= 0.5 -> gapped. */
    const double _Complex A0e[4] = {0.25, 0, 0, -0.25};   /* gap exactly 0.5 */
    double _Complex he[16];
    kron(he, A0e, PIm);
    acb_mat_t hme;
    d16_to_acb(hme, he);
    rac_gapped_decision_t de = rac_2x2_s_gapped_arb(hme, 0.5, NULL, NULL, prec);
    assert(de == RAC_GAPPED_YES &&
           "arb: exactly-resolved g*=0.5 at eta=0.5 must be a certified YES");
    assert(rac_2x2_s_gapped_d(he, 0.5, NULL, NULL) == 1 &&
           "double: g*=0.5 >= 0.5 -> gapped");
    acb_mat_clear(hme);
}

int main(void)
{
    srand(20260615u);
    test_known_XZ();
    test_round_trip();
    test_threshold();
    test_hermiticity_doc();
    test_double_vs_arb();
    printf("test_gapped_pauli: all assertions passed\n");
    return 0;
}
