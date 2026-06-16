/* test_transitivity_almost.c — cross-checks for ROBUST transitivity of
 * ALMOST-commutativity through a gapped qubit pivot, lem:transitivity-almost
 * (include/rac/rac_transitivity_almost.h, main.tex:1406-1422). Written BEFORE the
 * impl (TDD, CLAUDE.md Rule 7); every assertion checks a VALUE or a paper
 * (in)equality, never mere "no crash" (Rule 5). The strongest checks (Rule 6):
 *
 *  (1) BOUND CERTIFICATION AT THE HYPOTHESIS BOUNDARY (the central oracle). Build
 *      A,B,C Hermitian in a random eigenbasis with B GAPPED at Delta(B) just above
 *      xi (xi MACROSCOPIC, 0.1..1, >> sqrt(eps_mach) per FINDINGS §C7) and A,C
 *      carrying off-diagonal coupling EXACTLY at the boundary ||[A,B]|| = ||[B,C]||
 *      = eps. In B's eigenbasis a Hermitian A = [[a11,a12],[conj a12,a22]] has
 *      [A,B] anti-Hermitian with off-diagonal magnitude |a12|*Delta(B), so
 *      ||[A,B]|| = |a12|*Delta(B); choosing |a12| = eps/Delta(B) puts the hypothesis
 *      exactly AT eps. Assert ||[A,C]|| <= bound = (2eps/xi)(||A||+||C||+eps/xi)
 *      (main.tex:1409) AND track the EMPIRICAL max ratio ||[A,C]||/bound over many
 *      random + adversarial triples, asserting it never exceeds 1 (Rule 6). The
 *      bound is computed by the routine; ||[A,C]|| by the INDEPENDENT frozen
 *      rac_2x2_commutator_norm_d.
 *
 *  (2) SIMPLIFIED FORM (main.tex:1411). With ||A||,||C|| <= 1, xi >= eps > 0, assert
 *      ||[A,C]|| <= 4eps/xi + 2eps^2/xi^2 <= 6eps/xi, AND that the routine's general
 *      bound never exceeds 4eps/xi + 2eps^2/xi^2 when ||A||,||C|| <= 1 (the
 *      simplified bound is the general bound specialized to ||A||=||C||=1).
 *
 *  (3) eps = 0 REDUCTION (recovers the exact lem:transitivity, main.tex:1373). With
 *      ||[A,B]|| = ||[B,C]|| = 0 (A,C diagonal in B's gapped eigenbasis) the bound
 *      is 0 and ||[A,C]|| = 0: assert bound == 0 (exactly) and ||[A,C]|| <= 1e-12.
 *
 *  (4) PINCH WITNESS (thm:pinch, main.tex:1232,1414). For a gapped Hermitian B and
 *      any Hermitian X, ||X - P_B(X)|| == ||[X,B]||/Delta(B) EXACTLY (assert to a
 *      tol ~ DBL_EPSILON/Delta(B), FINDINGS §C7), and under ||[X,B]|| <= eps it is
 *      <= eps/xi. The routine's pinch-residual is the eps/xi quantity the bound is
 *      built from; this ties the bound to the proof.
 *
 *  (5) DOUBLE vs ARB@prec=53, CERTIFIED (CLAUDE.md primary cross-check). The bound
 *      and the pinch residual arb balls certify-contain the double values with a
 *      TIGHT radius (assert_certified: widened containment AND radius < ~1e-10),
 *      and the arb bound minus the certified ||[A,C]|| is provably >= 0 (the paper
 *      inequality certified). The pinch-residual ball can sit at ~0 (FINDINGS §C8,
 *      arb_sqrtpos): certified via a tight UPPER BOUND, not literal 0-containment.
 *
 *  (6) GAP / HYPOTHESIS DEATH ORACLES (fail-loud, Rule 4). FORK children that call
 *      rac_transitivity_almost_bound_d with (a) Delta(B) = xi (NOT > xi, the strict
 *      precondition main.tex:1407), (b) Delta(B) < xi, (c) ||[A,B]|| > eps; assert
 *      each SIGABRTs, and that a valid super-threshold triple does NOT. This turns
 *      the preconditions into process-death oracles.
 *
 * MUTATION (Rule 7, reported in the structured output): dropping the eps/xi
 * SELF-TERM (bound = (2eps/xi)(||A||+||C||), the FINDINGS §C4 trap) makes the
 * EXACT-FORMULA oracle in test (1) go RED (bound differs from the independently
 * recomputed (2eps/xi)(||A||+||C||+eps/xi) by 2(eps/xi)^2 >> tol), in BOTH the
 * double path and the arb path; restoring the eps/xi term -> GREEN. NOTE: the
 * reduced bound (2eps/xi)(||A||+||C||) is STILL a valid upper bound on ||[A,C]||
 * for any 2x2 Hermitian triple (||[A,C]||/reduced <= 0.90 over 20M adversarial
 * samples) — the self-term is genuine PROOF SLACK no 2x2 input forces — so a
 * "||[A,C]|| exceeds the reduced bound" oracle would NEVER fire and cannot be the
 * mutation witness; the exact-formula equality is the faithful bite.
 *
 * CONDITIONING GUARD (FINDINGS §C7). xi (hence Delta(B) > xi) is floored
 * MACROSCOPIC (>= 0.1) so the pinch-residual thm:pinch equality holds to ~half
 * machine precision and the arb radii are tight. eps is kept small relative to xi
 * so the boundary couplings |a12| = eps/Delta(B) are well within O(1) entries.
 *
 * Compiled WITHOUT -DNDEBUG so assert() is live.
 */
#include <assert.h>
#include <complex.h>
#include <float.h>
#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/wait.h>
#include <unistd.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_qubit2x2.h"
#include "rac/rac_pinch.h"
#include "rac/rac_transitivity_almost.h"
#include "rac_watchdog.h"   /* canonical fork+SIGALRM fail-loud watchdog (rac-a6m.2) */

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }
static double urand(void) { return (double)rand() / RAND_MAX; }   /* [0,1] */

/* ---- fixtures ------------------------------------------------------------- */

/* A random 2x2 unitary U = [[c, -conj(s) e^{i ph}],[s, conj(c) e^{i ph}]] built
 * from a Haar-ish angle/phase, row-major. Used to rotate diagonal operators built
 * in the pivot's eigenbasis into a GENERIC basis (the rotated-pivot case). */
static void rand_unitary(double _Complex U[4])
{
    double th = M_PI * urand();          /* [0, pi] */
    double ph1 = 2.0 * M_PI * urand();
    double ph2 = 2.0 * M_PI * urand();
    double c = cos(th), s = sin(th);
    U[0] = c * (cos(ph1) + sin(ph1) * I);
    U[1] = -s * (cos(ph2) + sin(ph2) * I);
    U[2] = s * (cos(ph2) - sin(ph2) * I);
    U[3] = c * (cos(ph1) - sin(ph1) * I);
}

/* out = U M U^dagger (conjugate a Hermitian 2x2 by U), all row-major. out distinct
 * from M. U M U^dagger is Hermitian in exact arithmetic, but the floating-point
 * products leave out[2] != conj(out[1]) and Im(diag) != 0 by ~1 ulp; the FROZEN arb
 * Hermiticity check (rac_2x2_d_to_acb_mat -> zero-radius balls -> acb_overlaps)
 * rejects that ulp-level asymmetry. So we EXACTLY symmetrize the rounded result
 * (out[2] := conj(out[1]), real diagonal): this is still a valid Hermitian operator
 * differing from the intended one by ~1 ulp, and every downstream quantity
 * (commutator norms, bound, residual) is recomputed from THIS symmetrized matrix,
 * so the test's anti-vacuity / boundary checks stay honest. */
static void conjugate(double _Complex out[4], const double _Complex U[4],
                      const double _Complex M[4])
{
    double _Complex Ud[4] = {conj(U[0]), conj(U[2]), conj(U[1]), conj(U[3])};
    double _Complex T[4];
    /* T = M U^dagger */
    T[0] = M[0]*Ud[0] + M[1]*Ud[2];
    T[1] = M[0]*Ud[1] + M[1]*Ud[3];
    T[2] = M[2]*Ud[0] + M[3]*Ud[2];
    T[3] = M[2]*Ud[1] + M[3]*Ud[3];
    /* out = U T */
    out[0] = U[0]*T[0] + U[1]*T[2];
    out[1] = U[0]*T[1] + U[1]*T[3];
    out[2] = U[2]*T[0] + U[3]*T[2];
    out[3] = U[2]*T[1] + U[3]*T[3];
    /* exact symmetrization (remove ulp-level non-Hermiticity). */
    out[0] = creal(out[0]);
    out[3] = creal(out[3]);
    out[2] = conj(out[1]);
}

/* Build a boundary triple: in a random eigenbasis, B is diagonal with gap Delta
 * (random midpoint), and A, C are Hermitian with diagonal entries O(1) and a
 * single off-diagonal coupling of magnitude |a12| = eps/Delta, |c12| = eps/Delta,
 * random phase. Thus in B's eigenbasis ||[A,B]|| = |a12|*Delta = eps EXACTLY (the
 * hypothesis boundary), same for ||[B,C]||. Then rotate all three by a random U so
 * the pivot is generic. Returns Delta(B). */
static double build_boundary_triple(double _Complex A[4], double _Complex B[4],
                                    double _Complex C[4], double eps, double Delta)
{
    double bmid = frand() * 2.0;
    double _Complex Bd[4] = {bmid + Delta / 2.0, 0, 0, bmid - Delta / 2.0};
    double aoff = eps / Delta, coff = eps / Delta;
    double pa = 2.0 * M_PI * urand(), pc = 2.0 * M_PI * urand();
    double _Complex a12 = aoff * (cos(pa) + sin(pa) * I);
    double _Complex c12 = coff * (cos(pc) + sin(pc) * I);
    double _Complex Ad[4] = {frand(), a12, conj(a12), frand()};
    double _Complex Cd[4] = {frand(), c12, conj(c12), frand()};
    double _Complex U[4];
    rand_unitary(U);
    conjugate(A, U, Ad);
    conjugate(B, U, Bd);
    conjugate(C, U, Cd);
    return rac_2x2_gap_d(B);
}

/* ---- test 1: bound certification at the hypothesis boundary -------------- */

static double g_max_ratio = 0.0;   /* empirical max ||[A,C]||/bound (Rule 6) */

static void test_bound_certification(void)
{
    int done = 0;
    while (done < 20000) {
        /* xi MACROSCOPIC (FINDINGS §C7); Delta(B) just above xi; eps << xi. */
        double xi = 0.1 + 0.9 * urand();                 /* [0.1, 1.0] */
        double Delta = xi * (1.0 + 1e-6 + 0.5 * urand()); /* just > xi */
        double eps = xi * (1e-4 + 0.3 * urand());         /* (0, ~0.3 xi) */
        double _Complex A[4], B[4], C[4];
        double dB = build_boundary_triple(A, B, C, eps, Delta);
        if (dB <= xi) continue;                           /* must satisfy Delta>xi */

        /* anti-vacuity: the hypotheses really hold AT the boundary (<= eps). */
        double cAB = rac_2x2_commutator_norm_d(A, B);
        double cBC = rac_2x2_commutator_norm_d(B, C);
        assert(cAB <= eps * (1.0 + 1e-9) &&
               "fixture: ||[A,B]|| > eps (boundary construction broken)");
        assert(cBC <= eps * (1.0 + 1e-9) &&
               "fixture: ||[B,C]|| > eps (boundary construction broken)");
        /* couplings are genuinely active (near the boundary, not trivially 0). */
        assert(cAB > 0.5 * eps && cBC > 0.5 * eps &&
               "fixture: hypotheses vacuously small (coupling inactive)");

        double bound = rac_transitivity_almost_bound_d(A, B, C, eps, xi);
        double lhs = rac_2x2_commutator_norm_d(A, C);     /* INDEPENDENT */
        assert(lhs <= bound + 1e-12 * (1.0 + bound) &&
               "lem:transitivity-almost: ||[A,C]|| > bound");
        double ratio = lhs / bound;
        if (ratio > g_max_ratio) g_max_ratio = ratio;

        /* EXACT-FORMULA oracle (the eps/xi SELF-TERM bite, Rule 7). The reduced
         * bound (2eps/xi)(||A||+||C||) is STILL a valid upper bound on ||[A,C]|| for
         * any 2x2 Hermitian triple (empirically ||[A,C]||/reduced <= 0.90 over 20M
         * adversarial samples; the self-term is genuine proof SLACK, not forced by
         * any input — see the docstring), so "||[A,C]|| > reduced bound" can NEVER
         * fire. The faithful bite is therefore that the routine reproduces the
         * paper's EXACT formula (main.tex:1409): recompute it INDEPENDENTLY from the
         * frozen op-norms and assert equality. Dropping the eps/xi self-term in the
         * routine makes `bound` differ from `bound_exact` by 2(eps/xi)^2 >> the
         * rounding floor here -> RED. */
        double nA = rac_2x2_opnorm_herm_d(A), nC = rac_2x2_opnorm_herm_d(C);
        double ex = eps / xi;
        double bound_exact = (2.0 * ex) * (nA + nC + ex);
        assert(fabs(bound - bound_exact) <= 1e-12 * (1.0 + bound_exact) &&
               "lem:transitivity-almost: bound != (2eps/xi)(||A||+||C||+eps/xi)");
        /* the self-term is genuinely LOAD-BEARING in magnitude here: 2(eps/xi)^2 is
         * well above the equality tolerance, so the equality above is a real check
         * of its presence (not satisfied to 1e-12 by the reduced formula). */
        double selfterm = 2.0 * ex * ex;
        assert(selfterm > 1e-9 &&
               "fixture: eps/xi self-term too small to bite the drop-term mutation");
        done++;
    }
    /* the EMPIRICAL constant does not exceed the paper's (Rule 6): ratio <= 1. */
    assert(g_max_ratio <= 1.0 &&
           "lem:transitivity-almost: empirical ||[A,C]||/bound exceeds 1");
    printf("  test_bound_certification: max ||[A,C]||/bound = %.4f (<= 1)\n",
           g_max_ratio);
}

/* ---- test 2: simplified form (main.tex:1411) ------------------------------ */

static void test_simplified_form(void)
{
    int done = 0;
    while (done < 10000) {
        double xi = 0.2 + 0.8 * urand();
        double eps = xi * (1e-3 + 0.9 * urand());   /* xi >= eps > 0 */
        if (eps > xi) continue;
        double Delta = xi * (1.0 + 1e-6 + 0.5 * urand());
        double _Complex A[4], B[4], C[4];
        double dB = build_boundary_triple(A, B, C, eps, Delta);
        if (dB <= xi) continue;
        /* scale A,C so ||A||,||C|| <= 1 (the simplified-form hypothesis). */
        double nA = rac_2x2_opnorm_herm_d(A), nC = rac_2x2_opnorm_herm_d(C);
        if (nA > 1.0) { for (int k = 0; k < 4; k++) A[k] /= nA; }
        if (nC > 1.0) { for (int k = 0; k < 4; k++) C[k] /= nC; }
        /* scaling A by 1/nA scales ||[A,B]|| by 1/nA <= 1, so still <= eps. */
        double cAB = rac_2x2_commutator_norm_d(A, B);
        double cBC = rac_2x2_commutator_norm_d(B, C);
        if (cAB > eps * (1.0 + 1e-9) || cBC > eps * (1.0 + 1e-9)) continue;

        double bound = rac_transitivity_almost_bound_d(A, B, C, eps, xi);
        double simp = 4.0 * eps / xi + 2.0 * eps * eps / (xi * xi);
        double six = 6.0 * eps / xi;
        double lhs = rac_2x2_commutator_norm_d(A, C);
        /* the simplified bound is the general bound at ||A||=||C||=1, so the general
         * bound (||A||,||C|| <= 1) does not exceed it; and 4eps/xi+2eps^2/xi^2 <=
         * 6eps/xi (since eps/xi <= 1); and ||[A,C]|| <= simp <= 6eps/xi. */
        assert(bound <= simp + 1e-12 * (1.0 + simp) &&
               "simplified form: general bound exceeds 4eps/xi+2eps^2/xi^2");
        assert(simp <= six + 1e-12 * (1.0 + six) &&
               "simplified form: 4eps/xi+2eps^2/xi^2 > 6eps/xi");
        assert(lhs <= simp + 1e-12 * (1.0 + simp) &&
               "simplified form: ||[A,C]|| > 4eps/xi+2eps^2/xi^2");
        assert(lhs <= six + 1e-12 * (1.0 + six) &&
               "simplified form: ||[A,C]|| > 6eps/xi");
        done++;
    }
}

/* ---- test 3: eps = 0 reduction (recovers exact lem:transitivity) ---------- */

static void test_eps_zero_reduction(void)
{
    for (int t = 0; t < 5000; t++) {
        double xi = 0.1 + 0.9 * urand();
        double Delta = xi * (1.0 + 1e-6 + 0.5 * urand());
        /* eps = 0: A, C diagonal in B's eigenbasis (no off-diagonal) -> commute
         * with B exactly. build_boundary_triple with eps=0 sets the couplings 0. */
        double _Complex A[4], B[4], C[4];
        double dB = build_boundary_triple(A, B, C, 0.0, Delta);
        if (dB <= xi) continue;
        double cAB = rac_2x2_commutator_norm_d(A, B);
        double cBC = rac_2x2_commutator_norm_d(B, C);
        assert(cAB <= 1e-13 && cBC <= 1e-13 &&
               "eps=0: [A,B]/[B,C] not ~0 (exact-commuting hypothesis)");

        double bound = rac_transitivity_almost_bound_d(A, B, C, 0.0, xi);
        assert(bound == 0.0 &&
               "eps=0: bound must be exactly 0 (recovers lem:transitivity)");
        /* A,C share B's unique eigenbasis -> [A,C] = 0 (the exact lemma). */
        double lhs = rac_2x2_commutator_norm_d(A, C);
        assert(lhs <= 1e-12 &&
               "eps=0: ||[A,C]|| not ~0 (lem:transitivity conclusion)");
    }
}

/* ---- test 4: pinch witness (thm:pinch, main.tex:1232,1414) ---------------- */

static void test_pinch_witness(void)
{
    for (int t = 0; t < 10000; t++) {
        double xi = 0.1 + 0.9 * urand();
        double Delta = xi * (1.0 + 0.5 * urand());
        double eps = xi * (1e-3 + 0.3 * urand());
        double _Complex A[4], B[4], C[4];
        double dB = build_boundary_triple(A, B, C, eps, Delta);
        if (dB <= xi) continue;

        /* thm:pinch EXACT equality: ||A - P_B(A)|| == ||[A,B]||/Delta(B). */
        double res = rac_transitivity_almost_pinch_residual_d(A, B);
        double cAB = rac_2x2_commutator_norm_d(A, B);
        double pinch_eq = cAB / dB;
        /* conditioning ~DBL_EPSILON/Delta(B) (FINDINGS §C7), Delta(B) > xi >= 0.1. */
        double tol = 1e-12 / dB + 1e-13;
        assert(fabs(res - pinch_eq) < tol &&
               "pinch witness: ||A-P_B(A)|| != ||[A,B]||/Delta(B) (thm:pinch)");
        /* under ||[A,B]|| <= eps and Delta(B) > xi: residual <= eps/xi. */
        assert(res <= eps / xi + tol &&
               "pinch witness: ||A-P_B(A)|| > eps/xi (the bound's building block)");

        /* NON-VACUITY: the residual is genuinely active (couplings at boundary). */
        assert(res > 1e-14 &&
               "pinch witness: residual vacuously zero (coupling inactive)");
    }
}

/* ---- test 5: double vs arb@prec=53, certified ---------------------------- */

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

/* ||[A,C]|| as a certified arb ball on Hermitian A,C: [A,C] anti-Hermitian, so
 * i[A,C] Hermitian and ||[A,C]|| = ||i[A,C]||; use the frozen Hermitian op-norm
 * (no arb_sqrt of a near-zero ball here since A,C generically don't commute). */
static void acb_commutator_norm_herm(arb_t out, const acb_mat_t A,
                                     const acb_mat_t C, slong prec)
{
    acb_mat_t AC, CA, K, iK;
    acb_mat_init(AC, 2, 2); acb_mat_init(CA, 2, 2);
    acb_mat_init(K, 2, 2); acb_mat_init(iK, 2, 2);
    acb_mat_mul(AC, A, C, prec);
    acb_mat_mul(CA, C, A, prec);
    acb_mat_sub(K, AC, CA, prec);            /* [A,C] (anti-Hermitian) */
    acb_t im;
    acb_init(im); acb_onei(im);
    acb_mat_scalar_mul_acb(iK, K, im, prec); /* i[A,C] (Hermitian) */
    rac_2x2_opnorm_herm_arb(out, iK, prec);
    acb_clear(im);
    acb_mat_clear(AC); acb_mat_clear(CA); acb_mat_clear(K); acb_mat_clear(iK);
}

static void check_double_vs_arb(const double _Complex A[4],
                                const double _Complex B[4],
                                const double _Complex C[4],
                                double eps, double xi, slong prec)
{
    double bound_d = rac_transitivity_almost_bound_d(A, B, C, eps, xi);
    double pres_d = rac_transitivity_almost_pinch_residual_d(A, B);

    acb_mat_t Am, Bm, Cm;
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    rac_2x2_d_to_acb_mat(Cm, C);
    arb_t epsa, xia, abound, apres, alhs, slack;
    arb_init(epsa); arb_init(xia); arb_init(abound);
    arb_init(apres); arb_init(alhs); arb_init(slack);
    arb_set_d(epsa, eps);
    arb_set_d(xia, xi);

    /* (a) the arb bound certify-contains the double bound, tight radius. */
    rac_transitivity_almost_bound_arb(abound, Am, Bm, Cm, epsa, xia, prec);
    assert_certified(abound, bound_d);

    /* (b) CERTIFY the paper inequality bound - ||[A,C]|| >= 0 (arb lower bound). */
    acb_commutator_norm_herm(alhs, Am, Cm, prec);
    arb_sub(slack, abound, alhs, prec);
    assert(arb_is_nonnegative(slack) &&
           "arb: bound - ||[A,C]|| has a negative lower bound (inequality unproven)");

    /* (c) the pinch residual: arb certify-contains the double value, tight radius.
     * The residual can sit at ~0 only when A commutes with B; in the boundary
     * fixtures it is genuinely positive, so plain assert_certified applies. */
    rac_transitivity_almost_pinch_residual_arb(apres, Am, Bm, prec);
    assert_certified(apres, pres_d);

    arb_clear(epsa); arb_clear(xia); arb_clear(abound);
    arb_clear(apres); arb_clear(alhs); arb_clear(slack);
    acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Cm);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    int done = 0;
    while (done < 1500) {
        double xi = 0.1 + 0.9 * urand();
        double Delta = xi * (1.0 + 1e-3 + 0.5 * urand());
        double eps = xi * (1e-3 + 0.3 * urand());
        double _Complex A[4], B[4], C[4];
        double dB = build_boundary_triple(A, B, C, eps, Delta);
        if (dB <= xi) continue;
        check_double_vs_arb(A, B, C, eps, xi, prec);
        done++;
    }
}

/* ---- test 6: precondition death oracles (fail-loud, Rule 4) --------------- */
/* Migrated from the bare fork()+waitpid `bound_aborts` (no timeout) to the
 * canonical rac_watchdog_assert_failloud (tests/rac_watchdog.{c,h}, bead
 * rac-a6m.2): a child that HANGS is now SIGKILLed and reported at the 20s
 * watchdog (was left to the CMake 120s kill), a silent exit-0 (guard did NOT
 * fire) is now a failure, and a needle pins the abort REASON — the gap assert
 * (rac_transitivity_almost.c:62) vs the commutation assert (line 74), which a
 * bare SIGABRT-only check could not distinguish.
 *
 * The watchdog signature is void(*)(void), so each abort case is a no-arg child
 * with its own fixture. B = diag(0.4,-0.4) has Delta(B) = 0.8; A, C diagonal ->
 * commute with B and each other, so ONLY the gap/eps preconditions can trip. */

/* gap-assert needle (rac_transitivity_almost.c:62) and commutation-assert needle
 * (line 74); substrings of the assert string literals (assert() stringizes the
 * whole `expr && "msg"`). The two needles are DISJOINT so each pins its own
 * assert, not just "some abort happened". */
#define ALMOST_GAP_NEEDLE  "Delta(B) <= xi"
#define ALMOST_COMM_NEEDLE "||[A,B]|| > eps"

/* (a) Delta(B) = xi EXACTLY (NOT strictly >, main.tex:1407): must abort on gap. */
static void bound_child_gap_eq(void)
{
    const double _Complex A[4] = {0.5, 0, 0, -0.3};
    const double _Complex C[4] = {0.2, 0, 0, 0.7};
    const double _Complex B[4] = {0.4, 0, 0, -0.4};   /* Delta = 0.8 = xi */
    (void)rac_transitivity_almost_bound_d(A, B, C, 1e-3, 0.8);
}
/* (b) Delta(B) < xi: must abort on gap. */
static void bound_child_gap_lt(void)
{
    const double _Complex A[4] = {0.5, 0, 0, -0.3};
    const double _Complex C[4] = {0.2, 0, 0, 0.7};
    const double _Complex B[4] = {0.4, 0, 0, -0.4};   /* Delta = 0.8 < xi = 0.9 */
    (void)rac_transitivity_almost_bound_d(A, B, C, 1e-3, 0.9);
}
/* (c) ||[A,B]|| = 0.1 > eps with the gap fine (xi = 0.1 < 0.8): the COMMUTATION
 * assert is the cause. In B's eigenbasis |a12| = 0.1/Delta(B) gives ||[A,B]|| = 0.1. */
static void bound_child_comm(void)
{
    double off = 0.1 / 0.8;
    const double _Complex Abad[4] = {0.5, off, off, -0.3};
    const double _Complex C[4] = {0.2, 0, 0, 0.7};
    const double _Complex B[4] = {0.4, 0, 0, -0.4};
    (void)rac_transitivity_almost_bound_d(Abad, B, C, 1e-3, 0.1);
}
/* (d) a VALID super-threshold triple: must NOT abort (boundary branch live). */
static void bound_child_valid(void)
{
    const double _Complex A[4] = {0.5, 0, 0, -0.3};
    const double _Complex C[4] = {0.2, 0, 0, 0.7};
    const double _Complex B[4] = {0.4, 0, 0, -0.4};   /* Delta = 0.8 > xi = 0.1 */
    (void)rac_transitivity_almost_bound_d(A, B, C, 1e-3, 0.1);
}

static void test_precondition_aborts(void)
{
    /* fixture sanity (parent-side, so a future gap/coupling change is caught here). */
    const double _Complex B[4] = {0.4, 0, 0, -0.4};
    assert(fabs(rac_2x2_gap_d(B) - 0.8) < 1e-13);
    double off = 0.1 / 0.8;
    const double _Complex Abad[4] = {0.5, off, off, -0.3};
    assert(fabs(rac_2x2_commutator_norm_d(Abad, B) - 0.1) < 1e-12 &&
           "fixture (c): ||[Abad,B]|| must be 0.1");

    /* the gap precondition is LOAD-BEARING: abort by SIGABRT with the gap needle. */
    rac_watchdog_assert_failloud(bound_child_gap_eq, 20,
                                 "almost gap: Delta(B) = xi (not strictly >)",
                                 ALMOST_GAP_NEEDLE);
    rac_watchdog_assert_failloud(bound_child_gap_lt, 20,
                                 "almost gap: Delta(B) < xi", ALMOST_GAP_NEEDLE);
    /* the commutation precondition is LOAD-BEARING: abort with the COMMUTATION
     * needle (distinct from the gap needle, so this pins the right assert). */
    rac_watchdog_assert_failloud(bound_child_comm, 20,
                                 "almost commutation: ||[A,B]|| > eps",
                                 ALMOST_COMM_NEEDLE);

    /* (d) a VALID super-threshold triple does NOT abort (boundary branch live).
     * Run under the SAME watchdog and require a CLEAN exit-0. */
    int st = 0;
    char err[256];
    int finished = rac_watchdog_run(bound_child_valid, 20, 1, &st, err, sizeof err);
    assert(finished && "valid triple HUNG past 20s watchdog");
    assert(WIFEXITED(st) && WEXITSTATUS(st) == 0 &&
           "valid triple: must NOT abort (Delta(B)=0.8 > xi=0.1, hypotheses hold)");
}

int main(void)
{
    srand(20260615u);
    test_bound_certification();
    test_simplified_form();
    test_eps_zero_reduction();
    test_pinch_witness();
    test_double_vs_arb();
    test_precondition_aborts();
    printf("test_transitivity_almost: all assertions passed\n");
    return 0;
}
