/* test_snap.c — cross-checks for the SNAPPING operator S and its EXACT-EQUALITY
 * oracle, the snapping lemma (include/rac/rac_snap.h). Written BEFORE the impl
 * (TDD, CLAUDE.md Rule 7); every assertion checks a VALUE or a paper equality,
 * never mere "no crash" (Rule 5). The strongest checks (Rule 6):
 *
 *  (1) EXACT EQUALITY (the snapping-lemma oracle, main.tex:1333-1334):
 *      ||B - S(B)|| == Delta(B) to ~1e-12, on random Hermitian B. ||B - S(B)||
 *      uses the HERMITIAN op-norm rac_2x2_opnorm_herm_d (B - S(B) is Hermitian,
 *      eigenvalues (-Delta, 0); CLAUDE.md callout, contrast pinch); Delta(B) uses
 *      rac_2x2_gap_d. This is an EQUALITY, not an inequality (FINDINGS §A2). It is
 *      the oracle that REJECTS a midpoint snap (which would give Delta/2).
 *  (2) S(B) IS A MULTIPLE OF I: out[1]=out[2]=0, out[0]=out[3]=lambda_max(B);
 *      and [S(B), M] = 0 for an arbitrary M (S(B) commutes with EVERYTHING,
 *      main.tex:1322, the property pinch lacks).
 *  (3) DEGENERATE B (3*I, 2*I): Delta=0, S(B)=B, error 0, no abort (snapping uses
 *      only lambda_max, no eigenvector; def:snapping-operator note).
 *  (4) KNOWN CASES Z and X (main.tex Paulis): lambda_max=1, S=I, ||Z-I||=2,
 *      ||X-I||=2, each = Delta = 2.
 *  (5) DOUBLE vs ARB@prec=53: S(B) entrywise ~1e-12, plus the arb exact equality
 *      with CERTIFIED containment + tight radius (mirrors test_qubit2x2.c /
 *      test_pinch.c assert_certified, FIX #3).
 *
 * MUTATION NOTES (Rule 7). The exact-equality oracle (1) is mutation-proof: snap
 * to lambda_min instead of lambda_max -> ||B - S(B)|| = Delta still (||(0,Delta)||
 * vs ||(-Delta,0)|| both = Delta), so the SCALAR equality alone does NOT catch
 * lambda_min — but test (2)/(4) DO (out[0] would be lambda_min, not lambda_max).
 * Snap to the MIDPOINT (lmax+lmin)/2 gives ||B - S(B)|| = Delta/2 != Delta, which
 * test (1) REJECTS (guards FINDINGS §C2). Both mutations were confirmed RED.
 *
 * The non-Hermitian fail-loud assert (Rule 4) is the library's guard; per the
 * task it is NOT exercised as a failing ctest (an abort is intended behaviour).
 *
 * Compiled WITHOUT -DNDEBUG so assert() is live.
 */
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_snap.h"
#include "rac/rac_qubit2x2.h"

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random 2x2 Hermitian, row-major [A00,A01,A10,A11]. */
static void rand_herm(double _Complex A[4])
{
    double a = frand(), d = frand(), br = frand(), bi = frand();
    A[0] = a;            /* real diagonal */
    A[1] = br + bi * I;  /* A01 */
    A[2] = br - bi * I;  /* A10 = conj(A01) */
    A[3] = d;
}

/* a random GENERAL (non-Hermitian) 2x2 complex matrix, the arbitrary M with
 * which S(B) must commute. */
static void rand_general(double _Complex M[4])
{
    for (int k = 0; k < 4; k++) M[k] = frand() + frand() * I;
}

static double cnorm_diff4(const double _Complex P[4], const double _Complex Q[4])
{
    double m = 0.0;
    for (int k = 0; k < 4; k++) {
        double e = cabs(P[k] - Q[k]);
        if (e > m) m = e;
    }
    return m;
}

/* B - S(B) (row-major). */
static void sub4(double _Complex out[4], const double _Complex P[4],
                 const double _Complex Q[4])
{
    for (int k = 0; k < 4; k++) out[k] = P[k] - Q[k];
}

/* ---- test 1+2: the exact-equality oracle and the multiple-of-I property -- */

/* For one Hermitian B, assert the snapping-lemma equality and structure:
 *   ||B - S(B)|| == Delta(B)   (HERMITIAN op-norm, since B - S(B) is Hermitian),
 *   S(B) = lambda_max(B) I     (diagonal, off-diagonals 0),
 *   [S(B), M] = 0 for arbitrary M (commutes with everything). */
static void check_snap(const double _Complex B[4], const double _Complex M[4])
{
    double _Complex S[4], diff[4], C[4];
    double lmax = rac_2x2_snap_d(S, B);

    /* (2) S(B) is lambda_max(B) I: off-diagonals 0, diagonal = lambda_max. */
    double lmin_ref, lmax_ref;
    rac_2x2_herm_eig_d(B, &lmin_ref, &lmax_ref, NULL);
    assert(cabs(S[1]) < 1e-14 && cabs(S[2]) < 1e-14 &&
           "S(B) not diagonal (not a multiple of I)");
    assert(cabs(S[0] - lmax_ref) < 1e-13 && cabs(S[3] - lmax_ref) < 1e-13 &&
           "S(B) diagonal != lambda_max(B) (snapped to wrong eigenvalue?)");
    assert(fabs(lmax - lmax_ref) < 1e-13 &&
           "rac_2x2_snap_d return value != lambda_max(B)");

    /* (1) EXACT EQUALITY ||B - S(B)|| == Delta(B) (main.tex:1333-1334).
     * B - S(B) = B - lambda_max I is HERMITIAN (eigenvalues (-Delta,0)), so use
     * the Hermitian op-norm; Delta(B) via the gap. This rejects a midpoint snap. */
    sub4(diff, B, S);
    double lhs = rac_2x2_opnorm_herm_d(diff);   /* ||B - S(B)|| */
    double rhs = rac_2x2_gap_d(B);              /* Delta(B)     */
    assert(fabs(lhs - rhs) < 1e-12 &&
           "snapping lemma exact equality ||B-S(B)|| = Delta(B) violated");

    /* (2 cont.) [S(B), M] = 0: a multiple of I commutes with EVERYTHING. */
    rac_2x2_commutator_d(C, S, M);
    const double _Complex ZERO[4] = {0, 0, 0, 0};
    assert(cnorm_diff4(C, ZERO) < 1e-12 && "[S(B), M] != 0 (S(B) not central)");
}

static void test_exact_equality(void)
{
    for (int t = 0; t < 5000; t++) {
        double _Complex B[4], M[4];
        rand_herm(B);
        rand_general(M);
        check_snap(B, M);
    }
}

/* ---- test 3: degenerate B (Delta = 0) snaps to itself, no abort ---------- */

static void test_degenerate(void)
{
    /* B = 3 I: Delta = 0, lambda_max = 3, S(B) = 3 I = B, error 0. Snapping uses
     * only lambda_max (no eigenvector), so the degenerate path must NOT abort
     * (contrast pinch). */
    const double _Complex B3[4] = {3, 0, 0, 3};
    double _Complex S[4];
    double lmax = rac_2x2_snap_d(S, B3);
    assert(fabs(lmax - 3.0) < 1e-14 && "lambda_max(3I) != 3");
    assert(cnorm_diff4(S, B3) < 1e-14 && "S(3I) != 3I (degenerate snap)");
    assert(fabs(rac_2x2_gap_d(B3) - 0.0) < 1e-14 && "Delta(3I) != 0");
    double _Complex diff[4];
    sub4(diff, B3, S);
    assert(rac_2x2_opnorm_herm_d(diff) < 1e-14 && "||3I - S(3I)|| != 0");

    /* B = 2 I likewise. */
    const double _Complex B2[4] = {2, 0, 0, 2};
    lmax = rac_2x2_snap_d(S, B2);
    assert(fabs(lmax - 2.0) < 1e-14 && cnorm_diff4(S, B2) < 1e-14 &&
           "S(2I) != 2I");

    /* arb path on a degenerate B (acb_mat_eig_simple would ABORT here; the
     * closed-form lambda_max does not). */
    acb_mat_t Bm, Sm;
    acb_mat_init(Sm, 2, 2);
    rac_2x2_d_to_acb_mat(Bm, B3);
    rac_2x2_snap_arb(Sm, Bm, 53);
    /* S(3I) - 3I must contain 0 in every entry's ball. */
    acb_mat_sub(Sm, Sm, Bm, 53);
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            assert(acb_contains_zero(acb_mat_entry(Sm, i, j)) &&
                   "arb: S(3I) != 3I");
    acb_mat_clear(Bm); acb_mat_clear(Sm);
}

/* ---- test 4: known cases B = Z and B = X --------------------------------- */

static void test_known_cases(void)
{
    /* Z = diag(1,-1): lambda_max = 1, S(Z) = I; Z - I = diag(0,-2), Hermitian
     * op-norm 2 = Delta(Z). */
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex Iop[4] = {1, 0, 0, 1};
    double _Complex S[4], diff[4];
    double lmax = rac_2x2_snap_d(S, Z);
    assert(fabs(lmax - 1.0) < 1e-14 && "lambda_max(Z) != 1");
    assert(cnorm_diff4(S, Iop) < 1e-14 && "S(Z) != I");
    sub4(diff, Z, S);
    assert(fabs(rac_2x2_opnorm_herm_d(diff) - 2.0) < 1e-14 && "||Z - I|| != 2");
    assert(fabs(rac_2x2_gap_d(Z) - 2.0) < 1e-14 && "Delta(Z) != 2");

    /* X = [[0,1],[1,0]]: lambda_max = 1, S(X) = I; X - I = [[-1,1],[1,-1]],
     * eigenvalues (0, -2), Hermitian op-norm 2 = Delta(X). */
    const double _Complex X[4] = {0, 1, 1, 0};
    lmax = rac_2x2_snap_d(S, X);
    assert(fabs(lmax - 1.0) < 1e-14 && "lambda_max(X) != 1");
    assert(cnorm_diff4(S, Iop) < 1e-14 && "S(X) != I");
    sub4(diff, X, S);
    assert(fabs(rac_2x2_opnorm_herm_d(diff) - 2.0) < 1e-14 && "||X - I|| != 2");
    assert(fabs(rac_2x2_gap_d(X) - 2.0) < 1e-14 && "Delta(X) != 2");
}

/* ---- test 5: double vs arb@prec=53, certified ---------------------------- */

/* Hermitian op-norm of a 2x2 acb_mat M as a certified arb ball, via the frozen
 * rac_qubit2x2 arb API (max(|lambda_min|,|lambda_max|)). Used for ||B - S(B)||,
 * which is Hermitian. */
/* CERTIFIED containment (mirrors test_qubit2x2.c / test_pinch.c FIX #3): the
 * prec=53 double value lies in the arb ball WIDENED by a small slack (catches a
 * biased midpoint), AND the original ball radius is tight (rejects a junk-wide
 * ball). */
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

/* worst entrywise error between an acb_mat midpoint and a double row-major buf. */
static double acb_mat_vs_d_mid_err(const acb_mat_t M, const double _Complex D[4])
{
    double worst = 0.0;
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            double re = arf_get_d(arb_midref(acb_realref(acb_mat_entry(M, i, j))),
                                  ARF_RND_NEAR);
            double im = arf_get_d(arb_midref(acb_imagref(acb_mat_entry(M, i, j))),
                                  ARF_RND_NEAR);
            double e = cabs((re + im * I) - D[i * 2 + j]);
            if (e > worst) worst = e;
        }
    return worst;
}

static void check_double_vs_arb(const double _Complex B[4], slong prec)
{
    /* double path */
    double _Complex Sd[4], diff[4];
    rac_2x2_snap_d(Sd, B);
    sub4(diff, B, Sd);
    double lhs_d = rac_2x2_opnorm_herm_d(diff); /* ||B - S(B)|| */
    double rhs_d = rac_2x2_gap_d(B);            /* Delta(B)     */

    /* arb path */
    acb_mat_t Bm, Sm, Dm;
    acb_mat_init(Sm, 2, 2); acb_mat_init(Dm, 2, 2);
    rac_2x2_d_to_acb_mat(Bm, B);
    rac_2x2_snap_arb(Sm, Bm, prec);

    /* (i) entrywise S(B) agreement double vs arb. */
    assert(acb_mat_vs_d_mid_err(Sm, Sd) < 1e-12 &&
           "double vs arb: S(B) entries disagree");

    /* (ii) the arb exact equality, CERTIFIED. lhs = ||B - S(B)|| (Hermitian
     * op-norm), rhs = Delta(B); both double values must lie in tight arb balls
     * that overlap each other (the equality holds in arb). */
    acb_mat_sub(Dm, Bm, Sm, prec);          /* B - S(B) (Hermitian) */
    arb_t alhs, arhs;
    arb_init(alhs); arb_init(arhs);
    rac_2x2_opnorm_herm_arb(alhs, Dm, prec); /* ||B - S(B)|| */
    rac_2x2_gap_arb(arhs, Bm, prec);         /* Delta(B)     */

    assert_certified(alhs, lhs_d);
    assert_certified(arhs, rhs_d);
    assert(arb_overlaps(alhs, arhs) &&
           "arb: ||B-S(B)|| ball does not overlap Delta(B) ball");

    arb_clear(alhs); arb_clear(arhs);
    acb_mat_clear(Bm); acb_mat_clear(Sm); acb_mat_clear(Dm);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;

    /* known cases. */
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex X[4] = {0, 1, 1, 0};
    check_double_vs_arb(Z, prec);
    check_double_vs_arb(X, prec);

    for (int t = 0; t < 2000; t++) {
        double _Complex B[4];
        rand_herm(B);
        check_double_vs_arb(B, prec);
    }
}

int main(void)
{
    srand(20260615u);
    test_exact_equality();
    test_degenerate();
    test_known_cases();
    test_double_vs_arb();
    printf("test_snap: all assertions passed\n");
    return 0;
}
