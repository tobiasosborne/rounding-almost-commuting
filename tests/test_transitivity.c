/* test_transitivity.c — cross-checks for TRANSITIVITY OF COMMUTATIVITY through a
 * gapped qubit pivot, lem:transitivity (include/rac/rac_transitivity.h,
 * main.tex:1373-1396). Written BEFORE the impl (TDD, CLAUDE.md Rule 7); every
 * assertion checks a VALUE or a paper (in)equality, never mere "no crash"
 * (Rule 5). The strongest checks (Rule 6):
 *
 *  (1) CONSTRUCTED COMMUTING TRIPLE (the central oracle, the lemma's conclusion).
 *      Build a random rank-1 projector Pi0 and random real eigenvalues, then
 *        A = a1 Pi0 + a2 (I-Pi0),  B = b1 Pi0 + b2 (I-Pi0),  C = c1 Pi0 + c2 (I-Pi0)
 *      with b1 != b2 (B GAPPED — floor |b1-b2| >> sqrt(eps) per FINDINGS §C7). By
 *      construction [A,B]=[B,C]=0 (common eigenbasis), so the lemma's hypotheses
 *      hold and it asserts [A,C]=0. Assert the returned residual ||[A,C]|| <= 1e-12
 *      (the theorem's conclusion, main.tex:1376). NON-VACUITY (Rule 5/6): we do NOT
 *      merely assert res < 1e-12 — that near-zero upper bound is satisfied by a
 *      degenerate `return 0.0` or by a swap returning the hypothesis quantity
 *      ||[A,B]|| (also ~0). We additionally TIE res to the SPECIFIC (A,C) inputs by
 *      asserting res == rac_2x2_commutator_norm_d(A,C) (the frozen primitive,
 *      independent of the routine) to ~1e-14. Also assert the WITNESS reconstructs
 *      A and C in B's unique eigenbasis (main.tex:1383,1389).
 *
 *  (1b) NONZERO-RESIDUAL ORACLE (kills `return 0.0` and the ||[A,B]|| swap). With a
 *      gapped pivot B = Z (Delta = 2) and a tiny off-diagonal coupling e = 1e-10 in
 *      A, C, the hypotheses hold ONLY APPROXIMATELY: ||[A,B]|| = ||[B,C]|| = 2e-10
 *      (just under ctol = 1e-9*max(1,||.||||.||), so the routine does NOT abort) yet
 *      the conclusion residual ||[A,C]|| = 5e-10 is GENUINELY NONZERO, > 1e-14, AND
 *      DISTINCT from the hypothesis quantity 2e-10. This is faithful to the robust
 *      lem:transitivity-almost (main.tex:1406): approximately-commuting hypotheses
 *      force a bounded-but-nonzero conclusion. Assert res == ||[A,C]|| = 5e-10:
 *      `return 0.0` returns 0 (off by 5e-10), the ||[A,B]|| swap returns 2e-10 (off
 *      by 3e-10) — BOTH fail the ~1e-14 equality, while the honest routine passes.
 *      Mirror in arb: the certified ball is centered on 5e-10 with radius ~5e-25.
 *
 *  (1c) GAP-PRECONDITION DEATH ORACLE (the ESSENTIAL hypothesis, main.tex:1382). The
 *      routine ABORTS (SIGABRT, fail-loud Rule 4) on a degenerate / sub-threshold
 *      pivot, so it cannot be called inline. We FORK a child that calls
 *      rac_transitivity_residual_d with (a) B = I (Delta = 0, the footnote
 *      counterexample), (b) B with Delta = 5e-8 < RAC_TRANS_GAP_TOL = 1e-7, and
 *      assert WIFSIGNALED && WTERMSIG == SIGABRT (the gap assert fires). We assert
 *      the child does NOT abort for (c) B with Delta = 2e-7 > tol (a near-threshold
 *      gapped pivot, the boundary branch). This turns the gap precondition
 *      (rac_transitivity.c:55) into a process-death oracle: weakening it to accept
 *      any B turns (a),(b) GREEN -> test FAILS, catching the mutation.
 *
 *  (2) COUNTEREXAMPLE / NON-VACUITY (the footnote, main.tex:1382 — load-bearing).
 *      B = I (Delta = 0), A = X, C = Z: [A,B]=[B,C]=0 (B commutes with everything)
 *      yet [A,C] = [X,Z] != 0 (||[X,Z]|| = 2). The lemma is FALSE here BECAUSE the
 *      gap precondition fails. We do NOT invoke the residual (it asserts Delta(B) >
 *      tol and would abort the process); we assert the precondition is DETECTABLE
 *      (Delta(I) == 0 < tol) so a caller rejects it (mirrors test_pinch.c
 *      test_degenerate_doc / test_simdiag.c test_noncommuting_doc), AND we assert
 *      the conclusion really fails (||[X,Z]|| = 2 != 0) so the hypothesis is not
 *      vacuous — the gap is what makes the implication true.
 *
 *  (3) DOUBLE vs ARB@prec=53 (CLAUDE.md primary cross-check). The residual
 *      ||[A,C]|| arb ball certify-contains the double value with a TIGHT radius
 *      (assert_certified, mirroring test_pinch.c / test_simdiag.c), and its
 *      certified UPPER BOUND is ~0 (the conclusion [A,C]=0, CERTIFIED — a norm is
 *      >= 0, so its enclosure of a zero value sits just above 0, hence we certify a
 *      tight upper bound, not literal containment of 0). The gap precondition
 *      Delta(B) > tol is checked in BOTH paths via the residual returning.
 *
 * CONDITIONING GUARD (FINDINGS §C7; same root cause as test_simdiag.c). The
 * fixtures floor B's gap (the pivot whose eigenprojector diagonalizes A and C)
 * above 2e-2. This is NOT seed-masking: the simdiag witness reconstruction error
 * and the arb residual radius both scale ~DBL_EPSILON/Delta(B), so the fixed
 * absolute tolerances (1e-12 reconstruction, RADMAX=1e-10) are honest bounds only
 * when Delta(B) is bounded below. The near-degenerate regime's BOUNDARY (Delta(B)
 * exactly 0) is exercised by the counterexample fixture (B = I).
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
#include "rac/rac_transitivity.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* ---- fixtures (mirror test_simdiag.c) ------------------------------------- */

/* random rank-1 projector Pi0 = |v><v| onto a unit vector v in C^2, row-major. */
static void rand_projector(double _Complex Pi0[4])
{
    double t = M_PI * (frand() + 1.0);    /* (0, 2pi) */
    double ph = M_PI * (frand() + 1.0);
    double _Complex v0 = cos(t);
    double _Complex v1 = sin(t) * (cos(ph) + sin(ph) * I);
    Pi0[0] = v0 * conj(v0);
    Pi0[1] = v0 * conj(v1);
    Pi0[2] = v1 * conj(v0);
    Pi0[3] = v1 * conj(v1);
}

/* M = c1 Pi0 + c2 (I - Pi0), row-major (spectral build, eigenpair on Pi0). */
static void spectral_build(double _Complex M[4], double c1, double c2,
                           const double _Complex Pi0[4])
{
    for (int k = 0; k < 4; k++) {
        double _Complex ipi = (k == 0 || k == 3) ? 1.0 - Pi0[k] : -Pi0[k];
        M[k] = c1 * Pi0[k] + c2 * ipi;
    }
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

/* ---- test 1: constructed commuting triple (the lemma's conclusion) -------- */

static void test_constructed_triple(void)
{
    int done = 0;
    while (done < 5000) {
        double _Complex Pi0[4], A[4], B[4], C[4];
        rand_projector(Pi0);
        double a1 = frand() * 3.0, a2 = frand() * 3.0;
        double c1 = frand() * 3.0, c2 = frand() * 3.0;
        /* B GAPPED: floor |b1-b2| = Delta(B) >> sqrt(eps) (FINDINGS §C7). Draw a
         * gap >= 0.5 with a random sign so B's lambda_min projector is sometimes
         * Pi0, sometimes I-Pi0 (exercises the ordering caveat). */
        double bmid = frand() * 2.0;
        double bgap = 0.5 + 2.5 * ((double)rand() / RAND_MAX); /* [0.5, 3.0) */
        double b1 = bmid + bgap / 2.0, b2 = bmid - bgap / 2.0;
        spectral_build(A, a1, a2, Pi0);
        spectral_build(B, b1, b2, Pi0);
        spectral_build(C, c1, c2, Pi0);
        if (rac_2x2_gap_d(B) <= 2e-2) continue;   /* conditioning floor */

        /* anti-vacuity: the hypotheses really hold (else the lemma is vacuous). */
        assert(rac_2x2_commutator_norm_d(A, B) < 1e-12 &&
               "fixture: [A,B] != 0 (triple must satisfy the hypothesis)");
        assert(rac_2x2_commutator_norm_d(B, C) < 1e-12 &&
               "fixture: [B,C] != 0 (triple must satisfy the hypothesis)");

        /* the lemma's conclusion: [A,C] = 0. */
        double res = rac_transitivity_residual_d(A, B, C);
        assert(res < 1e-12 &&
               "lem:transitivity: ||[A,C]|| not ~0 under the hypotheses");

        /* NON-VACUITY (Rule 5/6): tie res to the SPECIFIC (A,C) via the FROZEN
         * primitive, independent of the routine. This catches `return 0.0` and the
         * ||[A,B]|| swap: both differ from rac_2x2_commutator_norm_d(A,C) here (in
         * test (1b) by 5e-10/3e-10; here by the rounding floor, so equality to
         * ~1e-14 is the binding check that res is the (A,C) commutator, not a
         * hard-coded zero or a wrong pair). */
        double res_indep = rac_2x2_commutator_norm_d(A, C);
        assert(fabs(res - res_indep) < 1e-14 &&
               "lem:transitivity: residual != independent ||[A,C]|| (wrong/trivial impl)");

        /* witness: A,C reconstruct in B's unique eigenbasis (main.tex:1383,1389). */
        double _Complex Pi[4], iPi[4], Arec[4], Crec[4];
        double wa1, wa2, wc1, wc2;
        double res2 = rac_transitivity_witness_d(A, B, C, Pi, &wa1, &wa2,
                                                 &wc1, &wc2);
        assert(fabs(res2 - res) < 1e-14 &&
               "witness residual must match residual_d");
        for (int k = 0; k < 4; k++)
            iPi[k] = (k == 0 || k == 3) ? 1.0 - Pi[k] : -Pi[k];
        for (int k = 0; k < 4; k++) {
            Arec[k] = wa1 * Pi[k] + wa2 * iPi[k];
            Crec[k] = wc1 * Pi[k] + wc2 * iPi[k];
        }
        assert(cnorm_diff4(Arec, A) < 1e-12 &&
               "witness: A != a1 Pi + a2 (I-Pi) in B's eigenbasis");
        assert(cnorm_diff4(Crec, C) < 1e-12 &&
               "witness: C != c1 Pi + c2 (I-Pi) in B's eigenbasis");
        done++;
    }
}

/* ---- test 2: counterexample / non-vacuity (the footnote, main.tex:1382) --- */

static void test_degenerate_pivot_doc(void)
{
    /* B = I (Delta(B) = 0, B propto identity) is the footnote counterexample: any
     * two non-commuting A, C give [A,B]=[B,C]=0 yet [A,C] != 0, so the implication
     * FAILS. The gap precondition is what makes the lemma true; rac_transitivity_*
     * assert Delta(B) > RAC_TRANS_GAP_TOL and MUST abort here. We do NOT invoke
     * them (that aborts the process); we assert the precondition is DETECTABLE so a
     * caller can guard it (mirrors test_pinch.c test_degenerate_doc). */
    const double _Complex Ieye[4] = {1, 0, 0, 1};
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex Z[4] = {1, 0, 0, -1};

    /* the gap precondition is violated and DETECTABLE: Delta(I) = 0 < tol. */
    assert(rac_2x2_gap_d(Ieye) == 0.0 &&
           "degenerate pivot B = I must be detectable via Delta(B) == 0");
    assert(rac_2x2_gap_d(Ieye) <= RAC_TRANS_GAP_TOL &&
           "Delta(B) must be below the gap precondition tol");

    /* the hypotheses DO hold (B = I commutes with everything). */
    assert(rac_2x2_commutator_norm_d(X, Ieye) < 1e-13 && "[X,I] must be 0");
    assert(rac_2x2_commutator_norm_d(Ieye, Z) < 1e-13 && "[I,Z] must be 0");

    /* yet the CONCLUSION fails: ||[X,Z]|| = 2 != 0. This is WHY the gap is
     * essential: drop Delta(B) > 0 and the lemma is false. (Non-vacuity: the
     * residual the lemma claims is 0 is actually 2 in this gap-violating case.) */
    double bad = rac_2x2_commutator_norm_d(X, Z);
    assert(fabs(bad - 2.0) < 1e-13 &&
           "footnote: ||[X,Z]|| = 2 (the implication fails when Delta(B)=0)");
}

/* ---- test 2b: nonzero-residual oracle (kills return-0.0 and the [A,B] swap) - */

/* The non-vacuity load-bearing fixture (docstring (1b)). Gapped pivot B = Z, tiny
 * off-diagonal coupling e: the hypotheses hold only APPROXIMATELY and the
 * conclusion residual ||[A,C]|| is GENUINELY NONZERO, > 1e-14, and DISTINCT from
 * the hypothesis quantity ||[A,B]||. So res == rac_2x2_commutator_norm_d(A,C)
 * (to ~1e-14) is a binding value oracle: a hard-coded 0 or a swapped ||[A,B]||
 * return is FAR (5e-10 / 3e-10) from the independent ||[A,C]|| and goes RED. */
static void test_nonzero_residual(void)
{
    const double e = 1e-10;                       /* keeps ||[A,B]||,||[B,C]|| < ctol */
    const double _Complex B[4] = {1, 0, 0, -1};   /* Z, Delta(B) = 2 (gapped) */
    const double _Complex A[4] = {2, e, e, -1};
    const double _Complex C[4] = {3, e, e, 5};

    /* the hypotheses hold to 2e-10 (under ctol = 1e-9*max(1,||.||||.||)), so the
     * routine does NOT abort; the residual is the genuine ||[A,C]|| = 5e-10. */
    double cAB = rac_2x2_commutator_norm_d(A, B);
    double cBC = rac_2x2_commutator_norm_d(B, C);
    double cAC = rac_2x2_commutator_norm_d(A, C);
    assert(fabs(cAB - 2e-10) < 1e-13 && fabs(cBC - 2e-10) < 1e-13 &&
           "fixture (1b): ||[A,B]||=||[B,C]||=2e-10 (just under ctol)");
    assert(fabs(cAC - 5e-10) < 1e-13 && cAC > 1e-14 &&
           "fixture (1b): ||[A,C]||=5e-10 (nonzero, distinct from 2e-10)");

    /* the binding oracle: res equals the SPECIFIC (A,C) commutator, not 0, not the
     * ||[A,B]|| swap. Difference from either wrong value is >= 3e-10 >> 1e-14. */
    double res = rac_transitivity_residual_d(A, B, C);
    assert(fabs(res - cAC) < 1e-14 &&
           "lem:transitivity: residual != ||[A,C]|| (return-0.0 / [A,B]-swap impl)");
    assert(fabs(res - 0.0) > 1e-14 && fabs(res - cAB) > 1e-14 &&
           "non-vacuity: res must differ from a trivial 0 and from ||[A,B]|| here");

    /* arb mirror: the certified ball is centered on the independent ||[A,C]||
     * (~5e-10) with a tight radius (~5e-25), not a junk-wide or zero-centered ball. */
    acb_mat_t Am, Bm, Cm;
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    rac_2x2_d_to_acb_mat(Cm, C);
    arb_t res_a;
    arb_init(res_a);
    rac_transitivity_residual_arb(res_a, Am, Bm, Cm, 53);
    arf_t y;
    arf_init(y);
    arf_set_d(y, cAC);
    assert(arb_contains_arf(res_a, y) &&
           "arb (1b): certified ball does not contain the independent ||[A,C]||");
    double rad = mag_get_d(arb_radref(res_a));
    assert(rad < 1e-20 &&
           "arb (1b): ball radius too wide (not a tight enclosure of 5e-10)");
    arf_clear(y);
    arb_clear(res_a);
    acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Cm);
}

/* ---- test 2c: gap-precondition death oracle (the ESSENTIAL hypothesis) ----- */

/* Fork a child that calls rac_transitivity_residual_d(A,B,C); return 1 iff the
 * child died by SIGABRT (the fail-loud gap/commutation assert fired). The child
 * silences stderr so the abort message does not clutter the test log. */
static int residual_aborts(const double _Complex A[4], const double _Complex B[4],
                           const double _Complex C[4])
{
    fflush(NULL);
    pid_t pid = fork();
    assert(pid >= 0 && "fork failed");
    if (pid == 0) {
        if (!freopen("/dev/null", "w", stderr)) _exit(2);
        (void)rac_transitivity_residual_d(A, B, C);
        _exit(0);                                 /* returned -> did NOT abort */
    }
    int st;
    assert(waitpid(pid, &st, 0) == pid && "waitpid failed");
    return WIFSIGNALED(st) && WTERMSIG(st) == SIGABRT;
}

static void test_gap_precondition_aborts(void)
{
    /* A, C exactly diagonal in the pivot's eigenbasis (commute with any diagonal B
     * and with each other), so the ONLY precondition a sub-threshold pivot trips is
     * the gap assert (rac_transitivity.c:55) — isolating it as the death cause. */
    const double _Complex A[4] = {2, 0, 0, -1};
    const double _Complex C[4] = {3, 0, 0, 5};
    const double _Complex Ieye[4] = {1, 0, 0, 1};            /* Delta = 0 (footnote) */
    const double _Complex Bsub[4] = {2.5e-8, 0, 0, -2.5e-8}; /* Delta = 5e-8 < 1e-7 */
    const double _Complex Bok[4] = {1e-7, 0, 0, -1e-7};      /* Delta = 2e-7 > 1e-7 */

    /* sanity on the gaps (so a future RAC_TRANS_GAP_TOL change is caught here too). */
    assert(rac_2x2_gap_d(Ieye) == 0.0 && rac_2x2_gap_d(Ieye) < RAC_TRANS_GAP_TOL);
    assert(fabs(rac_2x2_gap_d(Bsub) - 5e-8) < 1e-12 &&
           rac_2x2_gap_d(Bsub) < RAC_TRANS_GAP_TOL && "Bsub gap must be sub-threshold");
    assert(fabs(rac_2x2_gap_d(Bok) - 2e-7) < 1e-12 &&
           rac_2x2_gap_d(Bok) > RAC_TRANS_GAP_TOL && "Bok gap must be super-threshold");

    /* the gap precondition is LOAD-BEARING: the routine MUST abort below tol. */
    assert(residual_aborts(A, Ieye, C) &&
           "gap precondition: residual must SIGABRT on B = I (Delta = 0)");
    assert(residual_aborts(A, Bsub, C) &&
           "gap precondition: residual must SIGABRT on Delta(B) = 5e-8 < tol");

    /* and it must NOT abort just above the threshold (the boundary branch is live,
     * not a blanket reject — so weakening the assert is detectably wrong on BOTH
     * sides: accept-any -> (Ieye,Bsub) stop aborting; reject-any -> (Bok) aborts). */
    assert(!residual_aborts(A, Bok, C) &&
           "gap precondition: residual must NOT abort on Delta(B) = 2e-7 > tol");
}

/* ---- test 3: double vs arb@prec=53, certified ----------------------------- */

#define RAC_ARB_SLACK  1e-12
#define RAC_ARB_RADMAX 1e-10

/* CERTIFIED containment (mirrors test_pinch.c / test_simdiag.c assert_certified):
 * the prec=53 double value lies in the arb ball WIDENED by a small slack, AND the
 * original ball radius is tight (rejects a junk-wide ball). */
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

static void check_double_vs_arb(const double _Complex A[4],
                                const double _Complex B[4],
                                const double _Complex C[4], slong prec)
{
    double res_d = rac_transitivity_residual_d(A, B, C);

    acb_mat_t Am, Bm, Cm;
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    rac_2x2_d_to_acb_mat(Cm, C);
    arb_t res_a;
    arb_init(res_a);
    rac_transitivity_residual_arb(res_a, Am, Bm, Cm, prec);

    /* the arb residual certify-contains the double residual with a tight radius. */
    assert_certified(res_a, res_d);
    /* the conclusion CERTIFIED: ||[A,C]|| is provably <= a tiny bound (the lemma's
     * [A,C] = 0, main.tex:1376). NOTE: an operator norm is >= 0, so its certified
     * enclosure for a genuinely-zero value is [eps +- delta] with eps,delta ~ 2^-prec
     * — it need NOT literally CONTAIN 0 (arb_abs / arb_max push the midpoint
     * slightly positive). The faithful certified statement is a tight UPPER BOUND:
     * ||[A,C]|| <= ub with ub ~ machine epsilon. We assert the certified upper bound
     * is below RAC_RES_UB = 1e-12 (~3 orders above the observed worst ~2.3e-15, far
     * below any meaningful non-commutation). */
    arf_t ub;
    arf_init(ub);
    arb_get_ubound_arf(ub, res_a, prec);
    double dub = arf_get_d(ub, ARF_RND_CEIL);
    assert(dub < 1e-12 &&
           "arb: ||[A,C]|| certified upper bound not ~0 (lem:transitivity conclusion)");
    arf_clear(ub);

    arb_clear(res_a);
    acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Cm);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;

    /* known case: B = Z (gapped), A = Z, C = diag(2,-3) all diagonal -> commute,
     * [A,C] = 0 exactly. */
    const double _Complex Zd[4] = {1, 0, 0, -1};
    const double _Complex Cd[4] = {2, 0, 0, -3};
    check_double_vs_arb(Zd, Zd, Cd, prec);

    int done = 0;
    while (done < 1000) {
        double _Complex Pi0[4], A[4], B[4], C[4];
        rand_projector(Pi0);
        double a1 = frand() * 3.0, a2 = frand() * 3.0;
        double c1 = frand() * 3.0, c2 = frand() * 3.0;
        double bmid = frand() * 2.0;
        double bgap = 0.5 + 2.5 * ((double)rand() / RAND_MAX);
        double b1 = bmid + bgap / 2.0, b2 = bmid - bgap / 2.0;
        spectral_build(A, a1, a2, Pi0);
        spectral_build(B, b1, b2, Pi0);
        spectral_build(C, c1, c2, Pi0);
        if (rac_2x2_gap_d(B) <= 2e-2) continue;   /* conditioning floor (§C7) */
        check_double_vs_arb(A, B, C, prec);
        done++;
    }
}

int main(void)
{
    srand(20260615u);
    test_constructed_triple();
    test_degenerate_pivot_doc();
    test_nonzero_residual();
    test_gap_precondition_aborts();
    test_double_vs_arb();
    printf("test_transitivity: all assertions passed\n");
    return 0;
}
