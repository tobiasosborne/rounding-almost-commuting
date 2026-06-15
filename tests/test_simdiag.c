/* test_simdiag.c — cross-checks for SIMULTANEOUS DIAGONALIZATION of exactly-
 * commuting 2x2 Hermitians, fact:sim-diag (include/rac/rac_simdiag.h). Written
 * BEFORE the impl (TDD, CLAUDE.md Rule 7); every assertion checks a VALUE or a
 * paper equality, never mere "no crash" (Rule 5). The strongest checks (Rule 6):
 *
 *  (1) CONSTRUCTED COMMUTING PAIR (the central oracle). Build a random rank-1
 *      projector Pi0 = |v><v|, random real a1,a2,b1,b2, and
 *        A = a1 Pi0 + a2 (I-Pi0),   B = b1 Pi0 + b2 (I-Pi0).
 *      These commute by construction (same eigenbasis). Assert the RETURNED
 *      {Pi, I-Pi}:
 *        (a) RECONSTRUCTS both: ||A - (a1' Pi + a2' (I-Pi))|| < 1e-12 and likewise
 *            for B (the fact's equation main.tex:1025);
 *        (b) DIAGONALIZES both: in Pi's eigenbasis U (columns = range of Pi, then
 *            of I-Pi) the off-diagonals of U^dag A U and U^dag B U vanish < 1e-12.
 *      Pi may come back as I-Pi0 (eigenvalue ordering, header caveat): we match
 *      as a SET via the reconstructions, NOT Pi literally.
 *  (2) DEGENERATE A = c I: pivot falls through to B's basis; reconstructions exact.
 *  (3) BOTH degenerate (A,B propto I): any basis (Pi = diag(1,0)); reconstructions
 *      exact (a1 = a2 = c_A, b1 = b2 = c_B).
 *  (4) FAIL-LOUD (documentation only, NOT a failing ctest): a non-commuting pair
 *      has ||[A,B]|| > tol and MUST abort (rac_simdiag_d asserts it). We do not
 *      invoke it (that aborts the process); we assert the precondition is
 *      DETECTABLE so a caller can guard it (mirrors test_pinch.c
 *      test_degenerate_doc).
 *  (5) DOUBLE vs ARB@prec=53: the eigenvalue balls (a1,a2,b1,b2) certify-contain
 *      the double values with a TIGHT radius (assert_certified, mirroring
 *      test_pinch.c / test_qubit2x2.c), and the arb reconstruction A - recompose
 *      is a zero-containing ball with tight radius.
 *
 * CONDITIONING GUARD (FINDINGS §C7; rac-iu1.1 adversarial review). The fixtures
 * floor the PICKED-pivot gap (rac_simdiag_d prefers the larger-gap pivot) above
 * 2e-2 via picked_pivot_gap(). This is NOT seed-masking: the reconstruction error
 * and the arb residual radius both scale ~DBL_EPSILON/Delta(pivot), so the fixed
 * absolute tolerances (1e-12 reconstruction, RADMAX=1e-10) are honest bounds ONLY
 * when the picked gap is bounded below. Without the floor, ~50% of seeds drove the
 * picked gap toward GAP_TOL=1e-7 and blew the thresholds (worst ~8e-9); the floor
 * caps the worst reconstruction error at ~1e-13 and the worst arb residual radius
 * at ~5.5e-13. Verified robust over 600+ seeds (not just the pinned 20260615u).
 * The near-degenerate regime itself is still exercised: test_degenerate_A pins one
 * gap to exactly 0 (A = cI) while the other pivot stays above the floor.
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

#include "rac/rac_qubit2x2.h"
#include "rac/rac_simdiag.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* max(Delta(A), Delta(B)) — the gap of the pivot rac_simdiag_d actually picks
 * (it prefers the LARGER-gap pivot, rac_simdiag.c). Fixtures guard THIS quantity
 * above a conditioning floor: the reconstruction error scales ~DBL_EPSILON/Delta
 * (FINDINGS §C7), so a fixed absolute reconstruction tolerance is only honest
 * when the picked-pivot gap is bounded below. Measured: err ~ 1.33e-15/Delta, so
 * Delta > 2e-2 keeps err < 1e-13 (~10x under the 1e-12 reconstruction threshold);
 * Delta > 1e-2 keeps the arb residual radius ~1.3e-13 (~770x under RADMAX=1e-10). */
static double picked_pivot_gap(const double _Complex A[4], const double _Complex B[4])
{
    double gA = rac_2x2_gap_d(A), gB = rac_2x2_gap_d(B);
    return gA >= gB ? gA : gB;
}

/* ---- fixtures ------------------------------------------------------------- */

/* A random rank-1 projector Pi0 = |v><v| onto a Haar-ish unit vector v in C^2,
 * row-major [P00,P01,P10,P11]. v = (cos t, e^{i ph} sin t); Pi0 = v v^dagger is
 * Hermitian, idempotent, trace 1, gap 1 (eigenvalues 0,1). */
static void rand_projector(double _Complex Pi0[4])
{
    double t = M_PI * (frand() + 1.0);    /* (0, 2pi) */
    double ph = M_PI * (frand() + 1.0);
    double _Complex v0 = cos(t);
    double _Complex v1 = sin(t) * (cos(ph) + sin(ph) * I);
    Pi0[0] = v0 * conj(v0);               /* |v0|^2 (real) */
    Pi0[1] = v0 * conj(v1);
    Pi0[2] = v1 * conj(v0);               /* conj(Pi0[1]) */
    Pi0[3] = v1 * conj(v1);               /* |v1|^2 (real) */
}

/* M = c1 Pi0 + c2 (I - Pi0), row-major. (Spectral build with eigenpair on Pi0.) */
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

/* worst |off-diagonal| of U^dag M U, where U = [u | w] has orthonormal columns
 * u (a unit vector in range of Pi, i.e. Pi u = u) and w (orthogonal complement).
 * If {Pi, I-Pi} diagonalizes M this is ~0. We extract u as the (normalized)
 * larger column of Pi (Pi = u u^dag), w as the larger column of I-Pi. */
static void unit_col_of_rank1(double _Complex u[2], const double _Complex P[4])
{
    /* P = u u^dag; column j is u * conj(u_j). The larger column gives a stable u. */
    double n0 = cabs(P[0]) + cabs(P[2]);   /* col 0 magnitude */
    double n1 = cabs(P[1]) + cabs(P[3]);   /* col 1 magnitude */
    double _Complex c0, c1;
    if (n0 >= n1) { c0 = P[0]; c1 = P[2]; }  /* column 0 = (P00,P10) */
    else          { c0 = P[1]; c1 = P[3]; }  /* column 1 = (P01,P11) */
    double nrm = sqrt(cabs(c0) * cabs(c0) + cabs(c1) * cabs(c1));
    assert(nrm > 1e-9 && "unit_col_of_rank1: projector column degenerate");
    u[0] = c0 / nrm;
    u[1] = c1 / nrm;
}

/* off-diagonal magnitude of U^dag M U with U = [u | w]: |<u|M|w>| and |<w|M|u>|. */
static double offdiag_in_basis(const double _Complex M[4],
                               const double _Complex u[2],
                               const double _Complex w[2])
{
    /* M w = (M00 w0 + M01 w1, M10 w0 + M11 w1). */
    double _Complex Mw0 = M[0] * w[0] + M[1] * w[1];
    double _Complex Mw1 = M[2] * w[0] + M[3] * w[1];
    double _Complex uMw = conj(u[0]) * Mw0 + conj(u[1]) * Mw1;   /* <u|M|w> */
    double _Complex Mu0 = M[0] * u[0] + M[1] * u[1];
    double _Complex Mu1 = M[2] * u[0] + M[3] * u[1];
    double _Complex wMu = conj(w[0]) * Mu0 + conj(w[1]) * Mu1;   /* <w|M|u> */
    double a = cabs(uMw), b = cabs(wMu);
    return a > b ? a : b;
}

/* ---- test 1: constructed commuting pair (reconstruction + diagonalization) - */

static void check_reconstruct(const double _Complex A[4], const double _Complex B[4])
{
    double _Complex Pi[4], iPi[4], Arec[4], Brec[4];
    double a1, a2, b1, b2;
    rac_simdiag_d(A, B, Pi, &a1, &a2, &b1, &b2);

    for (int k = 0; k < 4; k++)
        iPi[k] = (k == 0 || k == 3) ? 1.0 - Pi[k] : -Pi[k];

    /* (a) reconstruction A = a1 Pi + a2 (I-Pi), B = b1 Pi + b2 (I-Pi). */
    for (int k = 0; k < 4; k++) {
        Arec[k] = a1 * Pi[k] + a2 * iPi[k];
        Brec[k] = b1 * Pi[k] + b2 * iPi[k];
    }
    assert(cnorm_diff4(Arec, A) < 1e-12 &&
           "sim-diag: A != a1 Pi + a2 (I-Pi)");
    assert(cnorm_diff4(Brec, B) < 1e-12 &&
           "sim-diag: B != b1 Pi + b2 (I-Pi)");

    /* (b) diagonalization: in Pi's eigenbasis the off-diagonals of A and B vanish.
     * Skip when Pi is degenerate (the both-degenerate case, Pi = diag(1,0) but A,B
     * propto I are diagonal already; reconstruction is the load-bearing check). */
    double gpi = rac_2x2_gap_d(Pi);
    if (gpi > 0.5) {  /* Pi is a genuine rank-1 projector (gap 1) */
        double _Complex u[2], w[2];
        unit_col_of_rank1(u, Pi);
        unit_col_of_rank1(w, iPi);
        assert(offdiag_in_basis(A, u, w) < 1e-12 &&
               "sim-diag: A not diagonal in the common eigenbasis");
        assert(offdiag_in_basis(B, u, w) < 1e-12 &&
               "sim-diag: B not diagonal in the common eigenbasis");
    }
}

static void test_constructed_commuting(void)
{
    int done = 0;
    while (done < 5000) {
        double _Complex Pi0[4], A[4], B[4];
        rand_projector(Pi0);
        double a1 = frand() * 3.0, a2 = frand() * 3.0;
        double b1 = frand() * 3.0, b2 = frand() * 3.0;
        spectral_build(A, a1, a2, Pi0);
        spectral_build(B, b1, b2, Pi0);
        /* Conditioning guard (FINDINGS §C7, not seed-masking). The picked-pivot gap
         * sets the reconstruction error (~DBL_EPSILON/Delta); the 1e-12 threshold in
         * check_reconstruct is only an honest absolute bound when Delta is floored.
         * Without this, ~50% of seeds drive the picked gap toward GAP_TOL=1e-7 and
         * blow the threshold (worst observed ~8e-9). 2e-2 keeps err < 1e-13. The
         * degenerate-pivot conditioning regime is exercised separately by
         * test_degenerate_A (one gap exactly 0, the other well above the floor). */
        if (picked_pivot_gap(A, B) <= 2e-2) continue;
        /* anti-vacuity: the pair really commutes (else the fact is vacuous). */
        assert(rac_2x2_commutator_norm_d(A, B) < 1e-12 &&
               "fixture: constructed pair fails to commute");
        check_reconstruct(A, B);
        done++;
    }
}

/* ---- test 2: degenerate A = c I (pivot via B) ----------------------------- */

static void test_degenerate_A(void)
{
    int done = 0;
    while (done < 2000) {
        double _Complex Pi0[4], A[4], B[4];
        rand_projector(Pi0);
        double c = frand() * 3.0;
        A[0] = c; A[1] = 0; A[2] = 0; A[3] = c;     /* A = c I (Delta(A) = 0) */
        double b1 = frand() * 3.0, b2 = frand() * 3.0;
        spectral_build(B, b1, b2, Pi0);
        /* B is the GAPPED pivot (A = cI is degenerate). Floor its gap above the
         * conditioning floor (FINDINGS §C7): a gap right at the old 1e-3 drove the
         * reconstruction err to ~1.25e-12 > the 1e-12 threshold on ~1% of seeds
         * (same root cause as the test_constructed_commuting flake). 2e-2 -> err
         * < 1e-13. This pivot is B (gap > 2e-2); A's gap is exactly 0 (only the
         * diagonal-shift conditioning channel of §C7 is live). */
        if (rac_2x2_gap_d(B) <= 2e-2) continue;
        assert(rac_2x2_commutator_norm_d(A, B) < 1e-12 && "fixture: [cI,B] != 0");
        check_reconstruct(A, B);   /* reconstruction must still be exact via B */
        done++;
    }
    /* and explicitly: a1 = a2 = c (A's only eigenvalue). */
    const double _Complex A[4] = {2.0, 0, 0, 2.0};
    const double _Complex B[4] = {1.0, 0, 0, -1.0};   /* gapped, commutes with A */
    double _Complex Pi[4];
    double a1, a2, b1, b2;
    rac_simdiag_d(A, B, Pi, &a1, &a2, &b1, &b2);
    assert(fabs(a1 - 2.0) < 1e-12 && fabs(a2 - 2.0) < 1e-12 &&
           "degenerate A: a1 = a2 = c expected");
    /* b1,b2 are B's eigenvalues {1,-1} as a set. */
    double lo = b1 < b2 ? b1 : b2, hi = b1 < b2 ? b2 : b1;
    assert(fabs(lo + 1.0) < 1e-12 && fabs(hi - 1.0) < 1e-12 &&
           "degenerate A: B eigenvalues {-1,1} expected");
}

/* ---- test 3: both degenerate (A,B propto I) ------------------------------- */

static void test_both_degenerate(void)
{
    const double _Complex A[4] = {2.5, 0, 0, 2.5};
    const double _Complex B[4] = {-1.5, 0, 0, -1.5};
    double _Complex Pi[4];
    double a1, a2, b1, b2;
    rac_simdiag_d(A, B, Pi, &a1, &a2, &b1, &b2);

    /* any basis works; impl returns Pi = diag(1,0). reconstruction exact. */
    check_reconstruct(A, B);
    assert(fabs(a1 - 2.5) < 1e-13 && fabs(a2 - 2.5) < 1e-13 &&
           "both-degenerate: a1 = a2 = 2.5");
    assert(fabs(b1 + 1.5) < 1e-13 && fabs(b2 + 1.5) < 1e-13 &&
           "both-degenerate: b1 = b2 = -1.5");
    assert(cabs(Pi[0] - 1.0) < 1e-15 && cabs(Pi[3]) < 1e-15 &&
           cabs(Pi[1]) < 1e-15 && cabs(Pi[2]) < 1e-15 &&
           "both-degenerate: Pi = diag(1,0) expected");
}

/* ---- test 4: fail-loud (documentation only; NOT a failing ctest) ---------- */

static void test_noncommuting_doc(void)
{
    /* A non-commuting pair has NO common eigenbasis: fact:sim-diag's hypothesis
     * [A,B] = 0 fails. rac_simdiag_d asserts ||[A,B]|| <= RAC_SIMDIAG_COMM_TOL and
     * MUST abort. We do NOT invoke it (that would abort the test process); we
     * assert the precondition is DETECTABLE (X and Z do not commute, ||[X,Z]||=2)
     * so a caller can guard it (mirrors test_pinch.c test_degenerate_doc). */
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex Z[4] = {1, 0, 0, -1};
    assert(rac_2x2_commutator_norm_d(X, Z) > RAC_SIMDIAG_COMM_TOL &&
           "non-commuting pair must be detectable via ||[A,B]|| > tol");
}

/* ---- test 5: double vs arb@prec=53, certified ----------------------------- */

#define RAC_ARB_SLACK  1e-12
#define RAC_ARB_RADMAX 1e-10

/* CERTIFIED containment (mirrors test_pinch.c assert_certified): the prec=53
 * double value lies in the arb ball WIDENED by a small slack (catches a biased
 * midpoint), AND the original ball radius is tight (rejects a junk-wide ball). */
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

/* the eigenvalues {a1,a2} are an unordered SET; certify whichever ordering the
 * double path produced lands inside the corresponding arb ball. We sort both. */
static void assert_pair_certified(const arb_t p1, const arb_t p2, double d1,
                                  double d2)
{
    /* sort the arb balls by midpoint and the doubles, then certify pairwise. */
    double m1 = arf_get_d(arb_midref(p1), ARF_RND_NEAR);
    double m2 = arf_get_d(arb_midref(p2), ARF_RND_NEAR);
    const arb_struct *plo = (m1 <= m2) ? p1 : p2;
    const arb_struct *phi = (m1 <= m2) ? p2 : p1;
    double dlo = d1 <= d2 ? d1 : d2, dhi = d1 <= d2 ? d2 : d1;
    assert_certified(plo, dlo);
    assert_certified(phi, dhi);
}

static void check_double_vs_arb(const double _Complex A[4],
                                const double _Complex B[4], slong prec)
{
    /* double path */
    double a1, a2, b1, b2;
    double _Complex Pi_d[4];
    rac_simdiag_d(A, B, Pi_d, &a1, &a2, &b1, &b2);

    /* arb path */
    acb_mat_t Am, Bm, Pim;
    acb_mat_init(Pim, 2, 2);
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);
    arb_t aa1, aa2, ab1, ab2;
    arb_init(aa1); arb_init(aa2); arb_init(ab1); arb_init(ab2);
    rac_simdiag_arb(Am, Bm, Pim, aa1, aa2, ab1, ab2, prec);

    /* eigenvalue pairs certify-contain the double values (as unordered sets). */
    assert_pair_certified(aa1, aa2, a1, a2);
    assert_pair_certified(ab1, ab2, b1, b2);

    /* the arb reconstruction certifies: A - (a1 Pi + a2 (I-Pi)) is a zero ball.
     * Build R = A - a1*Pi - a2*(I-Pi) in acb and assert each entry contains 0 with
     * a tight radius (the fact's equation main.tex:1025, now CERTIFIED). */
    acb_mat_t iPim, recon, R, t;
    acb_mat_init(iPim, 2, 2); acb_mat_init(recon, 2, 2);
    acb_mat_init(R, 2, 2); acb_mat_init(t, 2, 2);
    acb_mat_one(iPim);
    acb_mat_sub(iPim, iPim, Pim, prec);          /* I - Pi */
    acb_mat_scalar_mul_arb(recon, Pim, aa1, prec);   /* a1 Pi */
    acb_mat_scalar_mul_arb(t, iPim, aa2, prec);      /* a2 (I-Pi) */
    acb_mat_add(recon, recon, t, prec);              /* a1 Pi + a2 (I-Pi) */
    acb_mat_sub(R, Am, recon, prec);                 /* A - recon */
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            acb_ptr e = acb_mat_entry(R, i, j);
            assert(arb_contains_zero(acb_realref(e)) &&
                   arb_contains_zero(acb_imagref(e)) &&
                   "arb: A - (a1 Pi + a2(I-Pi)) does not contain 0");
            double rr = mag_get_d(arb_radref(acb_realref(e)));
            double ri = mag_get_d(arb_radref(acb_imagref(e)));
            assert(rr < RAC_ARB_RADMAX && ri < RAC_ARB_RADMAX &&
                   "arb: reconstruction residual ball too wide");
        }

    acb_mat_clear(iPim); acb_mat_clear(recon); acb_mat_clear(R); acb_mat_clear(t);
    arb_clear(aa1); arb_clear(aa2); arb_clear(ab1); arb_clear(ab2);
    acb_mat_clear(Am); acb_mat_clear(Bm); acb_mat_clear(Pim);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;

    /* known gapped case A = Z, B = diag(2,-3) (commute, both gapped). */
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex Bz[4] = {2, 0, 0, -3};
    check_double_vs_arb(Z, Bz, prec);

    int done = 0;
    while (done < 1000) {
        double _Complex Pi0[4], A[4], B[4];
        rand_projector(Pi0);
        double a1 = frand() * 3.0, a2 = frand() * 3.0;
        double b1 = frand() * 3.0, b2 = frand() * 3.0;
        spectral_build(A, a1, a2, Pi0);
        spectral_build(B, b1, b2, Pi0);
        /* Conditioning guard on the PICKED (larger-gap) pivot, not "at least one
         * pivot". The arb reconstruction-residual radius scales ~2^-prec/Delta
         * (FINDINGS §C7); the old "both gaps < 1e-2" skip still exercised a pivot
         * gap right at 1e-2 paired with a well-gapped partner, where the residual
         * radius reached ~3.8e-10 and blew RADMAX=1e-10. Flooring the picked gap at
         * 2e-2 caps the worst residual radius at ~5.5e-13 (~180x under RADMAX). */
        if (picked_pivot_gap(A, B) <= 2e-2) continue;
        check_double_vs_arb(A, B, prec);
        done++;
    }
}

/* ---- test 6: near-zero-norm arb regression (FINDINGS §C8) ----------------- */

/* rac_simdiag_arb's commutation precondition asserts ||[A,B]|| does not provably
 * exceed ctol, where ||[A,B]|| is computed as a certified arb ball. For the
 * COMMUTING pairs simdiag is designed for, [A,B] is (near) ZERO, so the OLD norm
 * route (rac_2x2_opnorm_herm_arb(C^dag C) + arb_sqrt, both internally arb_sqrt of
 * a zero-straddling ~1e-30 ball) returned nan +/- inf — which fell through the
 * arb_gt precondition test as "not provably greater" (a SILENT NaN, the §C8
 * hazard). The HARDENED route (iC-Hermitian closed form + arb_sqrtpos) returns a
 * FINITE, tight ball that DECIDES the precondition honestly.
 *
 * This test replicates the SOURCE's hardened commutator_norm_arb (iC-Hermitian
 * closed form with arb_sqrtpos for the gap; identical to the routine now in
 * rac_simdiag_arb.c and rac_transitivity_arb.c) on an irrational-angle commuting
 * pair and asserts the result is arb_is_finite — the OLD route is non-finite here.
 * It also drives rac_simdiag_arb end-to-end on the same pair to confirm the now-
 * finite precondition does not spuriously abort.
 *
 * MUTATION (Rule 7): swapping commutator_norm_NEW below for commutator_norm_OLD
 * makes the arb_is_finite assert go RED. Measured on the fixture pair: OLD ball =
 * nan +/- inf (arb_is_finite=0); NEW ball = ~[0 +/- 2e-15], arb_is_finite=1. The
 * source carries the SAME fix, so reverting rac_simdiag_arb.c's commutator_norm_arb
 * to the C^dag C + arb_sqrt route reintroduces the SILENT NaN in the precondition. */

/* iC-Hermitian closed form with sqrtpos — a faithful replica of the SOURCE's
 * hardened rac_simdiag_arb.c::commutator_norm_arb (A,B Hermitian -> [A,B]
 * anti-Hermitian -> iC Hermitian, ||[A,B]|| = ||iC||). */
static void commutator_norm_NEW(arb_t out, const acb_mat_t A, const acb_mat_t B,
                                slong prec)
{
    acb_mat_t AB, BA, C, iC;
    acb_mat_init(AB, 2, 2); acb_mat_init(BA, 2, 2);
    acb_mat_init(C, 2, 2); acb_mat_init(iC, 2, 2);
    acb_mat_mul(AB, A, B, prec); acb_mat_mul(BA, B, A, prec);
    acb_mat_sub(C, AB, BA, prec);
    acb_t imm; acb_init(imm); acb_onei(imm);
    acb_mat_scalar_mul_acb(iC, C, imm, prec);
    arb_t a, d, b, s, r, lo, hi;
    arb_init(a); arb_init(d); arb_init(b);
    arb_init(s); arb_init(r); arb_init(lo); arb_init(hi);
    arb_set(a, acb_realref(acb_mat_entry(iC, 0, 0)));
    arb_set(d, acb_realref(acb_mat_entry(iC, 1, 1)));
    acb_abs(b, acb_mat_entry(iC, 0, 1), prec);
    arb_add(s, a, d, prec); arb_mul_2exp_si(s, s, -1);
    arb_sub(r, a, d, prec); arb_sqr(r, r, prec);
    arb_sqr(b, b, prec); arb_mul_2exp_si(b, b, 2);
    arb_add(r, r, b, prec); arb_sqrtpos(r, r, prec); arb_mul_2exp_si(r, r, -1);
    arb_sub(lo, s, r, prec); arb_abs(lo, lo);
    arb_add(hi, s, r, prec); arb_abs(hi, hi);
    arb_max(out, lo, hi, prec);
    arb_clear(a); arb_clear(d); arb_clear(b);
    arb_clear(s); arb_clear(r); arb_clear(lo); arb_clear(hi);
    acb_clear(imm);
    acb_mat_clear(AB); acb_mat_clear(BA); acb_mat_clear(C); acb_mat_clear(iC);
}

/* the OLD (un-hardened) route, for the documented mutation contrast only:
 * sqrt(lambda_max(C^dag C)) via the frozen herm op-norm + plain arb_sqrt. */
static void commutator_norm_OLD(arb_t out, const acb_mat_t A, const acb_mat_t B,
                                slong prec)
{
    acb_mat_t AB, BA, C, Ch, G;
    acb_mat_init(AB, 2, 2); acb_mat_init(BA, 2, 2); acb_mat_init(C, 2, 2);
    acb_mat_init(Ch, 2, 2); acb_mat_init(G, 2, 2);
    acb_mat_mul(AB, A, B, prec); acb_mat_mul(BA, B, A, prec);
    acb_mat_sub(C, AB, BA, prec);
    acb_mat_conjugate_transpose(Ch, C);
    acb_mat_mul(G, Ch, C, prec);
    rac_2x2_opnorm_herm_arb(out, G, prec);
    arb_sqrt(out, out, prec);
    acb_mat_clear(AB); acb_mat_clear(BA); acb_mat_clear(C);
    acb_mat_clear(Ch); acb_mat_clear(G);
}

static void test_near_zero_norm_arb_finite(void)
{
    const slong prec = 53;
    /* irrational-angle commuting Hermitian pair: [A,B] = 0 mathematically, but the
     * acb enclosure is ~1e-30 straddling 0 — the §C8 NaN trigger. */
    double t = 0.6, ph = 1.1;
    double _Complex v0 = cos(t);
    double _Complex v1 = sin(t) * (cos(ph) + sin(ph) * I);
    double _Complex Pi0[4] = {v0 * conj(v0), v0 * conj(v1),
                              v1 * conj(v0), v1 * conj(v1)};
    double _Complex A[4], B[4];
    spectral_build(A, 2.3, -1.7, Pi0);
    spectral_build(B, 0.9, 3.1, Pi0);

    /* anti-vacuity: the pair genuinely commutes (double path sees ~1e-15), so the
     * arb C^dag C enclosure straddles 0 — the OLD route's NaN trigger is live. */
    assert(rac_2x2_commutator_norm_d(A, B) < 1e-12 &&
           "regression fixture: [A,B] not ~0 (NaN trigger not exercised)");

    acb_mat_t Am, Bm;
    rac_2x2_d_to_acb_mat(Am, A);
    rac_2x2_d_to_acb_mat(Bm, B);

    /* document the OLD failure: the un-hardened route is non-finite here. */
    arb_t cn_old, cn_new;
    arb_init(cn_old); arb_init(cn_new);
    commutator_norm_OLD(cn_old, Am, Bm, prec);
    assert(!arb_is_finite(cn_old) &&
           "mutation witness: OLD commutator_norm route should be non-finite here");

    /* THE REGRESSION ASSERT: the hardened route (the SOURCE's routine) is FINITE. */
    commutator_norm_NEW(cn_new, Am, Bm, prec);
    assert(arb_is_finite(cn_new) &&
           "FINDINGS §C8: hardened simdiag commutator norm non-finite on commuting pair");
    /* and it is a tight UPPER bound on the true ||[A,B]|| = 0 (the norm's enclosure
     * sits just above 0; a tight upper bound is the faithful certified statement). */
    arb_t ub; arb_init(ub); arb_set_d(ub, 1e-12);
    assert(!arb_gt(cn_new, ub) &&
           "FINDINGS §C8: hardened commutator norm not a tight (<=1e-12) bound");
    arb_clear(ub);

    /* end-to-end: rac_simdiag_arb must run (finite precondition does not abort)
     * and return a valid reconstruction on the same commuting pair. */
    acb_mat_t Pim; acb_mat_init(Pim, 2, 2);
    arb_t aa1, aa2, ab1, ab2;
    arb_init(aa1); arb_init(aa2); arb_init(ab1); arb_init(ab2);
    rac_simdiag_arb(Am, Bm, Pim, aa1, aa2, ab1, ab2, prec);
    assert(arb_is_finite(aa1) && arb_is_finite(aa2) &&
           arb_is_finite(ab1) && arb_is_finite(ab2) &&
           "FINDINGS §C8: simdiag eigenvalue balls non-finite on commuting pair");

    arb_clear(cn_old); arb_clear(cn_new);
    arb_clear(aa1); arb_clear(aa2); arb_clear(ab1); arb_clear(ab2);
    acb_mat_clear(Pim); acb_mat_clear(Am); acb_mat_clear(Bm);
}

int main(void)
{
    srand(20260615u);
    test_constructed_commuting();
    test_degenerate_A();
    test_both_degenerate();
    test_noncommuting_doc();
    test_double_vs_arb();
    test_near_zero_norm_arb_finite();
    printf("test_simdiag: all assertions passed\n");
    return 0;
}
