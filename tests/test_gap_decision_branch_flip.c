/* test_gap_decision_branch_flip.c — the Delta >< eta gapped/degenerate decision of
 * thm:transforming-hamiltonian, hammered right at Delta ~ eta where the branch is
 * finite-precision-sensitive (bead rac-a6m.7). CLAUDE.md callout: "The
 * gapped/degenerate decision is a thresholded comparison Delta >< eta. Right at
 * Delta ~ eta this is finite-precision-sensitive; a wrong branch changes which arm
 * of 'gap or snap' fires -- but note the *bound* is robust to the choice because
 * both arms are individually bounded." This test proves BOTH halves of that
 * sentence on the SAME instance:
 *   (a) the branch flips deterministically with the SIGN of delta (gapped arm just
 *       ABOVE eta, snap arm just BELOW), all the way down to a few ULP of eta;
 *   (b) the OUTPUT per-term error <= 216 eps^{1/6} AND post-rounding
 *       [hat h_I, hat h_J] = 0 hold on BOTH arms -- even at the 2-ULP scale where
 *       the branch can no longer be told apart, the bound and exact commutation
 *       still hold (each arm is individually correct).
 * This is the rounding analogue of the sibling's fam3C proj_near_trivial check,
 * which asserts correctness on BOTH sides of a DELIVER-or-REFUSE boundary
 * (../almost-idempotent-channels).
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *  - The gap "Delta(A) := |lambda_1 - lambda_2|" and "A is eta-gapped if
 *    Delta(N) >= eta" (main.tex:983-987). The decision lives in
 *    rac_2x2_s_gapped_d / rac_2x2_r_gapped_d (rac_gapped_pauli.c:81
 *    "return best >= eta ? 1 : 0;", def:gapped-pauli-decomp main.tex:1475),
 *    consumed by STEP A of the rounding (rac_round_snap.c:43-44).
 *  - The conclusion (VERBATIM, main.tex:1615-1623): "[hat_h_I, hat_h_J] = 0
 *    (eq:exact-commutation), ||hat_h_I - h_I|| <= 216 eps^{1/6}
 *    (eq:overall-rounding-term-error), ||Hhat - H|| <= 216 m eps^{1/6}
 *    (eq:rounding-error)." Both arms of the Delta >< eta branch must land on this.
 *
 * THE INSTANCE (deterministic, EXACTLY COMMUTING so the hypothesis
 * ||[h_I,h_J]|| <= eps is provable to ~machine zero, not just measured-and-clamped).
 * Three terms on qubits {0,1,2}; the straddle term is
 *     h_01 = A_s (x) Z,   A_s = rac_adv_small_gap(eta_2 + delta),
 * the rotated+shifted 2x2 with spectral gap EXACTLY eta_2 + delta (rac_adversarial.h
 * generator (b)). The s-side local Pauli decomposition of A_s (x) Z has its Z
 * component equal to A_s (coefficient of sigma_r=Z is 1), so STEP A sees
 *     max_alpha Delta(A_s^(alpha)) = Delta(A_s) = eta_2 + delta   EXACTLY,
 * and the (s,eta_2)-gapped decision is precisely "eta_2 + delta >= eta_2", i.e. the
 * SIGN of delta. The r-side is FIRMLY gapped (the sigma_s=I component is the I-
 * coefficient 1/2 of A_s times Z, gap 1.0, independent of delta), so the branch
 * turns ONLY on the s-factor. ||h_01|| = ||A_s|| = 1/2 + (eta_2+delta)/2 ~ 0.55 <= 1.
 * The two partner terms keep qubits 0,1 at degree 2 (so STEP C pivot selection
 * runs) and are chosen to commute EXACTLY with h_01 by sharing eigenbases:
 *   h_12 = M1 (x) N2 with M1 diagonal in the computational basis ([Z,M1]=0, so it
 *          commutes with h_01's Z on the shared qubit 1);
 *   h_02 = M0 (x) N2' with M0 diagonal in A_s's eigenbasis ([A_s,M0]=0, so it
 *          commutes with h_01's A_s on the shared qubit 0).
 * Measured input commutator max is ~7e-18 <= eps for every delta (asserted).
 *
 * THE OBSERVABLE that distinguishes the arms: at delta > 0 the s-factor is gapped,
 * STEP A leaves h_01 2-local (level 2); at delta < 0 it is NOT gapped, STEP A snaps
 * the s-factor away so the ROUNDED h_01 becomes 1-local on r=1 (I_s (x) g_r). So
 * is_1local_on_r(hat_h_01) == (delta < 0) is the branch witness. A wrong-sign
 * threshold comparison flips this -- the mutation below.
 *
 * MUTATION (Rule 7, proven RED in the bead report): flip rac_gapped_pauli.c:81
 * "return best >= eta" to "return best < eta". Then STEP A's s-gapped decision is
 * inverted: at delta < 0 it falsely reports "gapped" (no snap) so the rounded h_01
 * stays 2-local and is_1local_on_r goes 0 != expected 1 -> the straddle assert
 * fires RED. Restore -> GREEN.
 *
 * Compiled WITHOUT -DNDEBUG so the library's fail-loud asserts stay live. Every
 * check asserts a VALUE or a paper (in)equality, never "no crash" (Rule 5).
 */
#define LAPACK_COMPLEX_C99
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
#include "rac/rac_opnxn.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_round.h"
#include "rac_adversarial.h" /* rac_adv_small_gap: gap-EXACTLY-g 2x2 (rac-a6m.1) */

static int g_checks = 0;
/* assert-style single-expression check: CHECK(cond && "message"). Counts every
 * check so the suite reports a non-vacuous total (mirrors test_round.c's use of
 * `assert(cond && "msg")`, with a running tally). */
#define CHECK(expr)                                                             \
    do {                                                                        \
        g_checks++;                                                             \
        if (!(expr)) {                                                          \
            fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #expr);     \
            abort();                                                            \
        }                                                                       \
    } while (0)

/* ---- small linear-algebra helpers (mirror tests/test_round.c) ------------- */

/* P (x) Q for two 2x2 row-major into a 4x4 row-major over |i_p i_q> (p high). */
static void kron22(double _Complex H[16], const double _Complex P[4],
                   const double _Complex Q[4])
{
    for (int ip = 0; ip < 2; ip++)
        for (int iq = 0; iq < 2; iq++)
            for (int jp = 0; jp < 2; jp++)
                for (int jq = 0; jq < 2; jq++)
                    H[(2 * ip + iq) * 4 + (2 * jp + jq)] =
                        P[ip * 2 + jp] * Q[iq * 2 + jq];
}

/* operator norm of a 4x4 Hermitian via the frozen n=4 Hermitian op-norm. */
static double opnorm4(const double _Complex D[16])
{
    return rac_opnxn_opnorm_herm_d(D, 4);
}

/* columns of U = eigenvectors (v_-, v_+) of a 2x2 Hermitian A (closed form,
 * mirrors test_round.c's rand_unitary2 eigenvector branch). Used to build a
 * partner factor diagonal in A's eigenbasis -> [A, U diag U^dag] = 0 exactly. */
static void eigvecs2(double _Complex U[4], const double _Complex A[4])
{
    double a = creal(A[0]), d = creal(A[3]);
    double _Complex b = A[1];
    double s = (a - d) / 2.0, bb = cabs(b), r = sqrt(s * s + bb * bb);
    double _Complex v0p = b, v1p = r - s, v0m = b, v1m = -r - s;
    double np = sqrt(cabs(v0p) * cabs(v0p) + cabs(v1p) * cabs(v1p));
    double nm = sqrt(cabs(v0m) * cabs(v0m) + cabs(v1m) * cabs(v1m));
    if (np < 1e-12) { v0p = 0; v1p = 1; np = 1; }
    if (nm < 1e-12) { v0m = 1; v1m = 0; nm = 1; }
    U[0] = v0m / nm; U[1] = v0p / np;
    U[2] = v1m / nm; U[3] = v1p / np;
}

/* out = U diag(d0,d1) U^dag (2x2). Diagonal in U's basis => commutes with anything
 * diagonal in U's basis. */
static void conj2(double _Complex out[4], const double _Complex U[4],
                  const double d[2])
{
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < 2; k++)
                acc += U[i * 2 + k] * d[k] * conj(U[j * 2 + k]);
            out[i * 2 + j] = acc;
        }
}

/* ---- pairwise commutator norm over the union of two supports (independent
 * oracle; lifts to the union, at most 4 qubits => up to 16x16). Identical in
 * spirit to test_round.c's pair_comm_norm; reproduced here so this driver is
 * self-contained. ----------------------------------------------------------- */
static void lift(double _Complex *out, int dim, const int *qb, int w,
                 const double _Complex h[16], int s, int r)
{
    int ps = -1, pr = -1;
    for (int t = 0; t < w; t++) {
        if (qb[t] == s) ps = t;
        if (qb[t] == r) pr = t;
    }
    for (int row = 0; row < dim; row++)
        for (int col = 0; col < dim; col++) {
            int is = (row >> (w - 1 - ps)) & 1, ir = (row >> (w - 1 - pr)) & 1;
            int js = (col >> (w - 1 - ps)) & 1, jr = (col >> (w - 1 - pr)) & 1;
            int ok = 1;
            for (int t = 0; t < w && ok; t++) {
                if (t == ps || t == pr) continue;
                if (((row >> (w - 1 - t)) & 1) != ((col >> (w - 1 - t)) & 1)) ok = 0;
            }
            out[row * dim + col] = ok ? h[(2 * is + ir) * 4 + (2 * js + jr)] : 0.0;
        }
}

static double pair_comm(const double _Complex h1[16], int s1, int r1,
                        const double _Complex h2[16], int s2, int r2)
{
    int qb[4], w = 0, cand[4] = {s1, r1, s2, r2};
    for (int c = 0; c < 4; c++) {
        int q = cand[c], seen = 0;
        for (int t = 0; t < w; t++) if (qb[t] == q) seen = 1;
        if (!seen) qb[w++] = q;
    }
    for (int a = 0; a < w; a++)
        for (int b = a + 1; b < w; b++)
            if (qb[b] < qb[a]) { int t = qb[a]; qb[a] = qb[b]; qb[b] = t; }
    int shared = 0;
    for (int t = 0; t < w; t++)
        if ((qb[t] == s1 || qb[t] == r1) && (qb[t] == s2 || qb[t] == r2)) shared++;
    if (shared == 0) return 0.0;
    int dim = 1 << w;
    double _Complex *L1 = calloc((size_t)dim * dim, sizeof(double _Complex));
    double _Complex *L2 = calloc((size_t)dim * dim, sizeof(double _Complex));
    double _Complex *iC = calloc((size_t)dim * dim, sizeof(double _Complex));
    lift(L1, dim, qb, w, h1, s1, r1);
    lift(L2, dim, qb, w, h2, s2, r2);
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex pq = 0, qp = 0;
            for (int k = 0; k < dim; k++) {
                pq += L1[i * dim + k] * L2[k * dim + j];
                qp += L2[i * dim + k] * L1[k * dim + j];
            }
            iC[i * dim + j] = I * (pq - qp);
        }
    double nrm = rac_opnxn_opnorm_herm_d(iC, dim);
    free(L1); free(L2); free(iC);
    return nrm;
}

static double max_pair_comm(const rac_hamiltonian_t *H)
{
    double mx = 0.0;
    for (int a = 0; a < H->m; a++)
        for (int b = a + 1; b < H->m; b++) {
            double c = pair_comm(H->terms[a].h, H->terms[a].s, H->terms[a].r,
                                 H->terms[b].h, H->terms[b].s, H->terms[b].r);
            if (c > mx) mx = c;
        }
    return mx;
}

/* is the 4x4 term `h` 1-local on the r-factor (acts as I_s (x) g_r)? The branch
 * witness: STEP A snaps the s-factor away exactly when it is NOT (s,eta_2)-gapped.
 * (Mirrors test_round.c's is_1local_on_r.) */
static int is_1local_on_r(const double _Complex h[16])
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++) {
                    double _Complex want =
                        (is == js) ? h[(0 + ir) * 4 + (0 + jr)] : 0.0;
                    if (cabs(h[(2 * is + ir) * 4 + (2 * js + jr)] - want) > 1e-9)
                        return 0;
                }
    return 1;
}

/* ---- build the straddle instance at gap = eta_2 + delta -------------------- */
/* h_01 = A_s (x) Z with A_s = rac_adv_small_gap(eta_2 + delta) (gap exactly
 * eta_2 + delta, s-decomposition Z-component = A_s); partners commute EXACTLY. */
static void build_straddle(rac_term_t t[3], double eta_2, double delta)
{
    const double _Complex Zc[4] = {1, 0, 0, -1};
    double _Complex As[4];
    rac_adv_small_gap(As, eta_2 + delta);     /* Delta(A_s) = eta_2 + delta */
    double _Complex U0[4];
    eigvecs2(U0, As);                         /* qubit-0 eigenbasis */

    t[0].s = 0; t[0].r = 1;
    kron22(t[0].h, As, Zc);                   /* the straddle term */

    /* h_12 on (1,2): qubit-1 factor diagonal in computational basis (commutes with
     * h_01's Z on the shared qubit 1); qubit-2 factor any diagonal. */
    const double _Complex M1[4] = {0.5, 0, 0, -0.5};
    const double _Complex N2[4] = {0.3, 0, 0, -0.3};
    t[1].s = 1; t[1].r = 2;
    kron22(t[1].h, M1, N2);

    /* h_02 on (0,2): qubit-0 factor diagonal in A_s's eigenbasis (commutes with
     * h_01's A_s on the shared qubit 0); qubit-2 factor any diagonal. */
    double d0[2] = {0.6, -0.4};
    double _Complex M0[4];
    conj2(M0, U0, d0);
    const double _Complex N2b[4] = {0.2, 0, 0, -0.2};
    t[2].s = 0; t[2].r = 2;
    kron22(t[2].h, M0, N2b);
}

/* run the rounding at one delta; assert the hypothesis, the per-term bound, and
 * exact commutation. Fills *arm with the branch witness (1 = snap arm took, 0 =
 * gapped arm took) and *err0 with ||hat_h_01 - h_01||. */
static void round_at(double eps, double eta_2, double delta, int *arm, double *err0)
{
    rac_term_t t[3];
    build_straddle(t, eta_2, delta);
    rac_hamiltonian_t H = {3, 3, t};

    /* the instance is EXACTLY commuting: assert the hypothesis to ~machine zero,
     * far inside ||[h_I,h_J]|| <= eps (not the weaker measured-and-clamped bound). */
    double cin = max_pair_comm(&H);
    CHECK(cin <= eps + 1e-12 &&
          "instance must satisfy the pairwise eps hypothesis ||[h_I,h_J]|| <= eps");
    CHECK(opnorm4(t[0].h) <= 1.0 + 1e-12 &&
          "straddle term must have ||h_01|| <= 1 (theorem hypothesis)");

    rac_rounded_t out = {0};
    double mte = rac_round_hamiltonian_d(&out, &H, eps);
    double bound = 216.0 * pow(eps, 1.0 / 6.0);

    /* (b) THE BOUND on BOTH arms (eq:overall-rounding-term-error). */
    CHECK(mte <= bound + 1e-9 &&
          "||hat_h_I - h_I|| <= 216 eps^{1/6} must hold REGARDLESS of which arm fired");
    /* (b) EXACT COMMUTATION on BOTH arms, measured INDEPENDENTLY + via the library. */
    double comm = max_pair_comm(&out.Hhat);
    CHECK(comm <= 1e-10 &&
          "[hat_h_I, hat_h_J] = 0 must hold REGARDLESS of which arm fired (independent)");
    CHECK(out.max_pair_comm <= 1e-10 &&
          "library max_pair_comm must agree the rounded terms commute exactly");

    double _Complex D[16];
    for (int k = 0; k < 16; k++) D[k] = out.Hhat.terms[0].h[k] - t[0].h[k];
    *err0 = opnorm4(D);
    CHECK(*err0 <= bound + 1e-9 &&
          "straddle-term error <= 216 eps^{1/6} on BOTH arms");

    /* the branch witness: snap arm => rounded h_01 is 1-local on r=1. */
    *arm = is_1local_on_r(out.Hhat.terms[0].h);
    rac_rounded_clear(&out);
}

/* ---- (1) the branch FLIPS with the sign of delta, down to a few ULP -------- */
static void test_branch_flips(char *summary)
{
    const double eps = 1e-3;
    const double eta_2 = cbrt(eps);                 /* eps^{1/3} = 0.1, STEP-A gap */
    const double ulp = nextafter(eta_2, 2.0) - eta_2;

    /* clean-straddle deltas: large down to ~8 ULP of eta_2, where the double gap
     * Delta = eta_2 + delta is still resolvable to the correct side of eta_2. */
    const double deltas[] = {1e-2, 1e-4, 1e-6, 1e-9, 1e-12, 8.0 * ulp};
    const int nd = (int)(sizeof(deltas) / sizeof(deltas[0]));

    double worst_above = 0.0, worst_below = 0.0;
    for (int i = 0; i < nd; i++) {
        double delta = deltas[i];

        /* the s-gapped DECISION itself straddles eta_2: gap = eta_2 +- delta. */
        rac_term_t t[3];
        build_straddle(t, eta_2, +delta);
        double gs_above;
        int sg_above = rac_2x2_s_gapped_d(t[0].h, eta_2, &gs_above, NULL);
        build_straddle(t, eta_2, -delta);
        double gs_below;
        int sg_below = rac_2x2_s_gapped_d(t[0].h, eta_2, &gs_below, NULL);
        CHECK(fabs(gs_above - (eta_2 + delta)) < 1e-12 &&
              "s-gap must equal eta_2 + delta EXACTLY (straddle is real)");
        CHECK(sg_above == 1 && sg_below == 0 &&
              "delta>0 -> (s,eta_2)-GAPPED arm; delta<0 -> NOT-gapped (snap) arm");
        CHECK((gs_above - eta_2) * (gs_below - eta_2) < 0.0 &&
              "the +-delta knob STRADDLES eta_2 (opposite signs of Delta - eta_2)");

        /* (a) the OUTPUT arm flips: just-above -> gapped (h_01 stays 2-local);
         * just-below -> snap (h_01 becomes 1-local on r). (b) the bound + exact
         * commutation hold on BOTH (asserted inside round_at). */
        int arm_above, arm_below;
        double e_above, e_below;
        round_at(eps, eta_2, +delta, &arm_above, &e_above);
        round_at(eps, eta_2, -delta, &arm_below, &e_below);
        CHECK(arm_above == 0 &&
              "just-ABOVE eta_2: gapped arm -> rounded h_01 stays 2-local (NOT 1-local)");
        CHECK(arm_below == 1 &&
              "just-BELOW eta_2: snap arm -> rounded h_01 becomes 1-local on r=1");
        if (e_above > worst_above) worst_above = e_above;
        if (e_below > worst_below) worst_below = e_below;
    }

    sprintf(summary,
            "branch flip: gapped arm (delta>0) vs snap arm (delta<0) across %d "
            "deltas down to 8*ULP(eta_2)=%.2e; worst err above=%.3e below=%.3e "
            "(bound %.2f); both arms commute exactly",
            nd, 8.0 * ulp, worst_above, worst_below, 216.0 * pow(eps, 1.0 / 6.0));
}

/* ---- (2) the 2-ULP regime: branch may be UNDECIDABLE in double, but BOTH the
 * bound and exact commutation still hold (the CLAUDE.md "the bound is robust to
 * the choice because both arms are individually bounded"). ------------------ */
static void test_bound_robust_at_ulp(char *summary)
{
    const double eps = 1e-3;
    const double eta_2 = cbrt(eps);
    const double ulp = nextafter(eta_2, 2.0) - eta_2;
    const double bound = 216.0 * pow(eps, 1.0 / 6.0);

    /* down to 2 ULP and exactly ON eta_2 (delta = 0): the comparison may resolve
     * to EITHER arm under rounding; we do NOT assert which. We DO assert the
     * theorem conclusion holds whichever way it falls. */
    const double deltas[] = {2.0 * ulp, 1.0 * ulp, 0.0};
    const int nd = (int)(sizeof(deltas) / sizeof(deltas[0]));
    double worst_err = 0.0, worst_comm = 0.0;
    int saw_gapped = 0, saw_snap = 0;

    for (int i = 0; i < nd; i++)
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            double delta = (deltas[i] == 0.0 && sgn < 0) ? 0.0 : sgn * deltas[i];
            int arm;
            double e0;
            round_at(eps, eta_2, delta, &arm, &e0);   /* asserts bound + comm inside */
            if (arm) saw_snap = 1; else saw_gapped = 1;
            if (e0 > worst_err) worst_err = e0;
            rac_term_t t[3];
            build_straddle(t, eta_2, delta);
            rac_hamiltonian_t H = {3, 3, t};
            rac_rounded_t out = {0};
            rac_round_hamiltonian_d(&out, &H, eps);
            double c = max_pair_comm(&out.Hhat);
            if (c > worst_comm) worst_comm = c;
            rac_rounded_clear(&out);
            if (deltas[i] == 0.0) break;   /* delta=0 once */
        }

    CHECK(worst_err <= bound + 1e-9 &&
          "at the ULP scale the per-term bound must STILL hold whichever arm fired");
    CHECK(worst_comm <= 1e-10 &&
          "at the ULP scale exact commutation must STILL hold whichever arm fired");
    CHECK((saw_gapped || saw_snap) &&
          "the ULP sweep must exercise at least one arm (non-vacuity)");

    sprintf(summary,
            "ULP-scale robustness (delta in {+-2,+-1 ULP, 0}): bound holds "
            "(worst err %.3e <= %.2f), exact commutation holds (worst %.2e); "
            "arms seen: gapped=%d snap=%d",
            worst_err, bound, worst_comm, saw_gapped, saw_snap);
}

/* ---- (3) double-vs-arb@prec=53 certification on BOTH arms ------------------
 * The certified per-term error ball <= 216 eps^{1/6} and the certified
 * exact-commutation residual ~0, for the gapped arm AND the snap arm. This
 * mirrors the house double-vs-arb discipline (tests/test_round.c). ---------- */
static void test_double_vs_arb_both_arms(char *summary)
{
    const slong prec = 53;
    const double eps = 1e-3;
    const double eta_2 = cbrt(eps);
    double worst_rad = 0.0, worst_res = 0.0;

    for (int sgn = -1; sgn <= 1; sgn += 2) {
        double delta = sgn * 1e-6;          /* clean arm: -1e-6 snap, +1e-6 gapped */
        rac_term_t t[3];
        build_straddle(t, eta_2, delta);
        rac_hamiltonian_t H = {3, 3, t};
        rac_rounded_t out = {0};
        rac_round_hamiltonian_d(&out, &H, eps);

        for (int e = 0; e < 3; e++) {
            arb_t err_a, bound_a;
            arb_init(err_a); arb_init(bound_a);
            rac_round_term_err_arb(err_a, bound_a, &out, &H, e, eps, prec);
            CHECK(arb_le(err_a, bound_a) &&
                  "arb: certified per-term error <= 216 eps^{1/6} on this arm");
            /* the certified ball must contain the double-path value. */
            double _Complex D[16];
            for (int k = 0; k < 16; k++)
                D[k] = out.Hhat.terms[e].h[k] - H.terms[e].h[k];
            double err_d = opnorm4(D);
            arb_t wide, slack;
            arf_t y;
            arb_init(wide); arb_init(slack); arf_init(y);
            arb_set_d(slack, 1e-9);
            arb_set(wide, err_a); arb_add_error(wide, slack);
            arf_set_d(y, err_d);
            CHECK(arb_contains_arf(wide, y) &&
                  "arb: double-path per-term error must lie in the certified ball");
            double rad = mag_get_d(arb_radref(err_a));
            if (rad > worst_rad) worst_rad = rad;
            arb_clear(wide); arb_clear(slack); arf_clear(y);
            arb_clear(err_a); arb_clear(bound_a);
        }

        arb_t res_a;
        arb_init(res_a);
        rac_round_max_pair_comm_arb(res_a, &out.Hhat, prec);
        /* Certified enclosure: bound the ball's UPPER edge (rounded outward), not
         * its midpoint — a wide ball [5e-9 +/- 1e30] must NOT pass. Matches the
         * suite discipline (test_arb_sqrt_zero_straddle.c, rac_test.h). */
        arf_t hi_a; arf_init(hi_a);
        arb_get_ubound_arf(hi_a, res_a, 64);
        double hi_d = arf_get_d(hi_a, ARF_RND_CEIL);
        arf_clear(hi_a);
        CHECK(hi_d < 1e-8 &&
              "arb: certified exact-commutation residual ~0 on this arm (ball upper bound)");
        double res_d = max_pair_comm(&out.Hhat);
        if (res_d > worst_res) worst_res = res_d;
        arb_clear(res_a);
        rac_rounded_clear(&out);
    }

    sprintf(summary,
            "double-vs-arb@prec=53 (both arms): per-term err balls contain double "
            "value, worst radius %.2e; commutation residual double=%.2e arb~0",
            worst_rad, worst_res);
}

int main(void)
{
    char s1[512], s2[512], s3[512];
    printf("test_gap_decision_branch_flip: Delta >< eta gapped/degenerate decision\n");
    test_branch_flips(s1);
    test_bound_robust_at_ulp(s2);
    test_double_vs_arb_both_arms(s3);
    printf("test_gap_decision_branch_flip: all %d checks passed\n", g_checks);
    printf("  %s\n  %s\n  %s\n", s1, s2, s3);
    return 0;
}
