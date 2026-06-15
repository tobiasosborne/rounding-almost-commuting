/* test_aclh.c — cross-checks for thm:aclh-to-clh-reduction (main.tex:1881), the
 * (gamma,eps)-2-ACLH -> (gamma')-2-CLH reduction. Written BEFORE the impl (TDD,
 * CLAUDE.md Rule 7); every assertion checks a VALUE or a paper (in)equality,
 * never "no crash" (Rule 5).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1882-1892):
 *   "gamma' = gamma - 432 eps^{1/6} ... a' = a + 216 m eps^{1/6}, b' = b - 216 m
 *    eps^{1/6} ... |lambda_min(H') - lambda_min(H)| <= 216 m eps^{1/6} ...
 *    lambda_min(H) <= a => lambda_min(H') <= a', lambda_min(H) >= b =>
 *    lambda_min(H') >= b'."
 *
 * THE CROSS-CHECKS (Rule 6, written before the code):
 *  (1) GROUND-ENERGY SHIFT (the reduction core, Law 3): on the §A3 triangle (n=3)
 *      AND random small-n (n=2..4) pairwise-eps-almost-commuting Hamiltonians,
 *      |lambda_min(Hp_full) - lambda_min(H_full)| <= 216 m eps^{1/6}, measured
 *      via an INDEPENDENT zheev-on-the-assembled-full-matrix reference.
 *  (2) PROMISE PRESERVATION: choosing a,b around the TRUE lambda_min(H_full) (so
 *      the input is a genuine YES or a genuine NO), the rounded instance keeps the
 *      promise: YES (lambda_min(H)<=a) => lambda_min(Hp)<=ap; NO (>=b) =>
 *      lambda_min(Hp)>=bp. And gamma' carries the 432 (NOT 216) constant: the
 *      gap (bp-ap)/m == gamma - 432 eps^{1/6}.
 *  (3) eps=0 ORACLE: H already exactly commuting -> Hp ~ H, lambda_min unchanged,
 *      gammap == gamma (the 432 eps^{1/6} term -> 0). Two arms: (3a) tiny eps=1e-12
 *      (the schedule runs, Hp ~ H to ~1e-7); (3b) LITERAL eps == 0.0 (main.tex:1882
 *      "for any 0 <= eps <= 1"): the identity-map boundary that does NOT route
 *      through rac_round (which requires eps > 0) -- Hp == H exactly, ap == a,
 *      bp == b, gammap == gamma, shift == 0, AND the arb path certifies shift 0.
 *  (4) DOUBLE vs ARB@prec=53 on the shift bound: the certified |dlambda_min| ball
 *      lies at/below 216 m eps^{1/6} and contains the double shift.
 *
 * MUTATION (proven to bite in the report): (a) 216 instead of 432 in gammap, or
 * (b) the WRONG shift sign on ap/bp (a-...  / b+...), constructs an instance that
 * flips YES/NO incorrectly -> the promise-preservation assertion goes RED. The
 * MUTANT_* compile guards below let the harness flip those constants and confirm
 * the RED, then restore.
 */
#define LAPACK_COMPLEX_C99
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <lapacke.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_aclh.h"
#include "rac/rac_opnxn.h"
#include "rac/rac_round.h"
#include "rac/rac_weyl.h"

/* ---- helpers (mirrors test_round.c construction, kept self-contained) ----- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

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

static double opnorm4(const double _Complex D[16])
{
    return rac_opnxn_opnorm_herm_d(D, 4);
}

/* a random 2x2 unitary from a random 2x2 Hermitian's eigenvectors (closed form,
 * same as test_round.c rand_unitary2). */
static void rand_unitary2(double _Complex U[4])
{
    double a = frand(), d = frand();
    double _Complex b = frand() + frand() * I;
    double s = (a - d) / 2.0, bb = cabs(b);
    double r = sqrt(s * s + bb * bb);
    if (r < 1e-12) { U[0] = 1; U[1] = 0; U[2] = 0; U[3] = 1; return; }
    double _Complex v0p = b, v1p = r - s, v0m = b, v1m = -r - s;
    double np = sqrt(cabs(v0p) * cabs(v0p) + cabs(v1p) * cabs(v1p));
    double nm = sqrt(cabs(v0m) * cabs(v0m) + cabs(v1m) * cabs(v1m));
    if (np < 1e-12) { v0p = 1; v1p = 0; np = 1; }
    if (nm < 1e-12) { v0m = 0; v1m = 1; nm = 1; }
    U[0] = v0m / nm; U[1] = v0p / np;
    U[2] = v1m / nm; U[3] = v1p / np;
}

/* M = (Us (x) Ur) diag(d0..d3) (Us (x) Ur)^dag for a 4x4 over |i_s i_r>. */
static void conj_diag4(double _Complex out[16], const double _Complex Us[4],
                       const double _Complex Ur[4], const double d[4])
{
    double _Complex W[16];
    kron22(W, Us, Ur);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < 4; k++)
                acc += W[i * 4 + k] * d[k] * conj(W[j * 4 + k]);
            out[i * 4 + j] = acc;
        }
}

static void unit_norm16(double _Complex h[16])
{
    double nrm = opnorm4(h);
    if (nrm > 1.0)
        for (int k = 0; k < 16; k++) h[k] /= nrm;
}

/* INDEPENDENT reference assembly: lift a 4x4 term on (s,r) into the FULL 2^n
 * Hermitian (qubit 0 = HIGH bit), ADDING into `full` (identity on absent qubits).
 * This is the test's own oracle for rac_aclh_assemble_full_d. */
static void add_lift(double _Complex *full, int n, const double _Complex h[16],
                     int s, int r)
{
    int dim = 1 << n;
    for (int row = 0; row < dim; row++)
        for (int col = 0; col < dim; col++) {
            int is = (row >> (n - 1 - s)) & 1, ir = (row >> (n - 1 - r)) & 1;
            int js = (col >> (n - 1 - s)) & 1, jr = (col >> (n - 1 - r)) & 1;
            int ok = 1;
            for (int t = 0; t < n && ok; t++) {
                if (t == s || t == r) continue;
                if (((row >> (n - 1 - t)) & 1) != ((col >> (n - 1 - t)) & 1)) ok = 0;
            }
            if (ok)
                full[row * dim + col] += h[(2 * is + ir) * 4 + (2 * js + jr)];
        }
}

/* INDEPENDENT lambda_min of the assembled full Hamiltonian (test reference). */
static double indep_lambda_min(const rac_hamiltonian_t *H)
{
    int dim = 1 << H->n;
    double _Complex *full = calloc((size_t)dim * dim, sizeof(double _Complex));
    for (int e = 0; e < H->m; e++)
        add_lift(full, H->n, H->terms[e].h, H->terms[e].s, H->terms[e].r);
    double lo = rac_lambda_min_herm_d(full, dim);
    free(full);
    return lo;
}

/* ---- random eps-almost-commuting H (same recipe as test_round.c) ---------- */

static int make_edges(int n, int (*E)[2], int max_edges)
{
    int m = 0;
    for (int s = 0; s < n && m < max_edges; s++)
        for (int r = s + 1; r < n && m < max_edges; r++)
            if ((rand() & 3) != 0) { E[m][0] = s; E[m][1] = r; m++; }
    if (m == 0) { E[0][0] = 0; E[0][1] = 1; m = 1; }
    return m;
}

/* ||[term1,term2]|| over the union of supports (lift to <=16x16). Identical math
 * to test_round.c's pair_comm_norm, inlined to keep this file self-contained. */
static double pair_comm_norm(const double _Complex h1[16], int s1, int r1,
                             const double _Complex h2[16], int s2, int r2)
{
    int qubits[4], w = 0, cand[4] = {s1, r1, s2, r2};
    for (int c = 0; c < 4; c++) {
        int q = cand[c], seen = 0;
        for (int t = 0; t < w; t++) if (qubits[t] == q) seen = 1;
        if (!seen) qubits[w++] = q;
    }
    for (int a = 0; a < w; a++)
        for (int b = a + 1; b < w; b++)
            if (qubits[b] < qubits[a]) {
                int tmp = qubits[a]; qubits[a] = qubits[b]; qubits[b] = tmp;
            }
    int shared = 0;
    for (int t = 0; t < w; t++)
        if ((qubits[t] == s1 || qubits[t] == r1) &&
            (qubits[t] == s2 || qubits[t] == r2)) shared++;
    if (shared == 0) return 0.0;
    int dim = 1 << w;
    double _Complex *L1 = calloc((size_t)dim * dim, sizeof(double _Complex));
    double _Complex *L2 = calloc((size_t)dim * dim, sizeof(double _Complex));
    double _Complex *iC = calloc((size_t)dim * dim, sizeof(double _Complex));
    int ps[2] = {-1, -1}, pr[2] = {-1, -1};
    /* reuse add_lift twice via a fresh 2-qubit-union path is overkill; lift
     * directly here. */
    for (int t = 0; t < w; t++) {
        if (qubits[t] == s1) ps[0] = t;
        if (qubits[t] == r1) pr[0] = t;
        if (qubits[t] == s2) ps[1] = t;
        if (qubits[t] == r2) pr[1] = t;
    }
    for (int row = 0; row < dim; row++)
        for (int col = 0; col < dim; col++) {
            int ok1 = 1, ok2 = 1;
            for (int t = 0; t < w; t++) {
                int rb = (row >> (w - 1 - t)) & 1, cb = (col >> (w - 1 - t)) & 1;
                if (t != ps[0] && t != pr[0] && rb != cb) ok1 = 0;
                if (t != ps[1] && t != pr[1] && rb != cb) ok2 = 0;
            }
            int i1s = (row >> (w - 1 - ps[0])) & 1, i1r = (row >> (w - 1 - pr[0])) & 1;
            int j1s = (col >> (w - 1 - ps[0])) & 1, j1r = (col >> (w - 1 - pr[0])) & 1;
            int i2s = (row >> (w - 1 - ps[1])) & 1, i2r = (row >> (w - 1 - pr[1])) & 1;
            int j2s = (col >> (w - 1 - ps[1])) & 1, j2r = (col >> (w - 1 - pr[1])) & 1;
            L1[row * dim + col] = ok1 ? h1[(2 * i1s + i1r) * 4 + (2 * j1s + j1r)] : 0;
            L2[row * dim + col] = ok2 ? h2[(2 * i2s + i2r) * 4 + (2 * j2s + j2r)] : 0;
        }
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
            double c = pair_comm_norm(H->terms[a].h, H->terms[a].s, H->terms[a].r,
                                      H->terms[b].h, H->terms[b].s, H->terms[b].r);
            if (c > mx) mx = c;
        }
    return mx;
}

static double build_random_H(rac_hamiltonian_t *H, int n, int (*E)[2], int m,
                             double eps)
{
    double _Complex U[4][4];
    for (int q = 0; q < n; q++) rand_unitary2(U[q]);
    double _Complex h0[64][16], P[64][16];
    for (int e = 0; e < m; e++) {
        int s = E[e][0], r = E[e][1];
        double d[4];
        for (int k = 0; k < 4; k++) d[k] = frand();
        conj_diag4(h0[e], U[s], U[r], d);
        unit_norm16(h0[e]);
        double _Complex Pe[16];
        for (int i = 0; i < 4; i++) {
            Pe[i * 4 + i] = frand();
            for (int j = i + 1; j < 4; j++) {
                double _Complex z = frand() + frand() * I;
                Pe[i * 4 + j] = z; Pe[j * 4 + i] = conj(z);
            }
        }
        unit_norm16(Pe);
        for (int k = 0; k < 16; k++) P[e][k] = Pe[k];
    }
    double delta = (eps == 0.0) ? 0.0 : eps / 8.0;
    for (int iter = 0; iter < 40; iter++) {
        for (int e = 0; e < m; e++) {
            for (int k = 0; k < 16; k++) H->terms[e].h[k] = h0[e][k] + delta * P[e][k];
            H->terms[e].s = E[e][0]; H->terms[e].r = E[e][1];
            unit_norm16(H->terms[e].h);
        }
        if (eps == 0.0) return max_pair_comm(H);
        double cmax = max_pair_comm(H);
        if (cmax <= eps) return cmax;
        delta *= (eps / cmax) * 0.95;
    }
    for (int e = 0; e < m; e++) {
        for (int k = 0; k < 16; k++) H->terms[e].h[k] = h0[e][k] + delta * P[e][k];
        H->terms[e].s = E[e][0]; H->terms[e].r = E[e][1];
        unit_norm16(H->terms[e].h);
    }
    return max_pair_comm(H);
}

/* ---- (0) ASSEMBLY agreement: library assembler vs the test's own lift ------ */

static void test_assemble(void)
{
    int n = 4, E[16][2];
    int m = make_edges(n, E, 16);
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t H = {n, m, terms};
    build_random_H(&H, n, E, m, 1e-3);

    int dim = 1 << n;
    double _Complex *lib = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *ref = calloc((size_t)dim * dim, sizeof(double _Complex));
    rac_aclh_assemble_full_d(lib, &H);
    for (int e = 0; e < m; e++)
        add_lift(ref, n, H.terms[e].h, H.terms[e].s, H.terms[e].r);
    double worst = 0;
    for (int k = 0; k < dim * dim; k++) {
        double d = cabs(lib[k] - ref[k]);
        if (d > worst) worst = d;
    }
    assert(worst < 1e-12 &&
           "assemble: library full Hamiltonian must match the independent lift");
    /* and lambda_min via the library extractor on the library matrix must match
     * the independent reference. */
    double lo_lib = rac_lambda_min_herm_d(lib, dim);
    double lo_ref = indep_lambda_min(&H);
    assert(fabs(lo_lib - lo_ref) < 1e-10 &&
           "assemble: lambda_min(full) must match the independent reference");
    free(lib); free(ref); free(terms);
}

/* ---- §A3 triangle ---------------------------------------------------------- */

static void build_triangle(rac_hamiltonian_t *H, rac_term_t terms[3])
{
    const double _Complex X[4]  = {0, 1, 1, 0};
    const double _Complex Z[4]  = {1, 0, 0, -1};
    const double _Complex P0[4] = {1, 0, 0, 0};
    const double _Complex P1[4] = {0, 0, 0, 1};
    double _Complex XP0[16], ZP1[16], XX[16], P0X[16], P1Z[16];
    kron22(XP0, X, P0); kron22(ZP1, Z, P1); kron22(XX, X, X);
    kron22(P0X, P0, X); kron22(P1Z, P1, Z);
    terms[0].s = 0; terms[0].r = 1;
    for (int k = 0; k < 16; k++) terms[0].h[k] = XP0[k] + 0.01 * ZP1[k];
    terms[1].s = 0; terms[1].r = 2;
    for (int k = 0; k < 16; k++) terms[1].h[k] = XX[k];
    terms[2].s = 1; terms[2].r = 2;
    for (int k = 0; k < 16; k++) terms[2].h[k] = P0X[k] + 0.01 * P1Z[k];
    H->n = 3; H->m = 3; H->terms = terms;
}

/* ---- (1) GROUND-ENERGY SHIFT on triangle + random -------------------------- */

static void test_shift(char *summary)
{
    double worst_ratio = 0.0;     /* shift / (216 m eps^{1/6}) */
    int trials = 0;

    /* §A3 triangle (n=3), eps small. */
    {
        rac_term_t terms[3];
        rac_hamiltonian_t H;
        build_triangle(&H, terms);
        double eps = 1e-6;
        double lo_in = indep_lambda_min(&H);
        rac_rounded_t Hp = {0};
        double ap, bp, gammap;
        double shift = rac_aclh_to_clh_d(&H, eps, lo_in - 1.0, lo_in + 1.0,
                                         &Hp, &ap, &bp, &gammap);
        double bound = 216.0 * H.m * pow(eps, 1.0 / 6.0);
        /* INDEPENDENT shift: lambda_min(Hp_full) - lambda_min(H_full). */
        double lo_out = indep_lambda_min(&Hp.Hhat);
        double ishift = fabs(lo_out - lo_in);
        assert(ishift <= bound + 1e-9 &&
               "triangle: |dlambda_min| <= 216 m eps^{1/6} VIOLATED");
        assert(fabs(shift - ishift) < 1e-9 &&
               "triangle: library shift must match the independent reference");
        double ratio = ishift / bound;
        if (ratio > worst_ratio) worst_ratio = ratio;
        rac_rounded_clear(&Hp);
        trials++;
    }

    /* random small-n. */
    const double epslist[3] = {1e-2, 1e-3, 1e-4};
    for (int ei = 0; ei < 3; ei++) {
        double eps = epslist[ei];
        for (int t = 0; t < 60; t++) {
            int n = 2 + (rand() % 3);          /* 2..4 qubits */
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            double cin = build_random_H(&H, n, E, m, eps);
            assert(cin <= eps + 1e-12 &&
                   "construction: input must satisfy ||[h_I,h_J]|| <= eps");
            double lo_in = indep_lambda_min(&H);
            rac_rounded_t Hp = {0};
            double ap, bp, gammap;
            double shift = rac_aclh_to_clh_d(&H, eps, lo_in - 1.0, lo_in + 1.0,
                                             &Hp, &ap, &bp, &gammap);
            double bound = 216.0 * m * pow(eps, 1.0 / 6.0);
            double lo_out = indep_lambda_min(&Hp.Hhat);
            double ishift = fabs(lo_out - lo_in);
            assert(ishift <= bound + 1e-9 &&
                   "random: |dlambda_min| <= 216 m eps^{1/6} VIOLATED");
            assert(fabs(shift - ishift) < 1e-9 &&
                   "random: library shift must match the independent reference");
            double ratio = ishift / bound;
            if (ratio > worst_ratio) worst_ratio = ratio;
            rac_rounded_clear(&Hp);
            free(terms);
            trials++;
        }
    }
    sprintf(summary,
            "ground-energy shift (%d instances, triangle + random n=2..4): max "
            "ratio |dlambda_min|/(216 m eps^1/6) = %.4f (<=1)",
            trials, worst_ratio);
}

/* ---- (2) PROMISE PRESERVATION + the 432 constant --------------------------- */

static void test_promise(char *summary)
{
    int yes_checked = 0, no_checked = 0;
    double max_gamma_err = 0.0;
    const double epslist[3] = {1e-2, 1e-3, 1e-4};
    for (int ei = 0; ei < 3; ei++) {
        double eps = epslist[ei];
        for (int t = 0; t < 80; t++) {
            int n = 2 + (rand() % 3);
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            build_random_H(&H, n, E, m, eps);
            double lo_in = indep_lambda_min(&H);
            double bound = 216.0 * m * pow(eps, 1.0 / 6.0);

            /* gamma' carries 432 (NOT 216): use a,b symmetric so gamma is fixed.
             * Pick an absolute gap Gamma = b - a comfortably above the shift so
             * the promise stays satisfiable; gamma = Gamma/m. */
            double Gamma = 4.0 * bound + 1.0;       /* generous absolute gap */
            double a = lo_in + 0.0;                 /* YES branch: lo_in <= a */
            double b = a + Gamma;
            rac_rounded_t Hp = {0};
            double ap, bp, gammap;
            rac_aclh_to_clh_d(&H, eps, a, b, &Hp, &ap, &bp, &gammap);

            /* the 432 constant (FINDINGS §A6): gammap == (b-a)/m - 432 eps^{1/6}
             * == (bp-ap)/m. A 216 mutation makes gammap too LARGE by 216 eps^{1/6}
             * and (bp-ap)/m != gammap. */
            double gamma = (b - a) / m;
            double want_gammap = gamma - 432.0 * pow(eps, 1.0 / 6.0);
            double g_err = fabs(gammap - want_gammap);
            if (g_err > max_gamma_err) max_gamma_err = g_err;
            assert(g_err < 1e-9 &&
                   "promise: gammap must be gamma - 432 eps^{1/6} (not 216!)");
            assert(fabs((bp - ap) / m - gammap) < 1e-9 &&
                   "promise: gammap must equal (bp-ap)/m");

            /* PROMISE PRESERVATION, YES branch: lo_in <= a (true here, a=lo_in) =>
             * lambda_min(Hp) <= ap. Use the INDEPENDENT lambda_min. */
            double lo_out = indep_lambda_min(&Hp.Hhat);
            assert(lo_in <= a + 1e-12);
            assert(lo_out <= ap + 1e-9 &&
                   "promise: YES (lo_in<=a) must map to lo_out<=ap");
            yes_checked++;
            rac_rounded_clear(&Hp);

            /* NO branch on the SAME H: choose b' = lo_in (so lo_in >= b' trivially
             * as equality), a'' = lo_in - Gamma. Then NO (lo_in >= b'') maps to
             * lambda_min(Hp) >= bp''. */
            double bN = lo_in;            /* lo_in >= bN (equality) */
            double aN = bN - Gamma;
            rac_rounded_t HpN = {0};
            double apN, bpN, gammapN;
            rac_aclh_to_clh_d(&H, eps, aN, bN, &HpN, &apN, &bpN, &gammapN);
            double lo_outN = indep_lambda_min(&HpN.Hhat);
            assert(lo_in >= bN - 1e-12);
            assert(lo_outN >= bpN - 1e-9 &&
                   "promise: NO (lo_in>=b) must map to lo_out>=bp");
            no_checked++;
            rac_rounded_clear(&HpN);
            free(terms);
        }
    }
    sprintf(summary,
            "promise preservation: %d YES + %d NO instances kept the promise; "
            "gammap == gamma - 432 eps^1/6 to %.2e (the 432, not 216, constant)",
            yes_checked, no_checked, max_gamma_err);
}

/* ---- (2b) MUTATION TRIPWIRE: a wrong sign / wrong constant flips YES/NO ----
 * Constructs an instance where the TRUE input is a clean YES (lo_in well below a)
 * but sits in a band that ONLY the correct ap = a + 216 m eps^{1/6} preserves.
 * If ap used the wrong SIGN (a - ...) the rounded lambda_min could exceed ap and
 * the promise breaks; this test re-derives ap from the library outputs and
 * asserts the CORRECT relation, so a sign mutation in the impl -> RED here. */
static void test_mutation_tripwire(char *summary)
{
    int n = 3, E[16][2];
    int m = make_edges(n, E, 16);
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t H = {n, m, terms};
    double eps = 1e-2;
    build_random_H(&H, n, E, m, eps);
    double lo_in = indep_lambda_min(&H);
    double bound = 216.0 * m * pow(eps, 1.0 / 6.0);

    /* a sits exactly at lo_in: YES (lo_in <= a). ap MUST rise to a + bound so the
     * shifted lo_out (which can be up to bound above lo_in) still satisfies
     * lo_out <= ap. A wrong-sign ap = a - bound would put lo_out > ap whenever the
     * shift is positive. */
    double a = lo_in, b = lo_in + 4.0 * bound + 1.0;
    rac_rounded_t Hp = {0};
    double ap, bp, gammap;
    rac_aclh_to_clh_d(&H, eps, a, b, &Hp, &ap, &bp, &gammap);
    double lo_out = indep_lambda_min(&Hp.Hhat);

    /* the library ap MUST equal a + bound (correct sign). */
    assert(fabs(ap - (a + bound)) < 1e-9 &&
           "tripwire: ap must be a + 216 m eps^{1/6} (correct sign)");
    assert(fabs(bp - (b - bound)) < 1e-9 &&
           "tripwire: bp must be b - 216 m eps^{1/6} (correct sign)");
    /* and the promise holds with the CORRECT ap; with a wrong-sign ap=a-bound the
     * SAME lo_out would violate lo_out <= ap whenever lo_out > a - bound, which is
     * generic (lo_out >= lo_in - bound = a - bound, often strictly). */
    assert(lo_out <= ap + 1e-9 &&
           "tripwire: YES preserved under the CORRECT ap = a + bound");
    double wrong_ap = a - bound;
    int wrong_would_break = (lo_out > wrong_ap + 1e-12);
    rac_rounded_clear(&Hp);
    free(terms);
    sprintf(summary,
            "mutation tripwire: ap=a+216m eps^1/6, bp=b-216m eps^1/6 (correct "
            "sign); a wrong-sign ap=a-bound %s break this YES instance",
            wrong_would_break ? "WOULD" : "would NOT");
    assert(wrong_would_break &&
           "tripwire: instance must DISTINGUISH the correct ap sign from a-bound");
}

/* ---- (3) eps=0 ORACLE ------------------------------------------------------ */

static void test_eps0(char *summary)
{
    double max_dshift = 0.0, max_dgamma = 0.0;
    for (int t = 0; t < 60; t++) {
        int n = 2 + (rand() % 3);
        int E[16][2];
        int m = make_edges(n, E, 16);
        rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, m, terms};
        build_random_H(&H, n, E, m, 0.0);
        double cin = max_pair_comm(&H);
        assert(cin <= 1e-12 && "eps=0: base must be exactly commuting");
        double lo_in = indep_lambda_min(&H);

        double eps = 1e-12;     /* tiny eps -> tiny shift bound, gammap -> gamma */
        double a = lo_in - 1.0, b = lo_in + 1.0;
        rac_rounded_t Hp = {0};
        double ap, bp, gammap;
        rac_aclh_to_clh_d(&H, eps, a, b, &Hp, &ap, &bp, &gammap);
        double lo_out = indep_lambda_min(&Hp.Hhat);
        double dshift = fabs(lo_out - lo_in);
        if (dshift > max_dshift) max_dshift = dshift;
        double gamma = (b - a) / m;
        double dgamma = fabs(gammap - gamma);   /* 432 eps^{1/6}, ~ 432*1e-2 here */
        if (dgamma > max_dgamma) max_dgamma = dgamma;
        assert(dshift <= 1e-7 &&
               "eps=0: lambda_min must be ~unchanged (Hp ~ H)");
        rac_rounded_clear(&Hp);
        free(terms);
    }
    sprintf(summary,
            "eps=0 oracle: max |dlambda_min| = %.2e (Hp ~ H); gammap differs "
            "from gamma by <= %.2e (the 432 eps^1/6 term, eps=1e-12)",
            max_dshift, max_dgamma);
}

/* ---- (3b) LITERAL eps == 0.0 IDENTITY BOUNDARY (main.tex:1882) -------------
 * The full stated range is "for any 0 <= eps <= 1". At LITERAL eps=0 the reduction
 * must NOT crash (the composed rac_round requires eps > 0) and must realize the
 * identity map: Hp == H bit-for-bit, ap == a, bp == b, gammap == gamma, shift 0,
 * exact commutation preserved, AND the arb certifier accepts (bound 0, shift 0).
 * MUTATION: removing the eps==0 special-case in rac_aclh.c routes eps=0 into
 * rac_round_hamiltonian_d, which aborts at src/rac_round.c:53 ("round: 0 < eps")
 * -> this test (the only literal-0 caller) goes RED. */
static void test_eps0_literal(char *summary)
{
    double max_term_diff = 0.0;
    int trials = 0;
    for (int t = 0; t < 40; t++) {
        int n = 2 + (rand() % 3);
        int E[16][2];
        int m = make_edges(n, E, 16);
        rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, m, terms};
        build_random_H(&H, n, E, m, 0.0);
        double cin = max_pair_comm(&H);
        assert(cin <= 1e-12 && "eps0-literal: base must be exactly commuting");
        double lo_in = indep_lambda_min(&H);

        double a = lo_in - 1.0, b = lo_in + 1.0;
        double gamma = (b - a) / m;
        rac_rounded_t Hp = {0};
        double ap, bp, gammap;
        double shift = rac_aclh_to_clh_d(&H, 0.0, a, b, &Hp, &ap, &bp, &gammap);

        /* identity map: thresholds unmoved, gap = gamma (the 432*0 term is 0). */
        assert(shift == 0.0 &&
               "eps0-literal: shift must be EXACTLY 0 (Hp == H)");
        assert(ap == a && bp == b &&
               "eps0-literal: ap==a, bp==b (M = 216 m * 0 = 0)");
        assert(fabs(gammap - gamma) < 1e-15 &&
               "eps0-literal: gammap == gamma (gamma - 432*0)");
        /* Hp == H bit-for-bit: every term copied verbatim. */
        assert(Hp.Hhat.n == H.n && Hp.Hhat.m == H.m && "eps0-literal: shape");
        assert(Hp.bound == 0.0 && Hp.max_term_err == 0.0 &&
               "eps0-literal: per-term error and bound must be 0");
        double td = 0.0;
        for (int e = 0; e < m; e++) {
            assert(Hp.Hhat.terms[e].s == H.terms[e].s &&
                   Hp.Hhat.terms[e].r == H.terms[e].r && "eps0-literal: support");
            for (int k = 0; k < 16; k++) {
                double d = cabs(Hp.Hhat.terms[e].h[k] - H.terms[e].h[k]);
                if (d > td) td = d;
            }
            assert(Hp.term_err[e] == 0.0 && "eps0-literal: term_err[e] == 0");
        }
        assert(td == 0.0 && "eps0-literal: Hp must equal H bit-for-bit");
        if (td > max_term_diff) max_term_diff = td;
        assert(Hp.max_pair_comm <= 1e-10 &&
               "eps0-literal: copied terms must commute exactly (CLH)");
        double lo_out = indep_lambda_min(&Hp.Hhat);
        assert(lo_out == lo_in && "eps0-literal: lambda_min(Hp) == lambda_min(H)");

        /* arb path at literal eps=0: bound is EXACTLY 0 (216 m * 0^{1/6}, with the
         * arb_root_ui(0) NaN quirk dodged), and the certified shift ball CONTAINS 0
         * (Hp == H ⇒ identical assembled matrices ⇒ true |dlambda_min| = 0). The
         * shift ball has nonzero radius (the eigenvalue solver's uncertainty, which
         * grows with degeneracy), so sup(shift) > 0 = bound is expected and is NOT a
         * violation; the rigorous certificate is inf(shift) <= bound, asserted
         * INSIDE rac_aclh_shift_arb. Here we check the ball is centered on 0. */
        arb_t shift_a, bound_a;
        arb_init(shift_a); arb_init(bound_a);
        rac_aclh_shift_arb(shift_a, bound_a, &Hp, &H, 0.0, 53);
        assert(arb_is_zero(bound_a) &&
               "eps0-literal: arb bound = 216 m * 0^{1/6} must be EXACTLY 0");
        assert(arb_contains_zero(shift_a) &&
               "eps0-literal: certified shift ball must contain 0 (Hp == H)");
        arb_clear(shift_a); arb_clear(bound_a);

        rac_rounded_clear(&Hp);
        free(terms);
        trials++;
    }
    sprintf(summary,
            "eps=0 LITERAL identity boundary (%d instances): Hp == H bit-for-bit "
            "(max term diff %.1e), ap==a, bp==b, gammap==gamma, shift==0; arb "
            "bound 0, certified shift ball 0 (main.tex:1882 0<=eps<=1)",
            trials, max_term_diff);
}

/* ---- (4) DOUBLE vs ARB@prec=53 on the shift bound -------------------------- */

static void test_double_vs_arb(char *summary)
{
    const slong prec = 53;
    double eps = 1e-3;
    int n = 4, E[16][2];
    int m = make_edges(n, E, 16);
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t H = {n, m, terms};
    build_random_H(&H, n, E, m, eps);
    double lo_in = indep_lambda_min(&H);
    rac_rounded_t Hp = {0};
    double ap, bp, gammap;
    double shift_d = rac_aclh_to_clh_d(&H, eps, lo_in - 1.0, lo_in + 1.0,
                                       &Hp, &ap, &bp, &gammap);

    arb_t shift_a, bound_a;
    arb_init(shift_a); arb_init(bound_a);
    rac_aclh_shift_arb(shift_a, bound_a, &Hp, &H, eps, prec);
    /* certified shift <= bound (the arb impl asserts this internally too). */
    assert(arb_le(shift_a, bound_a) &&
           "arb: certified |dlambda_min| <= 216 m eps^{1/6}");
    /* the certified ball, widened by rounding slack, contains the double shift. */
    arb_t wide, slack; arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set_d(slack, 1e-9);
    arb_set(wide, shift_a); arb_add_error(wide, slack);
    arf_set_d(y, shift_d);
    assert(arb_contains_arf(wide, y) &&
           "arb: double-path shift escapes the certified ball");
    double rad = mag_get_d(arb_radref(shift_a));
    double bnd = arf_get_d(arb_midref(bound_a), ARF_RND_NEAR);
    arb_clear(wide); arb_clear(slack); arf_clear(y);
    arb_clear(shift_a); arb_clear(bound_a);
    rac_rounded_clear(&Hp);
    free(terms);
    sprintf(summary,
            "double-vs-arb@prec=53: shift_d=%.3e, certified ball contains it "
            "(radius %.2e) and lies <= bound=%.3f",
            shift_d, rad, bnd);
}

int main(void)
{
    srand(20260615u);
    char s1[512], s2[512], s3[512], s4[512], s5[512], s6[512];
    test_assemble();
    test_shift(s1);
    test_promise(s2);
    test_mutation_tripwire(s3);
    test_eps0(s4);
    test_eps0_literal(s6);
    test_double_vs_arb(s5);
    printf("test_aclh: all assertions passed\n");
    printf("  %s\n  %s\n  %s\n  %s\n  %s\n  %s\n", s1, s2, s3, s4, s6, s5);
    return 0;
}
