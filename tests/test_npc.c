/* test_npc.c — cross-checks for corollary:NP-Containment (main.tex:1896), the
 * (gamma,eps)-2-ACLH in NP when gamma - 432 eps^{1/6} >= 1/poly(n). Written BEFORE
 * the impl (TDD, CLAUDE.md Rule 7); every assertion checks a VALUE or a paper
 * (in)equality, never "no crash" (Rule 5). This is a LIGHT corollary: it composes
 * the reduction (bead .3, rac_aclh_to_clh_d) with the EXTERNAL Bravyi-Vyalyi
 * CLH-in-NP (thm:clh-in-np), so the certifiable content is the threshold ARITHMETIC
 * (gammap = gamma - 432 eps^{1/6}), the NP-witness EXISTENCE (Hhat exactly
 * commutes), and the NP DECISION (gammap >= thr).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1896-1902):
 *   "The (gamma, eps)-2-ACLH promise problem is in NP when
 *    gamma - 432 eps^{1/6} >= 1/poly(n)."
 *   "This is a direct consequence of [thm:aclh-to-clh-reduction] and
 *    [thm:clh-in-np]."
 *
 * THE CROSS-CHECKS (Rule 6, written before the code):
 *  (1) NP-WITNESS EXISTENCE + gammap on the §A3 triangle + random small-n: the
 *      reduced Hhat EXACTLY commutes (max pairwise commutator ~ 0, verified via
 *      rac_opnxn on the lifted commutators) -- so a Bravyi-Vyalyi common-eigenbasis
 *      witness exists -- AND gammap == gamma - 432 eps^{1/6} == (b-a)/m - 432 eps^{1/6}.
 *  (2) THRESHOLD DECISION FLIPS correctly across thr: with gammap fixed, the verdict
 *      gammap >= thr is TRUE for thr just below gammap and FALSE just above, and the
 *      reported margin = gammap - thr changes sign exactly at thr = gammap.
 *  (3) eps=0 ORACLE: H already exactly commuting -> gammap == gamma (the 432 eps^{1/6}
 *      term -> 0), and the verdict reduces to gamma >= thr. LITERAL eps == 0.0
 *      (main.tex:1882 "for any 0 <= eps <= 1") runs the identity-map boundary.
 *
 * MUTATION (proven to bite in the report): 216 instead of 432 in gammap makes
 * gammap too LARGE by 216 eps^{1/6}; a BORDERLINE instance with thr set strictly
 * between the 216-gap and the 432-gap then MISCLASSIFIES (the 216 mutant says
 * in_np=1, the correct 432 says in_np=0) -> test_borderline goes RED. A wrong
 * threshold DIRECTION (gammap <= thr) flips every clean YES/NO -> RED.
 */
#define LAPACK_COMPLEX_C99
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "rac/rac_npc.h"
#include "rac/rac_opnxn.h"
#include "rac/rac_round.h"

/* ---- helpers (same construction recipe as test_aclh.c, self-contained) ----- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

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

/* lift a 4x4 term on (s,r) into the union-of-supports operator, then commutator
 * norm of two terms (identical math to test_aclh.c pair_comm_norm). */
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

static int make_edges(int n, int (*E)[2], int max_edges)
{
    int m = 0;
    for (int s = 0; s < n && m < max_edges; s++)
        for (int r = s + 1; r < n && m < max_edges; r++)
            if ((rand() & 3) != 0) { E[m][0] = s; E[m][1] = r; m++; }
    if (m == 0) { E[0][0] = 0; E[0][1] = 1; m = 1; }
    return m;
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

/* ---- (1) NP-WITNESS EXISTENCE + gammap arithmetic -------------------------- */

static void test_witness_and_gammap(char *summary)
{
    double worst_comm = 0.0, worst_gerr = 0.0;
    int trials = 0;

    /* §A3 triangle (n=3). */
    {
        rac_term_t terms[3];
        rac_hamiltonian_t H;
        build_triangle(&H, terms);
        double eps = 1e-6, a = -1.0, b = 1.0;
        rac_npc_t out;
        rac_npc_in_np_d(&out, &H, eps, a, b, 1e-9);
        double want_gamma = (b - a) / H.m;
        double want_gammap = want_gamma - 432.0 * pow(eps, 1.0 / 6.0);
        assert(fabs(out.gamma - want_gamma) < 1e-12 &&
               "triangle: gamma must be (b-a)/m");
        assert(fabs(out.gammap - want_gammap) < 1e-9 &&
               "triangle: gammap must be gamma - 432 eps^{1/6} (not 216!)");
        /* NP-witness existence: the reduced Hhat exactly commutes (so a
         * Bravyi-Vyalyi common-eigenbasis certificate exists). */
        assert(out.max_pair_comm <= 1e-9 &&
               "triangle: reduced Hhat must EXACTLY commute (NP witness exists)");
        if (out.max_pair_comm > worst_comm) worst_comm = out.max_pair_comm;
        double gerr = fabs(out.gammap - want_gammap);
        if (gerr > worst_gerr) worst_gerr = gerr;
        trials++;
    }

    /* random small-n. */
    const double epslist[3] = {1e-2, 1e-3, 1e-4};
    for (int ei = 0; ei < 3; ei++) {
        double eps = epslist[ei];
        for (int t = 0; t < 50; t++) {
            int n = 2 + (rand() % 3);
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            double cin = build_random_H(&H, n, E, m, eps);
            assert(cin <= eps + 1e-12 &&
                   "construction: input must satisfy ||[h_I,h_J]|| <= eps");
            double a = -2.0, b = 2.0;
            rac_npc_t out;
            rac_npc_in_np_d(&out, &H, eps, a, b, 1e-9);
            double want_gammap = (b - a) / m - 432.0 * pow(eps, 1.0 / 6.0);
            assert(fabs(out.gammap - want_gammap) < 1e-9 &&
                   "random: gammap must be gamma - 432 eps^{1/6}");
            assert(out.max_pair_comm <= 1e-9 &&
                   "random: reduced Hhat must EXACTLY commute (NP witness exists)");
            if (out.max_pair_comm > worst_comm) worst_comm = out.max_pair_comm;
            double gerr = fabs(out.gammap - want_gammap);
            if (gerr > worst_gerr) worst_gerr = gerr;
            free(terms);
            trials++;
        }
    }
    sprintf(summary,
            "NP-witness + gammap (%d instances): reduced Hhat exactly commutes "
            "(max pair commutator %.2e ~ 0) and gammap == gamma - 432 eps^1/6 to "
            "%.2e (the 432, not 216)",
            trials, worst_comm, worst_gerr);
}

/* ---- (2) THRESHOLD DECISION flips correctly across thr --------------------- */

static void test_decision_flip(char *summary)
{
    int n = 3, E[16][2];
    int m = make_edges(n, E, 16);
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t H = {n, m, terms};
    /* eps tiny so 432 eps^{1/6} = 0.432 << gamma, keeping gammap > 0. (eps^{1/6}
     * grows fast as eps -> moderate: at eps=1e-4 the bound is ~93, swamping any
     * O(1) gap; the corollary's regime is gamma >> 432 eps^{1/6}, main.tex:1898.) */
    double eps = 1e-18;
    build_random_H(&H, n, E, m, eps);

    /* choose a,b so gamma = (b-a)/m is comfortably above 432 eps^{1/6} = 0.432,
     * hence gammap > 0. With b-a = 6 and m <= 3, gamma >= 2 > 0.432. */
    double a = -3.0, b = 3.0;
    double gammap_ref;
    {
        rac_npc_t probe;
        rac_npc_in_np_d(&probe, &H, eps, a, b, 1e-12);
        gammap_ref = probe.gammap;
        assert(gammap_ref > 0.0 && "decision: gammap must be positive here");
    }
    double d = 1e-3 * fabs(gammap_ref) + 1e-9;  /* a small offset */

    /* thr just BELOW gammap -> in_np = 1, margin > 0. */
    rac_npc_t lo;
    int v_lo = rac_npc_in_np_d(&lo, &H, eps, a, b, gammap_ref - d);
    assert(v_lo == 1 && lo.in_np == 1 &&
           "decision: thr < gammap must give in_np = 1");
    assert(lo.margin > 0.0 && "decision: margin = gammap - thr > 0 when in NP");
    assert(fabs(lo.margin - (gammap_ref - (gammap_ref - d))) < 1e-12 &&
           "decision: margin must equal gammap - thr exactly");

    /* thr just ABOVE gammap -> in_np = 0, margin < 0. */
    rac_npc_t hi;
    int v_hi = rac_npc_in_np_d(&hi, &H, eps, a, b, gammap_ref + d);
    assert(v_hi == 0 && hi.in_np == 0 &&
           "decision: thr > gammap must give in_np = 0");
    assert(hi.margin < 0.0 && "decision: margin < 0 when NOT in NP");

    /* thr EXACTLY at gammap -> boundary is inclusive (>=), so in_np = 1, margin 0. */
    rac_npc_t eq;
    int v_eq = rac_npc_in_np_d(&eq, &H, eps, a, b, gammap_ref);
    assert(v_eq == 1 && eq.in_np == 1 &&
           "decision: gammap >= thr is INCLUSIVE at thr == gammap (main.tex:1898)");
    assert(fabs(eq.margin) < 1e-15 && "decision: margin == 0 at the boundary");

    free(terms);
    sprintf(summary,
            "threshold decision: gammap=%.4f; thr-d -> in_np=1 (margin>0), thr+d -> "
            "in_np=0 (margin<0), thr==gammap -> in_np=1 (>= inclusive)",
            gammap_ref);
}

/* ---- (2b) BORDERLINE: distinguishes the 432 constant from a 216 mutation ---
 * Sets thr strictly BETWEEN the (wrong) 216-reduced gap and the (correct)
 * 432-reduced gap. The correct gammap = gamma - 432 eps^{1/6} < thr -> in_np = 0;
 * a 216 MUTANT would compute gamma - 216 eps^{1/6} > thr -> in_np = 1. So this
 * instance MISCLASSIFIES under the mutation -> RED. */
static void test_borderline(char *summary)
{
    int n = 3, E[16][2];
    int m = make_edges(n, E, 16);
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t H = {n, m, terms};
    double eps = 1e-3;
    build_random_H(&H, n, E, m, eps);

    double e16 = pow(eps, 1.0 / 6.0);
    /* pick a,b so the CORRECT gammap = gamma - 432 e16 is slightly NEGATIVE-of-thr
     * while the 216 mutant gap gamma - 216 e16 is ABOVE thr. Concretely set
     * gamma = 324 e16 + thr*m-scale... simplest: choose Gamma=(b-a) so that
     * gamma = (b-a)/m sits at 324 e16, the MIDPOINT of {216 e16, 432 e16}. Then:
     *   correct gammap = 324 e16 - 432 e16 = -108 e16  (< any positive thr),
     *   216 mutant     = 324 e16 - 216 e16 = +108 e16  (> a small positive thr). */
    double gamma_target = 324.0 * e16;
    double Gamma = gamma_target * m;        /* b - a = m * gamma */
    double a = -Gamma / 2.0, b = Gamma / 2.0;
    double thr = 50.0 * e16;                /* 0 < thr < 108 e16: separates them */

    rac_npc_t out;
    int v = rac_npc_in_np_d(&out, &H, eps, a, b, thr);
    double correct_gammap = gamma_target - 432.0 * e16;   /* = -108 e16 < 0 < thr */
    double mutant_gammap  = gamma_target - 216.0 * e16;   /* = +108 e16 > thr */
    assert(fabs(out.gammap - correct_gammap) < 1e-9 &&
           "borderline: gammap must be the CORRECT gamma - 432 eps^{1/6}");
    /* correct verdict: gammap (negative) < thr (positive) -> NOT in NP. */
    assert(v == 0 && out.in_np == 0 &&
           "borderline: correct 432 gives gammap < thr -> in_np = 0");
    /* the 216 mutant would say in_np = 1: the verdict must DISTINGUISH them. */
    int mutant_would_say = (mutant_gammap >= thr) ? 1 : 0;
    assert(mutant_would_say == 1 &&
           "borderline: a 216 mutant WOULD misclassify this instance (in_np=1)");
    assert(mutant_would_say != out.in_np &&
           "borderline: instance must SEPARATE the 432 verdict from the 216 mutant");
    free(terms);
    sprintf(summary,
            "borderline 432-vs-216: gamma=324 eps^1/6, thr=50 eps^1/6; correct "
            "gammap=%.3e<thr -> in_np=0, a 216 mutant=%.3e>=thr -> in_np=1 (RED)",
            correct_gammap, mutant_gammap);
}

/* ---- (3) eps=0 ORACLE ------------------------------------------------------ */

static void test_eps0(char *summary)
{
    double max_dgamma = 0.0;
    int trials = 0;
    for (int t = 0; t < 40; t++) {
        int n = 2 + (rand() % 3);
        int E[16][2];
        int m = make_edges(n, E, 16);
        rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, m, terms};
        build_random_H(&H, n, E, m, 0.0);
        double cin = max_pair_comm(&H);
        assert(cin <= 1e-12 && "eps=0: base must be exactly commuting");

        double a = -2.0, b = 2.0;
        double gamma = (b - a) / m;
        /* LITERAL eps == 0.0 (main.tex:1882): identity map, gammap == gamma. The
         * verdict reduces to gamma >= thr. Choose thr below gamma -> in_np = 1. */
        double thr = 0.5 * gamma;
        rac_npc_t out;
        int v = rac_npc_in_np_d(&out, &H, 0.0, a, b, thr);
        assert(out.gammap == gamma &&
               "eps=0: gammap must EQUAL gamma (432 * 0 = 0, identity map)");
        assert(out.max_pair_comm <= 1e-10 &&
               "eps=0: input already commutes -> reduced Hhat == H commutes");
        assert(v == 1 && out.in_np == 1 &&
               "eps=0: gamma >= thr (thr = gamma/2) -> in_np = 1");
        double dg = fabs(out.gammap - gamma);
        if (dg > max_dgamma) max_dgamma = dg;
        free(terms);
        trials++;
    }
    sprintf(summary,
            "eps=0 LITERAL identity oracle (%d instances): gammap == gamma exactly "
            "(max |gammap-gamma| = %.1e), reduced Hhat commutes, gamma>=gamma/2 -> "
            "in_np=1 (main.tex:1882 0<=eps<=1)",
            trials, max_dgamma);
}

/* ---- (4) poly threshold helper -------------------------------------------- */

static void test_poly_threshold(char *summary)
{
    /* 1/poly(n) for the n^{-c} family (KKR gap form, main.tex:1181). */
    assert(fabs(rac_npc_poly_threshold(4, 1.0) - 0.25) < 1e-15 &&
           "poly_threshold: 1/n^1 at n=4 is 0.25");
    assert(fabs(rac_npc_poly_threshold(2, 3.0) - 0.125) < 1e-15 &&
           "poly_threshold: 1/n^3 at n=2 is 0.125");
    /* monotone decreasing in n and in c; always positive (admissible). */
    assert(rac_npc_poly_threshold(8, 2.0) < rac_npc_poly_threshold(4, 2.0) &&
           "poly_threshold: larger n -> smaller threshold");
    assert(rac_npc_poly_threshold(4, 3.0) < rac_npc_poly_threshold(4, 1.0) &&
           "poly_threshold: larger c -> smaller threshold");
    assert(rac_npc_poly_threshold(10, 4.0) > 0.0 &&
           "poly_threshold: threshold must be strictly positive (admissible)");
    sprintf(summary,
            "poly threshold: 1/n^c (KKR form); 1/4^1=0.25, 1/2^3=0.125, monotone "
            "decreasing in n and c, always > 0");
}

int main(void)
{
    srand(20260615u);
    char s1[512], s2[512], s3[512], s4[512], s5[512];
    test_witness_and_gammap(s1);
    test_decision_flip(s2);
    test_borderline(s3);
    test_eps0(s4);
    test_poly_threshold(s5);
    printf("test_npc: all assertions passed\n");
    printf("  %s\n  %s\n  %s\n  %s\n  %s\n", s1, s2, s3, s4, s5);
    return 0;
}
