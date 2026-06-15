/* test_hamsim.c — cross-checks for sketch:ham-sim (main.tex:1975), the faster-
 * Hamiltonian-simulation sketch. Written BEFORE the impl (TDD, CLAUDE.md Rule 7);
 * every assertion checks a VALUE or a paper (in)equality, never "no crash" (Rule 5).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1977-1989):
 *   "Our rounding says that  H = H' + Delta,  where H' is a commuting Hamiltonian
 *    with ||H'|| := alpha_A <= m, and Delta is a local Hamiltonian with
 *    ||Delta|| := alpha_B <= 216 m eps^{1/6}. ... we apply Theorem 7 from
 *    [low2018hamiltonian] with H' as the 'fast' part and Delta as the slow part.
 *    ... gate complexity O(alpha_B t (C_B + C_A) polylog(...)) ... putting this
 *    together ... we get a gate complexity of  ~O(m(T_block + m) eps^{1/6} t).
 *    The important feature of this expression is that it scales in the norm of
 *    Delta and the commutator error, rather than in the total norm of H."
 *
 * THE CERTIFIABLE NUMERIC CONTENT (the sketch is a SKETCH; the Low-Wiebe
 * simulation circuit itself is EXTERNAL/out of scope). What we certify is the
 * DECOMPOSITION and its two norm bounds — the only quantitative claims the sketch
 * makes that descend from THE HEADLINE rounding:
 *   - H = Hat-H + Delta exactly (Delta_I = h_I - hat_h_I per term);
 *   - alpha_B = ||Delta_full|| <= 216 m eps^{1/6}   (eq:rounding-error itself);
 *   - alpha_A = ||Hat-H_full||.
 *
 * THE alpha_A BOUND (FINDINGS §F5). The sketch ASSERTS alpha_A <= m without
 * derivation; the RIGOROUS bound (triangle inequality on the m unit-norm rounded
 * terms, each ||hat_h_I|| <= ||h_I|| + 216 eps^{1/6} <= 1 + 216 eps^{1/6}) is
 * alpha_A <= m(1 + 216 eps^{1/6}). The speedup depends ONLY on alpha_B (the
 * scaling is in ||Delta||, not ||H'||), so the looseness is harmless. We assert
 * the RIGOROUS m(1+216 eps^{1/6}) bound and, separately, REPORT whether the
 * paper's tighter alpha_A <= m happens to hold on each instance (it generally
 * does, since the rounded terms shrink degenerate blocks to multiples of I).
 *
 * THE CROSS-CHECKS (Rule 6, written before the code):
 *  (1) NORM BOUNDS (the bounds the sketch rests on, Law 3): on the §A3 triangle
 *      (n=3) AND random small-n (n=2..4) pairwise-eps-almost-commuting Hamiltonians,
 *      alpha_B = ||Delta_full|| <= 216 m eps^{1/6} and
 *      alpha_A = ||Hat-H_full|| <= m(1 + 216 eps^{1/6}), measured via an INDEPENDENT
 *      assemble-then-zheev reference (rac_opnxn on the assembled 2^n operators).
 *  (2) EXACT DECOMPOSITION: H = Hat-H + Delta, per-term (h_I == hat_h_I + Delta_I to
 *      ~1e-12) AND assembled (||H_full - (Hat_full + Delta_full)|| ~ 0).
 *  (3) eps=0 ORACLE: tiny eps -> Delta ~ 0, alpha_B ~ 0 (and -> 0 as eps -> 0).
 *  (4) GATE-COMPLEXITY SHAPE (the EXTERNAL Low-Wiebe formula, DOCUMENTED not
 *      proved): the leading scaling ~m(T_block+m) eps^{1/6} t is positive, grows
 *      in m, grows in T_block, grows in t, and SHRINKS as eps shrinks (the headline
 *      feature: it scales in the commutator error eps^{1/6}, not in ||H||).
 *
 * MUTATION (proven to bite in the report): the alpha_B spec constant 216 in
 * rac_hamsim.c. The paper's 216 is a WORST-CASE theoretical constant; the realized
 * alpha_B/(m eps^{1/6}) on the algorithm's actual output tops out near 3.9 (a ~55x
 * margin), so a 216 -> 100 mutation is NOT witnessable by any realizable input. The
 * GENUINELY load-bearing, exercisable form of the claim is the constant the output
 * actually approaches: a mutant 216 -> 2.0 makes a witness exceed 2.0 m eps^{1/6},
 * so the in-impl assert alpha_B <= bound fires -> RED. The tripwire SEARCHES a
 * self-seeded n=3, eps=1e-2 sweep (where the ratio peaks) for such a witness and
 * REPORTS the realized worst ratio + the 216 looseness (paper/FINDINGS.md §O1).
 */
#define LAPACK_COMPLEX_C99
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/arb.h>

#include "rac/rac_aclh.h"
#include "rac/rac_hamsim.h"
#include "rac/rac_opnxn.h"
#include "rac/rac_round.h"

/* ---- helpers (mirror test_aclh.c construction, kept self-contained) -------- */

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

static int make_edges(int n, int (*E)[2], int max_edges)
{
    int m = 0;
    for (int s = 0; s < n && m < max_edges; s++)
        for (int r = s + 1; r < n && m < max_edges; r++)
            if ((rand() & 3) != 0) { E[m][0] = s; E[m][1] = r; m++; }
    if (m == 0) { E[0][0] = 0; E[0][1] = 1; m = 1; }
    return m;
}

/* INDEPENDENT reference lift: add a 4x4 term on (s,r) into the FULL 2^n Hermitian
 * (qubit 0 = HIGH bit), identity on absent qubits. Mirrors rac_aclh_assemble_full_d
 * so the test does not lean on the lib assembler for its oracle. */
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

/* INDEPENDENT op-norm of an assembled 2-local Hamiltonian (test reference). */
static double indep_opnorm_full(const rac_hamiltonian_t *H)
{
    int dim = 1 << H->n;
    double _Complex *full = calloc((size_t)dim * dim, sizeof(double _Complex));
    for (int e = 0; e < H->m; e++)
        add_lift(full, H->n, H->terms[e].h, H->terms[e].s, H->terms[e].r);
    double nrm = rac_opnxn_opnorm_herm_d(full, dim);
    free(full);
    return nrm;
}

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

/* ---- §A3 triangle (the main.tex:748 worked example, eps-scaled) ------------- */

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

/* ---- (1) NORM BOUNDS on triangle + random  (the spec, Law 3) ---------------- */

static void test_norm_bounds(char *summary)
{
    double worst_B = 0.0;       /* alpha_B / (216 m eps^{1/6}) */
    double worst_A = 0.0;       /* alpha_A / (m(1+216 eps^{1/6})) */
    int paper_A_holds = 0, trials = 0;
    double max_dec_resid = 0.0;

    /* §A3 triangle (n=3), eps small. */
    {
        rac_term_t terms[3];
        rac_hamiltonian_t H;
        build_triangle(&H, terms);
        double eps = 1e-6;
        rac_hamsim_t dec = {0};
        rac_hamsim_decompose_d(&dec, &H, eps);

        /* INDEPENDENT references on the assembled 2^n operators. */
        double iB = indep_opnorm_full(&dec.Delta);
        double iA = indep_opnorm_full(&dec.Hhat.Hhat);
        double bound_B = 216.0 * H.m * pow(eps, 1.0 / 6.0);
        double bound_A = (double)H.m * (1.0 + 216.0 * pow(eps, 1.0 / 6.0));
        assert(iB <= bound_B + 1e-9 &&
               "triangle: alpha_B = ||Delta|| <= 216 m eps^{1/6} VIOLATED");
        assert(iA <= bound_A + 1e-9 &&
               "triangle: alpha_A = ||Hat-H|| <= m(1+216 eps^{1/6}) VIOLATED");
        assert(fabs(dec.alpha_B - iB) < 1e-9 &&
               "triangle: library alpha_B must match the independent reference");
        assert(fabs(dec.alpha_A - iA) < 1e-9 &&
               "triangle: library alpha_A must match the independent reference");
        if (iB / bound_B > worst_B) worst_B = iB / bound_B;
        if (iA / bound_A > worst_A) worst_A = iA / bound_A;
        if (dec.alpha_A <= (double)H.m + 1e-9) paper_A_holds++;
        if (dec.decomp_resid > max_dec_resid) max_dec_resid = dec.decomp_resid;
        rac_hamsim_clear(&dec);
        trials++;
    }

    const double epslist[3] = {1e-2, 1e-3, 1e-4};
    for (int ei = 0; ei < 3; ei++) {
        double eps = epslist[ei];
        for (int t = 0; t < 60; t++) {
            int n = 2 + (rand() % 3);
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            double cin = build_random_H(&H, n, E, m, eps);
            assert(cin <= eps + 1e-12 &&
                   "construction: input must satisfy ||[h_I,h_J]|| <= eps");
            rac_hamsim_t dec = {0};
            rac_hamsim_decompose_d(&dec, &H, eps);

            double iB = indep_opnorm_full(&dec.Delta);
            double iA = indep_opnorm_full(&dec.Hhat.Hhat);
            double bound_B = 216.0 * m * pow(eps, 1.0 / 6.0);
            double bound_A = (double)m * (1.0 + 216.0 * pow(eps, 1.0 / 6.0));
            assert(iB <= bound_B + 1e-9 &&
                   "random: alpha_B = ||Delta|| <= 216 m eps^{1/6} VIOLATED");
            assert(iA <= bound_A + 1e-9 &&
                   "random: alpha_A = ||Hat-H|| <= m(1+216 eps^{1/6}) VIOLATED");
            assert(fabs(dec.alpha_B - iB) < 1e-9 &&
                   "random: library alpha_B must match the independent reference");
            assert(fabs(dec.alpha_A - iA) < 1e-9 &&
                   "random: library alpha_A must match the independent reference");
            if (iB / bound_B > worst_B) worst_B = iB / bound_B;
            if (iA / bound_A > worst_A) worst_A = iA / bound_A;
            if (dec.alpha_A <= (double)m + 1e-9) paper_A_holds++;
            if (dec.decomp_resid > max_dec_resid) max_dec_resid = dec.decomp_resid;
            rac_hamsim_clear(&dec);
            free(terms);
            trials++;
        }
    }
    sprintf(summary,
            "norm bounds (%d instances, triangle + random n=2..4): max "
            "alpha_B/(216 m eps^1/6) = %.4f, max alpha_A/(m(1+216 eps^1/6)) = "
            "%.4f (both <=1); paper's alpha_A<=m held on %d/%d; max decomp "
            "residual %.1e",
            trials, worst_B, worst_A, paper_A_holds, trials, max_dec_resid);
}

/* ---- (2) EXACT DECOMPOSITION  H = Hat-H + Delta  --------------------------- */

static void test_decomposition(char *summary)
{
    double worst_term = 0.0, worst_full = 0.0;
    int trials = 0;
    const double epslist[3] = {1e-2, 1e-3, 1e-4};
    for (int ei = 0; ei < 3; ei++) {
        double eps = epslist[ei];
        for (int t = 0; t < 40; t++) {
            int n = 2 + (rand() % 3);
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            build_random_H(&H, n, E, m, eps);
            rac_hamsim_t dec = {0};
            rac_hamsim_decompose_d(&dec, &H, eps);

            /* PER-TERM: h_I == hat_h_I + Delta_I bit-for-bit (the definition). */
            for (int e = 0; e < m; e++) {
                assert(dec.Delta.terms[e].s == H.terms[e].s &&
                       dec.Delta.terms[e].r == H.terms[e].r &&
                       "decomp: Delta support must match input");
                for (int k = 0; k < 16; k++) {
                    double _Complex sum = dec.Hhat.Hhat.terms[e].h[k] +
                                          dec.Delta.terms[e].h[k];
                    double d = cabs(H.terms[e].h[k] - sum);
                    if (d > worst_term) worst_term = d;
                    assert(d < 1e-12 &&
                           "decomp: h_I != hat_h_I + Delta_I (per-term)");
                }
            }
            /* ASSEMBLED: ||H_full - (Hhat_full + Delta_full)|| ~ 0. */
            int dim = 1 << n;
            double _Complex *Hf = calloc((size_t)dim * dim, sizeof(double _Complex));
            double _Complex *Af = calloc((size_t)dim * dim, sizeof(double _Complex));
            double _Complex *Df = calloc((size_t)dim * dim, sizeof(double _Complex));
            for (int e = 0; e < m; e++) {
                add_lift(Hf, n, H.terms[e].h, H.terms[e].s, H.terms[e].r);
                add_lift(Af, n, dec.Hhat.Hhat.terms[e].h,
                         dec.Hhat.Hhat.terms[e].s, dec.Hhat.Hhat.terms[e].r);
                add_lift(Df, n, dec.Delta.terms[e].h,
                         dec.Delta.terms[e].s, dec.Delta.terms[e].r);
            }
            for (int k = 0; k < dim * dim; k++) Hf[k] -= (Af[k] + Df[k]);
            double resid = rac_opnxn_opnorm_herm_d(Hf, dim);
            if (resid > worst_full) worst_full = resid;
            assert(resid < 1e-10 &&
                   "decomp: ||H_full - (Hhat_full + Delta_full)|| must be ~0");
            assert(dec.decomp_resid < 1e-10 &&
                   "decomp: library decomp_resid must be ~0");
            free(Hf); free(Af); free(Df);
            rac_hamsim_clear(&dec);
            free(terms);
            trials++;
        }
    }
    sprintf(summary,
            "exact decomposition (%d instances): H = Hat-H + Delta to max "
            "per-term %.1e, max assembled residual %.1e (~0)",
            trials, worst_term, worst_full);
}

/* ---- (3) eps -> 0 ORACLE: Delta -> 0, alpha_B -> 0 ------------------------- */

static void test_eps_small(char *summary)
{
    /* As eps shrinks, the rounding moves less, so Delta -> 0 and alpha_B -> 0.
     * Both must stay under the spec 216 m eps^{1/6}, AND the realized alpha_B
     * must DECREASE with eps (the headline feature: scaling in the commutator
     * error). Use a FIXED instance family per eps. */
    double prev_alpha_B = 1e9;
    int monotone = 1, trials = 0;
    char tail[160] = "";
    const double epslist[4] = {1e-2, 1e-4, 1e-6, 1e-8};
    for (int ei = 0; ei < 4; ei++) {
        double eps = epslist[ei];
        rac_term_t terms[3];
        rac_hamiltonian_t H;
        build_triangle(&H, terms);   /* same support; only eps changes */
        rac_hamsim_t dec = {0};
        rac_hamsim_decompose_d(&dec, &H, eps);
        double bound_B = 216.0 * H.m * pow(eps, 1.0 / 6.0);
        assert(dec.alpha_B <= bound_B + 1e-9 &&
               "eps-small: alpha_B <= 216 m eps^{1/6} VIOLATED");
        if (dec.alpha_B > prev_alpha_B + 1e-9) monotone = 0;
        prev_alpha_B = dec.alpha_B;
        if (ei == 3) {
            sprintf(tail, "alpha_B(eps=1e-8)=%.3e", dec.alpha_B);
            /* deep eps: alpha_B must be genuinely small (Delta -> 0). */
            assert(dec.alpha_B < 1e-1 &&
                   "eps-small: alpha_B must vanish as eps -> 0");
        }
        rac_hamsim_clear(&dec);
        trials++;
    }
    assert(monotone &&
           "eps-small: alpha_B must DECREASE as eps decreases (scaling in eps)");
    sprintf(summary,
            "eps->0 oracle (%d eps values on §A3 triangle): alpha_B decreases "
            "monotonically with eps, %s (Delta -> 0)",
            trials, tail);
}

/* ---- (4) GATE-COMPLEXITY SHAPE (EXTERNAL Low-Wiebe formula, documented) ---- */

static void test_gate_complexity(char *summary)
{
    /* The DOCUMENTED Low-Wiebe leading scaling ~m(T_block+m) eps^{1/6} t
     * (main.tex:1988). We do NOT certify Low-Wiebe; we pin the SHAPE: positive,
     * grows in m, grows in T_block, grows in t, and SHRINKS as eps shrinks (the
     * headline: it scales in the commutator error eps^{1/6}, not in ||H||). */
    int m = 10, Tblock = 5;
    double eps = 1e-3, t = 4.0;
    double base = rac_hamsim_gate_complexity(m, Tblock, eps, t);
    assert(base > 0.0 && "gate: complexity must be positive");

    assert(rac_hamsim_gate_complexity(2 * m, Tblock, eps, t) > base &&
           "gate: must grow in m");
    assert(rac_hamsim_gate_complexity(m, 2 * Tblock, eps, t) > base &&
           "gate: must grow in T_block");
    assert(rac_hamsim_gate_complexity(m, Tblock, eps, 2.0 * t) > base &&
           "gate: must grow in t");
    /* the headline feature: smaller eps -> smaller gate count (scales in
     * eps^{1/6}, NOT in ||H||). */
    assert(rac_hamsim_gate_complexity(m, Tblock, eps / 100.0, t) < base &&
           "gate: must SHRINK as eps shrinks (scaling in commutator error)");
    /* eps^{1/6} scaling: dividing eps by 64 = 2^6 should roughly halve the
     * eps^{1/6} factor (the rest of the formula is eps-independent). */
    double g64 = rac_hamsim_gate_complexity(m, Tblock, eps / 64.0, t);
    double ratio = g64 / base;
    assert(ratio > 0.45 && ratio < 0.55 &&
           "gate: eps/64 must ~halve the eps^{1/6} factor");

    const char *formula = rac_hamsim_gate_complexity_formula();
    assert(formula != NULL && formula[0] != '\0' &&
           "gate: the documented formula string must be non-empty");
    sprintf(summary,
            "gate-complexity SHAPE (EXTERNAL Low-Wiebe, documented): grows in "
            "m/T_block/t, eps/64 halves the eps^1/6 factor (ratio %.3f); "
            "formula = \"%s\"",
            ratio, formula);
}

/* ---- (5) MUTATION TRIPWIRE: the 216 spec constant ------------------------- */
/* SEARCHES a self-seeded n=3, eps=1e-2 sweep (where alpha_B/(m eps^{1/6}) peaks)
 * for a witness whose realized alpha_B exceeds the MUTANT bound 2.0 m eps^{1/6}, so
 * a 216 -> 2.0 mutation of the impl's spec constant makes its internal assert fire.
 * The CORRECT 216 bound holds on EVERY instance (~55x margin). The mutant is 2.0
 * (NOT 100) because the algorithm's realized output tops out near 3.9: a 216 -> 100
 * mutation is unwitnessable, so the EXERCISABLE load-bearing claim is the constant
 * the output actually approaches. Self-seeded so the search is independent of the
 * rand() consumption order of the earlier tests. */
#define RAC_HAMSIM_MUTANT_C 2.0
static void test_mutation_tripwire(char *summary)
{
    srand(12345u);                /* dedicated tripwire seed (search reproducible) */
    double worst_ratio = 0.0;
    int mutant_would_break = 0, witness_trial = -1;
    double eps = 1e-2;            /* the eps where the ratio peaks (~3.9 ceiling) */
    for (int t = 0; t < 400; t++) {
        int n = 3;
        int E[16][2];
        int m = make_edges(n, E, 16);
        rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, m, terms};
        build_random_H(&H, n, E, m, eps);
        rac_hamsim_t dec = {0};
        rac_hamsim_decompose_d(&dec, &H, eps);
        double bound_correct = 216.0 * m * pow(eps, 1.0 / 6.0);
        double bound_mutant = RAC_HAMSIM_MUTANT_C * m * pow(eps, 1.0 / 6.0);
        assert(dec.alpha_B <= bound_correct + 1e-9 &&
               "tripwire: alpha_B <= 216 m eps^{1/6} (correct) VIOLATED");
        double ratio = dec.alpha_B / (m * pow(eps, 1.0 / 6.0));
        if (ratio > worst_ratio) worst_ratio = ratio;
        if (dec.alpha_B > bound_mutant && witness_trial < 0) {
            mutant_would_break = 1;
            witness_trial = t;
        }
        rac_hamsim_clear(&dec);
        free(terms);
    }
    assert(mutant_would_break &&
           "tripwire: SOME instance must exceed the mutant 2.0 m eps^{1/6} bound");
    sprintf(summary,
            "mutation tripwire: max alpha_B/(m eps^1/6) = %.2f (witness at trial "
            "%d crosses the mutant 2.0); paper 216 is loose by ~%.0fx; the "
            "216->2.0 mutant WOULD break (216->100 is unwitnessable)",
            worst_ratio, witness_trial, 216.0 / worst_ratio);
}

int main(void)
{
    srand(20260615u);
    char s1[512], s2[512], s3[512], s4[512], s5[512];
    test_norm_bounds(s1);
    test_decomposition(s2);
    test_eps_small(s3);
    test_gate_complexity(s4);
    test_mutation_tripwire(s5);
    printf("test_hamsim: all assertions passed\n");
    printf("  %s\n  %s\n  %s\n  %s\n  %s\n", s1, s2, s3, s4, s5);
    return 0;
}
