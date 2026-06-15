/* test_gibbs.c — cross-checks for thm:gibbs-reduction (main.tex:1935) +
 * prop:continuity (main.tex:1925, Capel, EXTERNAL). Written BEFORE the impl (TDD,
 * CLAUDE.md Rule 7); every assertion checks a VALUE or a paper (in)equality, never
 * "no crash" (Rule 5).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1909-1949):
 *   rho_beta(H) = e^{-beta H}/Tr[e^{-beta H}]; the (H,beta,delta)-Gibbs task is to
 *   output rho with || rho - rho_beta(H) ||_1 <= delta. prop:continuity:
 *     || rho_beta(H) - rho_beta(Hhat) ||_1 <= e^{2 beta || H - Hhat || } - 1.
 *   thm:gibbs-reduction: if 216 m eps^{1/6} <= ln(1+delta/2)/2beta, (H,beta,delta)-
 *   Gibbs sampling reduces to (Hhat,beta,delta/2)-Gibbs sampling for the commuting
 *   2-local Hhat (delta/2 inner + delta/2 Capel = delta).
 *
 * THE CROSS-CHECKS (Rule 6, written before the code):
 *  (1) CAPEL CONTINUITY (prop:continuity, the EXTERNAL bound, VERIFIED not proved):
 *      on the §A3 triangle (n=3), random small-n (n=2..4), and beta in {0.1,1,5},
 *      || rho_beta(H) - rho_beta(Hhat) ||_1 <= e^{2 beta ||H-Hhat||} - 1, measured
 *      with an INDEPENDENT Gibbs builder + trace norm (the test's own oracle).
 *  (2) BUDGET ACCOUNTING (delta/2 + delta/2 = delta): under eq:paramrters, the Capel
 *      half is <= delta/2 and the composed total_err is <= delta.
 *  (3) eps=0 ORACLE: H already commuting -> Hhat == H -> rho_beta(H) == rho_beta(Hhat)
 *      (trace-norm 0), Capel RHS 0, param_ok for all beta,delta.
 *  (4) DENSITY-MATRIX SANITY: rho_beta is Hermitian, trace 1, PSD (eigenvalues > 0).
 *  (5) DOUBLE vs ARB@prec=53 on the SCALAR budget: the certified Capel-RHS-at-the-
 *      worst-case-rounding-error ball lies <= delta/2 and contains the double value.
 *
 * MUTATION (proven to bite in the report): (a) drop the factor 2 in the Capel
 * exponent (e^{beta||.||}-1 instead of e^{2 beta||.||}-1), or (b) use ||.||_2
 * (Frobenius) instead of ||.||_1 (trace) for the Gibbs distance -> the continuity
 * check (1) breaks on a witness -> RED. Both are realized as MUTANT_* guards in the
 * IMPL; this test's INDEPENDENT oracle uses the CORRECT factor-2 / trace-norm, so
 * the impl-vs-oracle disagreement is what goes RED.
 */
#define LAPACK_COMPLEX_C99
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <lapacke.h>

#include <flint/acb.h>
#include <flint/arb.h>

#include "rac/rac_aclh.h"
#include "rac/rac_gibbs.h"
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

/* ---- the test's OWN INDEPENDENT Gibbs builder + trace norm (the oracle) ----
 * Built directly from zheev with the CORRECT factor-2 in Capel and the CORRECT
 * trace norm (sum |eig|), so it disagrees with a mutated impl. */

static void indep_gibbs(double _Complex *rho, const rac_hamiltonian_t *H,
                        double beta)
{
    int n = H->n, dim = 1 << n;
    double _Complex *A = calloc((size_t)dim * dim, sizeof(double _Complex));
    for (int e = 0; e < H->m; e++)
        add_lift(A, n, H->terms[e].h, H->terms[e].s, H->terms[e].r);
    double *w = malloc((size_t)dim * sizeof(double));
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'U', dim, A, dim, w);
    assert(info == 0 && "indep_gibbs: zheev failed");
    double lmin = w[0];                       /* ascending => w[0] = lambda_min */
    double Z = 0.0;
    double *p = malloc((size_t)dim * sizeof(double));
    for (int k = 0; k < dim; k++) { p[k] = exp(-beta * (w[k] - lmin)); Z += p[k]; }
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < dim; k++)
                acc += A[i * dim + k] * (p[k] / Z) * conj(A[j * dim + k]);
            rho[i * dim + j] = acc;
        }
    free(A); free(w); free(p);
}

/* INDEPENDENT trace norm of a Hermitian A (sum |eig|), via zheev('N'). */
static double indep_trace_norm(const double _Complex *A, int dim)
{
    double _Complex *cp = malloc((size_t)dim * dim * sizeof(double _Complex));
    for (int k = 0; k < dim * dim; k++) cp[k] = A[k];
    double *w = malloc((size_t)dim * sizeof(double));
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', dim, cp, dim, w);
    assert(info == 0 && "indep_trace_norm: zheev failed");
    double s = 0.0;
    for (int k = 0; k < dim; k++) s += fabs(w[k]);
    free(cp); free(w);
    return s;
}

/* INDEPENDENT || rho_beta(H) - rho_beta(Hhat) ||_1 (the trace-norm Gibbs distance,
 * the test's own oracle for the Capel LHS). */
static double indep_gibbs_dist(const rac_hamiltonian_t *H,
                               const rac_hamiltonian_t *Hhat, double beta)
{
    int dim = 1 << H->n;
    double _Complex *rA = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *rB = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *df = malloc((size_t)dim * dim * sizeof(double _Complex));
    indep_gibbs(rA, H, beta);
    indep_gibbs(rB, Hhat, beta);
    for (int k = 0; k < dim * dim; k++) df[k] = rA[k] - rB[k];
    double d = indep_trace_norm(df, dim);
    free(rA); free(rB); free(df);
    return d;
}

/* INDEPENDENT || H - Hhat || (assembled full op-norm; the Capel RHS exponent). */
static double indep_op_diff(const rac_hamiltonian_t *H,
                            const rac_hamiltonian_t *Hhat, double beta)
{
    (void)beta;
    int dim = 1 << H->n;
    double _Complex *full = calloc((size_t)dim * dim, sizeof(double _Complex));
    for (int e = 0; e < H->m; e++)
        add_lift(full, H->n, H->terms[e].h, H->terms[e].s, H->terms[e].r);
    for (int e = 0; e < Hhat->m; e++) {
        double _Complex neg[16];
        for (int k = 0; k < 16; k++) neg[k] = -Hhat->terms[e].h[k];
        add_lift(full, H->n, neg, Hhat->terms[e].s, Hhat->terms[e].r);
    }
    double nrm = rac_opnxn_opnorm_herm_d(full, dim);
    free(full);
    return nrm;
}

/* ---- random eps-almost-commuting H (same recipe as test_aclh.c) ------------ */

static int make_edges(int n, int (*E)[2], int max_edges)
{
    int m = 0;
    for (int s = 0; s < n && m < max_edges; s++)
        for (int r = s + 1; r < n && m < max_edges; r++)
            if ((rand() & 3) != 0) { E[m][0] = s; E[m][1] = r; m++; }
    if (m == 0) { E[0][0] = 0; E[0][1] = 1; m = 1; }
    return m;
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
    double _Complex h0[16][16], P[16][16];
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

/* §A3 triangle (main.tex:748; same as test_aclh.c). */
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

/* a SHALLOW copy of an H with each term perturbed by `scale`*random Hermitian, for
 * a controlled (H, Hhat) Capel witness with a known nonzero || H - Hhat ||. */
static void perturb_copy(rac_hamiltonian_t *Hhat, rac_term_t *out,
                         const rac_hamiltonian_t *H, double scale)
{
    Hhat->n = H->n; Hhat->m = H->m; Hhat->terms = out;
    for (int e = 0; e < H->m; e++) {
        out[e].s = H->terms[e].s; out[e].r = H->terms[e].r;
        double _Complex Pe[16];
        for (int i = 0; i < 4; i++) {
            Pe[i * 4 + i] = frand();
            for (int j = i + 1; j < 4; j++) {
                double _Complex z = frand() + frand() * I;
                Pe[i * 4 + j] = z; Pe[j * 4 + i] = conj(z);
            }
        }
        for (int k = 0; k < 16; k++) out[e].h[k] = H->terms[e].h[k] + scale * Pe[k];
    }
}

/* ---- (0) GIBBS-STATE SANITY: rho_beta is a valid density matrix ------------ */

static void test_density_sanity(char *summary)
{
    double worst_tr = 0.0, worst_herm = 0.0, min_eig = 1e9;
    int trials = 0;
    const double betas[3] = {0.1, 1.0, 5.0};
    for (int bi = 0; bi < 3; bi++) {
        double beta = betas[bi];
        for (int t = 0; t < 20; t++) {
            int n = 2 + (rand() % 3);
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            build_random_H(&H, n, E, m, 1e-3);

            int dim = 1 << n;
            double _Complex *full = calloc((size_t)dim * dim, sizeof(double _Complex));
            rac_aclh_assemble_full_d(full, &H);
            double _Complex *rho = malloc((size_t)dim * dim * sizeof(double _Complex));
            rac_gibbs_state_d(rho, full, dim, beta);

            /* trace 1. */
            double _Complex tr = 0;
            for (int k = 0; k < dim; k++) tr += rho[k * dim + k];
            double dtr = cabs(tr - 1.0);
            if (dtr > worst_tr) worst_tr = dtr;
            assert(dtr < 1e-10 && "density: Tr[rho] must be 1");
            /* Hermitian. */
            double dh = 0.0;
            for (int i = 0; i < dim; i++)
                for (int j = 0; j < dim; j++) {
                    double e = cabs(rho[i * dim + j] - conj(rho[j * dim + i]));
                    if (e > dh) dh = e;
                }
            if (dh > worst_herm) worst_herm = dh;
            assert(dh < 1e-12 && "density: rho must be Hermitian");
            /* PSD: smallest eigenvalue >= 0. */
            double lo = -indep_trace_norm(rho, dim);  /* placeholder, recompute below */
            (void)lo;
            double _Complex *cp = malloc((size_t)dim * dim * sizeof(double _Complex));
            for (int k = 0; k < dim * dim; k++) cp[k] = rho[k];
            double *w = malloc((size_t)dim * sizeof(double));
            int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', dim, cp, dim, w);
            assert(info == 0);
            if (w[0] < min_eig) min_eig = w[0];
            assert(w[0] > -1e-12 && "density: rho must be PSD");
            free(cp); free(w); free(full); free(rho); free(terms);
            trials++;
        }
    }
    sprintf(summary,
            "density-matrix sanity (%d states, beta in {0.1,1,5}): max |Tr-1| %.1e, "
            "max non-Hermiticity %.1e, min eigenvalue %.2e (>= 0, PSD)",
            trials, worst_tr, worst_herm, min_eig);
}

/* ---- (1) CAPEL CONTINUITY on triangle + random + beta in {0.1,1,5} --------- */

static void test_capel(char *summary)
{
    double worst_ratio = 0.0;     /* dist / (e^{2 beta ||H-Hhat||} - 1) */
    int trials = 0;
    const double betas[3] = {0.1, 1.0, 5.0};

    /* §A3 triangle: H vs its rounded Hhat (a genuine small perturbation). */
    for (int bi = 0; bi < 3; bi++) {
        double beta = betas[bi];
        rac_term_t terms[3];
        rac_hamiltonian_t H;
        build_triangle(&H, terms);
        double eps = 1e-4;
        rac_rounded_t Hp = {0};
        rac_round_hamiltonian_d(&Hp, &H, eps);
        double dist = indep_gibbs_dist(&H, &Hp.Hhat, beta);
        double od = indep_op_diff(&H, &Hp.Hhat, beta);
        double rhs = expm1(2.0 * beta * od);
        assert(dist <= rhs + 1e-9 &&
               "triangle: Capel || rho(H)-rho(Hhat) ||_1 <= e^{2b||.||}-1 VIOLATED");
        /* library check returns margin rhs - dist >= 0 and asserts internally. */
        double margin = rac_gibbs_continuity_check_d(&H, &Hp.Hhat, beta);
        assert(margin >= -1e-9 && "triangle: library Capel margin must be >= 0");
        assert(fabs(margin - (rhs - dist)) < 1e-7 &&
               "triangle: library margin must match independent (rhs - dist)");
        double ratio = (rhs > 1e-12) ? dist / rhs : 0.0;
        if (ratio > worst_ratio) worst_ratio = ratio;
        rac_rounded_clear(&Hp);
        trials++;
    }

    /* random small-n: controlled (H, Hhat) pairs with a known perturbation, so
     * || H - Hhat || is comfortably nonzero (a non-vacuous Capel test). */
    for (int bi = 0; bi < 3; bi++) {
        double beta = betas[bi];
        for (int t = 0; t < 30; t++) {
            int n = 2 + (rand() % 3);
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *tH = malloc((size_t)m * sizeof(rac_term_t));
            rac_term_t *tK = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, tH};
            build_random_H(&H, n, E, m, 1e-3);
            rac_hamiltonian_t Hhat;
            perturb_copy(&Hhat, tK, &H, 0.05 + 0.1 * ((double)rand() / RAND_MAX));

            double dist = indep_gibbs_dist(&H, &Hhat, beta);
            double od = indep_op_diff(&H, &Hhat, beta);
            double rhs = expm1(2.0 * beta * od);
            assert(dist <= rhs + 1e-9 &&
                   "random: Capel trace-norm bound VIOLATED");
            double margin = rac_gibbs_continuity_check_d(&H, &Hhat, beta);
            assert(margin >= -1e-9 && "random: library Capel margin >= 0");
            assert(fabs(margin - (rhs - dist)) < 1e-6 &&
                   "random: library margin must match independent (rhs - dist)");
            double ratio = (rhs > 1e-12) ? dist / rhs : 0.0;
            if (ratio > worst_ratio) worst_ratio = ratio;
            free(tH); free(tK);
            trials++;
        }
    }
    sprintf(summary,
            "Capel continuity (%d witnesses, triangle + random n=2..4, beta in "
            "{0.1,1,5}): max ratio ||rho(H)-rho(Hhat)||_1/(e^{2b||.||}-1) = %.4f (<=1)",
            trials, worst_ratio);
}

/* ---- (2) BUDGET ACCOUNTING delta/2 + delta/2 = delta ----------------------- */

static void test_budget(char *summary)
{
    int param_ok_cnt = 0, trials = 0;
    double worst_total_ratio = 0.0;   /* total_err / delta (<= 1 when param_ok) */
    const double betas[3] = {0.1, 1.0, 5.0};
    for (int bi = 0; bi < 3; bi++) {
        double beta = betas[bi];
        for (int t = 0; t < 20; t++) {
            int n = 2 + (rand() % 3);
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            /* pick delta moderate, then choose eps SO SMALL that eq:paramrters holds:
             *   eps <= (ln(1+delta/2)/(432 m beta))^6  (the parameter window). */
            double delta = 0.2 + 0.6 * ((double)rand() / RAND_MAX);
            double rhs = log(1.0 + delta / 2.0) / (2.0 * beta);
            double eps_max = pow(rhs / (216.0 * m), 6.0);
            double eps = eps_max * 0.5;          /* comfortably inside the window */
            if (eps <= 0.0 || eps > 1.0) { free(terms); continue; }
            build_random_H(&H, n, E, m, eps);

            rac_gibbs_t g = {0};
            int ok = rac_gibbs_reduction_d(&g, &H, eps, beta, delta);
            assert(ok == g.param_ok);
            assert(g.param_ok == 1 &&
                   "budget: eps chosen inside eq:paramrters must give param_ok");
            /* the certified accounting: Capel half <= delta/2, total <= delta. */
            assert(g.capel_rhs <= delta / 2.0 + 1e-9 &&
                   "budget: Capel RHS must be <= delta/2 under eq:paramrters");
            assert(g.total_err <= delta + 1e-9 &&
                   "budget: total_err = delta/2 + Capel must be <= delta");
            /* and the MEASURED Gibbs distance is itself <= delta/2 (Capel LHS). */
            assert(g.gibbs_dist <= delta / 2.0 + 1e-9 &&
                   "budget: measured ||rho(H)-rho(Hhat)||_1 <= delta/2");
            assert(g.round_bound > 0.0 && g.rounding_err <= g.round_bound + 1e-9 &&
                   "budget: ||H-Hhat|| <= 216 m eps^{1/6}");
            double ratio = g.total_err / delta;
            if (ratio > worst_total_ratio) worst_total_ratio = ratio;
            param_ok_cnt++;
            free(terms);
            trials++;
        }
    }
    sprintf(summary,
            "budget accounting (%d param_ok instances of %d): delta/2 + Capel <= "
            "delta, max total_err/delta = %.4f (<=1); Capel half <= delta/2",
            param_ok_cnt, trials, worst_total_ratio);
}

/* ---- (3) eps=0 ORACLE: Hhat == H => trace-norm 0, param_ok always ---------- */

static void test_eps0(char *summary)
{
    double max_dist = 0.0;
    int trials = 0;
    const double betas[3] = {0.1, 1.0, 5.0};
    for (int bi = 0; bi < 3; bi++) {
        double beta = betas[bi];
        for (int t = 0; t < 20; t++) {
            int n = 2 + (rand() % 3);
            int E[16][2];
            int m = make_edges(n, E, 16);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            build_random_H(&H, n, E, m, 0.0);
            assert(max_pair_comm(&H) <= 1e-12 &&
                   "eps0: base must be exactly commuting");

            double delta = 0.3;
            rac_gibbs_t g = {0};
            int ok = rac_gibbs_reduction_d(&g, &H, 0.0, beta, delta);
            assert(ok == 1 && g.param_ok == 1 &&
                   "eps0: identity round => param_ok for all beta,delta");
            assert(g.rounding_err == 0.0 &&
                   "eps0: || H - Hhat || must be EXACTLY 0 (Hhat == H)");
            assert(g.round_bound == 0.0 &&
                   "eps0: 216 m * 0^{1/6} bound must be 0");
            assert(g.capel_rhs == 0.0 &&
                   "eps0: Capel RHS e^0 - 1 must be 0");
            assert(g.gibbs_dist <= 1e-12 &&
                   "eps0: rho_beta(H) == rho_beta(Hhat) => trace-norm 0");
            if (g.gibbs_dist > max_dist) max_dist = g.gibbs_dist;
            assert(g.total_err <= delta / 2.0 + 1e-12 &&
                   "eps0: total_err = delta/2 + 0 = delta/2 <= delta");
            free(terms);
            trials++;
        }
    }
    sprintf(summary,
            "eps=0 oracle (%d instances, beta in {0.1,1,5}): Hhat == H => "
            "||rho(H)-rho(Hhat)||_1 max %.1e (~0), Capel RHS 0, param_ok always",
            trials, max_dist);
}

/* ---- (4) DOUBLE vs ARB@prec=53 on the scalar budget ------------------------ */

static void test_double_vs_arb(char *summary)
{
    const slong prec = 53;
    double beta = 1.0, delta = 0.4;
    int m = 3;
    double rhs = log(1.0 + delta / 2.0) / (2.0 * beta);
    double eps = pow(rhs / (216.0 * m), 6.0) * 0.5;   /* inside eq:paramrters */

    /* double-path Capel-RHS-at-worst-case: e^{2 beta * 216 m eps^{1/6}} - 1. */
    double round_bound = 216.0 * m * pow(eps, 1.0 / 6.0);
    double capel_d = expm1(2.0 * beta * round_bound);

    arb_t capel_a, half_a;
    arb_init(capel_a); arb_init(half_a);
    rac_gibbs_budget_arb(capel_a, half_a, m, eps, beta, delta, prec);

    /* certified Capel-RHS <= delta/2 (the arb impl asserts this internally too). */
    assert(arb_le(capel_a, half_a) &&
           "arb: certified Capel RHS <= delta/2");
    /* the certified ball, widened by slack, contains the double value. */
    arb_t wide, slack; arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set_d(slack, 1e-9);
    arb_set(wide, capel_a); arb_add_error(wide, slack);
    arf_set_d(y, capel_d);
    assert(arb_contains_arf(wide, y) &&
           "arb: double-path Capel RHS escapes the certified ball");
    double rad = mag_get_d(arb_radref(capel_a));
    double half_mid = arf_get_d(arb_midref(half_a), ARF_RND_NEAR);
    arb_clear(wide); arb_clear(slack); arf_clear(y);
    arb_clear(capel_a); arb_clear(half_a);
    sprintf(summary,
            "double-vs-arb@prec=53: Capel RHS_d=%.3e, certified ball contains it "
            "(radius %.2e) and lies <= delta/2=%.3f",
            capel_d, rad, half_mid);
}

int main(void)
{
    srand(20260615u);
    char s0[512], s1[512], s2[512], s3[512], s4[512];
    test_density_sanity(s0);
    test_capel(s1);
    test_budget(s2);
    test_eps0(s3);
    test_double_vs_arb(s4);
    printf("test_gibbs: all assertions passed\n");
    printf("  %s\n  %s\n  %s\n  %s\n  %s\n", s0, s1, s2, s3, s4);
    return 0;
}
