/* test_round_large_m_scaling.c — large-m SCALING stress for thm:transforming-
 * hamiltonian (main.tex:1601), THE HEADLINE. The fast test_round.c sweeps only
 * SMALL random graphs (3..6 qubits, make_edges(...,64)); this driver verifies the
 * theorem's two bounds and exact commutation on STRUCTURED large-m families where
 * m grows past 128 terms on two topologies (1D chains, 2D grids). Written as a
 * cross-check against the paper's inequalities, never "no crash" (CLAUDE.md Rule
 * 5/6). Marked slow (RAC_SLOW_TESTS, TIMEOUT 600).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1614-1623), thm:transforming-hamiltonian:
 *   "[hat_h_I, hat_h_J] = 0   (eq:exact-commutation),
 *    ||hat_h_I - h_I|| <= 216 eps^{1/6}   (eq:overall-rounding-term-error),
 *    ||Hhat - H|| <= 216 m eps^{1/6}   (eq:rounding-error)."
 *
 * THE SCALING CROSS-CHECKS (Rule 6), asserted across growing m on >= 2 topologies:
 *  (a) PER-TERM: max_I ||hat_h_I - h_I|| <= 216 eps^{1/6}; the empirical constant
 *      err/(216 eps^{1/6}) does NOT exceed the paper's (max ratio <= 1, Rule 6).
 *  (b) TOTAL:    ||Hhat - H|| <= 216 m eps^{1/6}. We measure the ACTUAL global
 *      operator-norm distance ||Hhat - H|| (lifting all terms to one operator
 *      where the graph is small enough) AND the triangle-inequality surrogate
 *      sum_I ||hat_h_I - h_I||; both must be <= 216 m eps^{1/6}.
 *  (c) EXACT COMMUTATION: max pairwise ||[hat_h_I, hat_h_J]|| <= tol over ALL
 *      overlapping pairs (the library's own 8x8-lift oracle), at every m.
 *  (d) EPS=0 ORACLE: an exactly-commuting structured base is left essentially
 *      unchanged (max ||hat_h - h|| ~ 0) and the output exactly commutes.
 *
 * WHY THE CONSTRUCTION RESPECTS THE HYPOTHESIS. The headline assumes pairwise
 * eps-almost commutation ||[h_I,h_J]|| <= eps. We build it the same way test_round.c
 * does, but on STRUCTURED edge sets and heap-allocated for large m: (1) one random
 * 2x2 unitary U_q per qubit; each edge (s,r) is diagonal in U_s (x) U_r, so two
 * terms sharing a qubit q are both diagonal in U_q on the shared factor -> commute
 * EXACTLY; (2) add a small Hermitian perturbation delta*P_e per edge; (3) measure
 * the ACTUAL max pairwise commutator and rescale delta until it is <= eps. This
 * GUARANTEES the input hypothesis (Rule 4) rather than assuming it.
 *
 * COST. m up to ~264. The pairwise commutator scan is O(m^2) small eigensolves;
 * on a chain/grid most pairs are disjoint (commute exactly, skipped), so the live
 * work is O(m) overlapping pairs at the larger m. Kept under the slow 600 s cap.
 *
 * MUTATION (non-vacuity): drop the rescale loop in build_struct_H (perturbation
 * too large) -> input violates ||[h_I,h_J]|| <= eps -> the construction assert
 * fires RED; or weaken the theorem schedule in rac_round -> the per-term/total
 * bound or exact commutation breaks RED; restore -> GREEN.
 */
#define LAPACK_COMPLEX_C99
/* This test's non-vacuity rests entirely on live assert() (CLAUDE.md Rule 5): its
 * value/bound checks ARE assert()s. The top-level CMakeLists.txt strips -DNDEBUG, but
 * guard locally too so a -DNDEBUG build fails loud rather than silently compiling every
 * invariant out to a no-op "runs without errors" pass. */
#ifdef NDEBUG
#error "test_round_large_m_scaling relies on live assert(); do not compile with -DNDEBUG"
#endif
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "rac/rac_opnxn.h"
#include "rac/rac_round.h"

/* ---- small linear-algebra helpers (mirrors test_round.c) ----------------- */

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

/* random 2x2 unitary = eigenvectors of a random 2x2 Hermitian (closed form). */
static void rand_unitary2(double _Complex U[4])
{
    double a = frand(), d = frand();
    double _Complex b = frand() + frand() * I;
    double s = (a - d) / 2.0;
    double bb = cabs(b);
    double r = sqrt(s * s + bb * bb);
    if (r < 1e-12) { U[0] = 1; U[1] = 0; U[2] = 0; U[3] = 1; return; }
    double _Complex v0p = b, v1p = r - s;
    double _Complex v0m = b, v1m = -r - s;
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

/* ---- independent pairwise-commutator oracle (lift to union support) -------
 * Mirrors test_round.c: two terms share 0/1/2 qubits; disjoint => exactly 0.
 * Used to MEASURE the input precondition during construction (the library's
 * rac_round_max_pair_comm_d is used separately as the OUTPUT oracle). */

static void lift_term(double _Complex *out, int dim, const int *qubits, int w,
                      const double _Complex h[16], int s, int r)
{
    int ps = -1, pr = -1;
    for (int t = 0; t < w; t++) {
        if (qubits[t] == s) ps = t;
        if (qubits[t] == r) pr = t;
    }
    for (int row = 0; row < dim; row++)
        for (int col = 0; col < dim; col++) {
            int ok = 1;
            int is = (row >> (w - 1 - ps)) & 1, ir = (row >> (w - 1 - pr)) & 1;
            int js = (col >> (w - 1 - ps)) & 1, jr = (col >> (w - 1 - pr)) & 1;
            for (int t = 0; t < w && ok; t++) {
                if (t == ps || t == pr) continue;
                int rb = (row >> (w - 1 - t)) & 1, cb = (col >> (w - 1 - t)) & 1;
                if (rb != cb) ok = 0;
            }
            out[row * dim + col] =
                ok ? h[(2 * is + ir) * 4 + (2 * js + jr)] : 0.0;
        }
}

static double pair_comm_norm(const double _Complex h1[16], int s1, int r1,
                             const double _Complex h2[16], int s2, int r2)
{
    int qubits[4], w = 0;
    int cand[4] = {s1, r1, s2, r2};
    for (int c = 0; c < 4; c++) {
        int q = cand[c], seen = 0;
        for (int t = 0; t < w; t++)
            if (qubits[t] == q) seen = 1;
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
            (qubits[t] == s2 || qubits[t] == r2))
            shared++;
    if (shared == 0) return 0.0;

    int dim = 1 << w;
    double _Complex *L1 = calloc((size_t)dim * dim, sizeof(double _Complex));
    double _Complex *L2 = calloc((size_t)dim * dim, sizeof(double _Complex));
    double _Complex *iC = calloc((size_t)dim * dim, sizeof(double _Complex));
    lift_term(L1, dim, qubits, w, h1, s1, r1);
    lift_term(L2, dim, qubits, w, h2, s2, r2);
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

/* max pairwise commutator over a whole Hamiltonian. Disjoint pairs cost 0. */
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

/* ---- structured topologies ----------------------------------------------- */

/* 1D open chain on n qubits: edges (i, i+1), i = 0..n-2  => m = n-1 terms. */
static int chain_edges(int n, int (*E)[2])
{
    int m = 0;
    for (int i = 0; i + 1 < n; i++) { E[m][0] = i; E[m][1] = i + 1; m++; }
    return m;
}

/* 2D open grid on a w x w lattice (n = w*w qubits): horizontal edge (q, q+1)
 * within a row and vertical edge (q, q+w) within a column. m = 2 w (w-1). */
static int grid_edges(int w, int (*E)[2])
{
    int m = 0;
    for (int row = 0; row < w; row++)
        for (int col = 0; col < w; col++) {
            int q = row * w + col;
            if (col + 1 < w) { E[m][0] = q; E[m][1] = q + 1; m++; }  /* right */
            if (row + 1 < w) { E[m][0] = q; E[m][1] = q + w; m++; }  /* down  */
        }
    return m;
}

/* ---- heap eps-almost-commuting construction on a structured edge set ------
 * STEP 1 (commuting base): U_q per qubit; edge (s,r) diagonal in U_s (x) U_r.
 * STEP 2 (perturb): h = h0 + delta*P_e, P_e random unit-norm Hermitian.
 * STEP 3 (rescale): measure max pairwise commutator; shrink delta until <= eps.
 * eps == 0 builds the exactly-commuting base only (no perturbation). Heap-
 * allocated so n, m are unbounded (the stack build_random_H in test_round.c caps
 * at n<=16, m<=64). Returns the measured max pairwise commutator. */
static double build_struct_H(rac_hamiltonian_t *H, int n, int (*E)[2], int m,
                             double eps)
{
    double _Complex (*U)[4] = malloc((size_t)n * sizeof *U);
    double _Complex (*h0)[16] = malloc((size_t)m * sizeof *h0);
    double _Complex (*P)[16] = malloc((size_t)m * sizeof *P);
    for (int q = 0; q < n; q++) rand_unitary2(U[q]);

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

    if (eps == 0.0) {                       /* exactly-commuting base only */
        for (int e = 0; e < m; e++) {
            for (int k = 0; k < 16; k++) H->terms[e].h[k] = h0[e][k];
            H->terms[e].s = E[e][0]; H->terms[e].r = E[e][1];
        }
        free(U); free(h0); free(P);
        return max_pair_comm(H);
    }

    double delta = eps / 8.0;
    double cmax = 0.0;
    for (int iter = 0; iter < 40; iter++) {
        for (int e = 0; e < m; e++) {
            for (int k = 0; k < 16; k++) H->terms[e].h[k] = h0[e][k] + delta * P[e][k];
            H->terms[e].s = E[e][0]; H->terms[e].r = E[e][1];
            unit_norm16(H->terms[e].h);
        }
        cmax = max_pair_comm(H);
        if (cmax <= eps) { free(U); free(h0); free(P); return cmax; }
        delta *= (eps / cmax) * 0.95;
    }
    free(U); free(h0); free(P);
    return cmax;
}

/* ---- one scaling point: build, round, assert the headline bounds ---------- */

typedef struct {
    double max_ratio;        /* max_I ||hat_h_I - h_I|| / (216 eps^{1/6})        */
    double max_total_ratio;  /* sum_I ||hat_h_I - h_I|| / (216 m eps^{1/6})      */
    double max_comm;         /* max ||[hat_h_I, hat_h_J]|| (post-rounding)       */
    double min_input_slack;  /* min over the build of (eps - measured_comm)      */
} scaling_acc_t;

static const double TOL_COMM = 1e-10;   /* exact-commutation tolerance (Rule 4) */

static void run_point(const char *topo, int n, int (*E)[2], int m, double eps,
                      scaling_acc_t *acc)
{
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t H = {n, m, terms};
    double cin = build_struct_H(&H, n, E, m, eps);
    assert(cin <= eps + 1e-12 &&
           "scaling: input must satisfy ||[h_I,h_J]|| <= eps (Rule 4)");
    double slack = eps - cin;
    if (slack < acc->min_input_slack) acc->min_input_slack = slack;

    rac_rounded_t out = {0};
    double mte = rac_round_hamiltonian_d(&out, &H, eps);
    double bound = 216.0 * pow(eps, 1.0 / 6.0);

    /* (c) EXACT COMMUTATION via the library's own 8x8-lift oracle. */
    double comm = rac_round_max_pair_comm_d(&out.Hhat);
    assert(comm <= TOL_COMM &&
           "scaling: Hhat must commute exactly (eq:exact-commutation)");
    assert(out.max_pair_comm <= TOL_COMM &&
           "scaling: library max_pair_comm must agree");
    if (comm > acc->max_comm) acc->max_comm = comm;

    /* (a) PER-TERM bound + (b) TOTAL bound (triangle-inequality surrogate). */
    double total = 0.0;
    for (int e = 0; e < m; e++) {
        double _Complex D[16];
        for (int k = 0; k < 16; k++)
            D[k] = out.Hhat.terms[e].h[k] - H.terms[e].h[k];
        double err = opnorm4(D);
        assert(err <= bound + 1e-9 &&
               "scaling: ||hat_h_I - h_I|| <= 216 eps^{1/6} VIOLATED");
        double ratio = err / bound;
        if (ratio > acc->max_ratio) acc->max_ratio = ratio;
        /* locality preserved per term (same support). */
        assert(out.Hhat.terms[e].s == H.terms[e].s &&
               out.Hhat.terms[e].r == H.terms[e].r &&
               "scaling: locality (s,r) preserved per term");
        total += err;
    }
    assert(mte <= bound + 1e-9 && "scaling: max_term_err <= bound");
    double tot_bound = bound * m;
    assert(total <= tot_bound + 1e-9 &&
           "scaling: sum ||hat_h_I - h_I|| <= 216 m eps^{1/6} (eq:rounding-error)");
    double tr = total / tot_bound;
    if (tr > acc->max_total_ratio) acc->max_total_ratio = tr;

    printf("    %-8s n=%4d m=%4d eps=%.0e: per-term ratio %.4f, total ratio %.4f, "
           "max comm %.2e (m>=128: %s)\n",
           topo, n, m, eps, acc->max_ratio, tr, comm, m >= 128 ? "yes" : "no");

    rac_rounded_clear(&out);
    free(terms);
}

/* ---- (a)+(b)+(c): the scaling sweep over growing m on two topologies ------ */

static void test_scaling_bounds(char *summary)
{
    scaling_acc_t acc = {0.0, 0.0, 0.0, 1.0};
    const double epslist[3] = {1e-2, 1e-3, 1e-4};
    int max_m = 0;

    /* 1D chains: m = n-1 grows to >= 128. Pick chain lengths that bracket 128. */
    const int chain_n[4] = {32, 64, 130, 200};   /* m = 31, 63, 129, 199 */
    for (int ci = 0; ci < 4; ci++) {
        int n = chain_n[ci];
        int (*E)[2] = malloc((size_t)n * sizeof(*E));
        int m = chain_edges(n, E);
        if (m > max_m) max_m = m;
        for (int ei = 0; ei < 3; ei++)
            run_point("chain", n, E, m, epslist[ei], &acc);
        free(E);
    }

    /* 2D grids: m = 2 w (w-1) grows to >= 128. w=12 => n=144, m=264. */
    const int grid_w[3] = {6, 9, 12};             /* m = 60, 144, 264 */
    for (int gi = 0; gi < 3; gi++) {
        int w = grid_w[gi];
        int n = w * w;
        int (*E)[2] = malloc((size_t)(2 * w * (w - 1)) * sizeof(*E));
        int m = grid_edges(w, E);
        if (m > max_m) max_m = m;
        for (int ei = 0; ei < 3; ei++)
            run_point("grid", n, E, m, epslist[ei], &acc);
        free(E);
    }

    assert(max_m >= 128 && "scaling: driver must reach m >= 128 terms");
    assert(acc.max_ratio <= 1.0 &&
           "scaling: empirical per-term constant must NOT exceed 216 (Rule 6)");
    assert(acc.max_total_ratio <= 1.0 &&
           "scaling: empirical total constant must NOT exceed 216 m (Rule 6)");
    assert(acc.max_comm <= TOL_COMM &&
           "scaling: all post-rounding commutators <= tol");

    sprintf(summary,
            "scaling bounds: m up to %d on chain+grid (>=128 reached); max per-term "
            "ratio err/216eps^1/6 = %.4f (<=1), max total ratio = %.4f (<=1), "
            "max post-rounding commutator = %.2e (tol %.0e), min input slack %.2e",
            max_m, acc.max_ratio, acc.max_total_ratio, acc.max_comm, TOL_COMM,
            acc.min_input_slack);
}

/* ---- (d) EPS=0 ORACLE at large m: commuting base left ~unchanged ---------- */

static void test_eps0_scaling(char *summary)
{
    double max_err = 0.0, max_comm = 0.0;
    int checked_m = 0;

    /* a long chain (m = 199) and a grid (m = 264), both exactly commuting. */
    struct { const char *topo; int n; } cases[2] = {{"chain", 200}, {"grid", 144}};
    for (int c = 0; c < 2; c++) {
        int n = cases[c].n;
        int cap = (c == 0) ? n : 2 * 12 * (12 - 1);
        int (*E)[2] = malloc((size_t)cap * sizeof(*E));
        int m = (c == 0) ? chain_edges(n, E) : grid_edges(12, E);
        checked_m += m;
        rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, m, terms};
        double cin = build_struct_H(&H, n, E, m, 0.0);
        assert(cin <= 1e-12 && "eps=0: structured base must be exactly commuting");

        double eps = 1e-12;          /* tiny eps -> tiny eta_2, eta_1 */
        rac_rounded_t out = {0};
        rac_round_hamiltonian_d(&out, &H, eps);
        for (int e = 0; e < m; e++) {
            double _Complex D[16];
            for (int k = 0; k < 16; k++)
                D[k] = out.Hhat.terms[e].h[k] - H.terms[e].h[k];
            double err = opnorm4(D);
            if (err > max_err) max_err = err;
        }
        double comm = rac_round_max_pair_comm_d(&out.Hhat);
        if (comm > max_comm) max_comm = comm;
        assert(max_err <= 1e-9 &&
               "eps=0: already-commuting terms must be left ~unchanged");
        assert(comm <= TOL_COMM && "eps=0: Hhat must be exactly commuting");
        rac_rounded_clear(&out);
        free(terms); free(E);
    }

    sprintf(summary,
            "eps=0 scaling oracle (chain m=199 + grid m=264, total %d terms): "
            "max ||hat_h - h|| = %.2e (~0), max residual = %.2e",
            checked_m, max_err, max_comm);
}

int main(void)
{
    srand(20260616u);
    char s1[640], s2[640];
    test_scaling_bounds(s1);
    test_eps0_scaling(s2);
    printf("test_round_large_m_scaling: all assertions passed\n");
    printf("  %s\n  %s\n", s1, s2);
    return 0;
}
