/* test_round.c — cross-checks for thm:transforming-hamiltonian (main.tex:1601),
 * THE HEADLINE. Written BEFORE the impl (TDD, CLAUDE.md Rule 7). Every assertion
 * checks a VALUE or a paper (in)equality, never "no crash" (Rule 5).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1615-1623):
 *   "[hat_h_I, hat_h_J] = 0   (eq:exact-commutation),
 *    ||hat_h_I - h_I|| <= 216 eps^{1/6}   (eq:overall-rounding-term-error),
 *    ||Hhat - H|| <= 216 m eps^{1/6}   (eq:rounding-error)."
 *
 * THE THREE HEADLINE CROSS-CHECKS (Rule 6, written before the code):
 *  1. §A3 TRIANGLE END-TO-END (main.tex:826-830 -> 905-909, the crown oracle):
 *     PART (a) ALGORITHM: run rac_round on the exact triangle, assert Hhat
 *       commutes exactly (max_pair_comm <= 1e-10) and ||hat_h - h|| <= 216 eps^{1/6}
 *       (the WEAKER theorem guarantees — the mechanical Case-2b pivots give a valid
 *       but DIFFERENT rounding than the hand-chosen example, FINDINGS §A3).
 *     PART (b) PUBLISHED-PIVOT ORACLE: inject R_1=X, R_2=|0><0|, R_3=X and assert
 *       the EXACT published terms hat_h_12=X(x)|0><0|, hat_h_13=X(x)X,
 *       hat_h_23=|0><0|(x)X (main.tex:905-909) to ~1e-12 + exact commutation.
 *  2. EXACT COMMUTATION on RANDOM eps-almost-commuting H (the strongest oracle):
 *     max ||[hat_h_I, hat_h_J]|| <= 1e-10, each rounded term still 2-local qubit.
 *  3. THE BOUND: ||hat_h_I - h_I|| <= 216 eps^{1/6} per term AND ||Hhat - H|| <=
 *     216 m eps^{1/6}, empirical max ratio (err / 216 eps^{1/6}) <= 1.
 *  + EPS=0 ORACLE: exactly-commuting base -> Hhat ~ H (err ~0).
 *  + DOUBLE vs ARB@prec=53 on the per-term bound + a commutation residual.
 *
 * MUTATION (proven to bite in the report): eta_1 <- eta_2 (wrong schedule), skip
 * the second snapping round, or a NON-gapped Case-2b pivot -> the bound or exact
 * commutation breaks RED; restore -> GREEN.
 */
#define LAPACK_COMPLEX_C99
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_double_cheese.h"
#include "rac/rac_opnxn.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_round.h"
#include "rac_adversarial.h" /* deterministic Delta >< eta straddle pivot (rac-a6m.1) */

/* Julia-generated triangle fixtures (rac-4ak.2): independent recomputation of the
 * MECHANICAL rounding rac_round_hamiltonian_d must reproduce (tools/
 * gen_fixtures_triangle.jl). Guarded so deleting the .inc.h leaves the suite
 * building (graceful skip), exactly like the sibling test_ucp_d24.c:38. */
#if __has_include("fixtures_triangle.inc.h")
#include "fixtures_triangle.inc.h"
#define RAC_HAVE_TRIANGLE_FIXTURES 1
#endif

/* ---- helpers ------------------------------------------------------------- */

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

/* operator norm of a 4x4 Hermitian D (||hat_h - h|| oracle), via the frozen
 * n=4 Hermitian op-norm. */
static double opnorm4(const double _Complex D[16])
{
    return rac_opnxn_opnorm_herm_d(D, 4);
}

/* a random 2x2 unitary = eigenvectors of a random 2x2 Hermitian (columns are the
 * eigenvectors). Returns U row-major in [u00,u01,u10,u11]. */
static void rand_unitary2(double _Complex U[4])
{
    double a = frand(), d = frand();
    double _Complex b = frand() + frand() * I;
    /* eigenvectors of [[a,b],[conj(b),d]]. lambda_min eigenvector v_-, lambda_max
     * eigenvector v_+. Use the closed form. */
    double s = (a - d) / 2.0;
    double bb = cabs(b);
    double r = sqrt(s * s + bb * bb);
    if (r < 1e-12) { U[0] = 1; U[1] = 0; U[2] = 0; U[3] = 1; return; }
    /* eigenvector for lambda_max = (a+d)/2 + r: (b, r - s) normalized (up to phase).
     * eigenvector for lambda_min: (b, -r - s). */
    double _Complex v0p = b, v1p = r - s;
    double _Complex v0m = b, v1m = -r - s;
    double np = sqrt(cabs(v0p) * cabs(v0p) + cabs(v1p) * cabs(v1p));
    double nm = sqrt(cabs(v0m) * cabs(v0m) + cabs(v1m) * cabs(v1m));
    if (np < 1e-12) { v0p = 1; v1p = 0; np = 1; }
    if (nm < 1e-12) { v0m = 0; v1m = 1; nm = 1; }
    U[0] = v0m / nm; U[1] = v0p / np;     /* columns: v_- , v_+ */
    U[2] = v1m / nm; U[3] = v1p / np;
}

/* M = U D U^dag for 2x2 (D diagonal real), row-major 2x2 into out. */
static void conj_diag2(double _Complex out[4], const double _Complex U[4],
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

/* M = (Us (x) Ur) diag(d0..d3) (Us (x) Ur)^dag for a 4x4 over |i_s i_r>. */
static void conj_diag4(double _Complex out[16], const double _Complex Us[4],
                       const double _Complex Ur[4], const double d[4])
{
    double _Complex W[16];
    kron22(W, Us, Ur);     /* W = Us (x) Ur (unitary) */
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < 4; k++)
                acc += W[i * 4 + k] * d[k] * conj(W[j * 4 + k]);
            out[i * 4 + j] = acc;
        }
}

/* scale a 4x4 Hermitian so ||h|| <= 1 (divide by its op-norm if > 1). */
static void unit_norm16(double _Complex h[16])
{
    double nrm = opnorm4(h);
    if (nrm > 1.0)
        for (int k = 0; k < 16; k++) h[k] /= nrm;
}


/* ---- generic pairwise-commutator norm over the FULL n-qubit space ---------
 * Two terms on (s1,r1) and (s2,r2) share 0, 1, or 2 qubits. We lift both to the
 * subspace of their UNION of qubits (at most 4 qubits => 16x16) and compute the
 * commutator op-norm there. For 0 shared qubits the commutator is exactly 0
 * (returns 0 without building the lift). This is the INDEPENDENT oracle for both
 * the input-precondition measurement (random construction) and the output exact
 * commutation. */

/* place the 2x2 entry of a 4x4 term `h` on support (s,r) into the index of a
 * `w`-qubit operator: row/col over the w qubits in `qubits[]` order. */
static void lift_term(double _Complex *out, int dim, const int *qubits, int w,
                      const double _Complex h[16], int s, int r)
{
    /* locate positions of s, r within qubits[] (high..low order = qubits[0] high) */
    int ps = -1, pr = -1;
    for (int t = 0; t < w; t++) {
        if (qubits[t] == s) ps = t;
        if (qubits[t] == r) pr = t;
    }
    /* out[row][col] = h[(2 i_s + i_r)*4 + (2 j_s + j_r)] * prod_{other} delta. */
    for (int row = 0; row < dim; row++)
        for (int col = 0; col < dim; col++) {
            /* extract bit of row/col at qubit position t (t=0 is HIGH bit). */
            int ok = 1;
            int is = (row >> (w - 1 - ps)) & 1, ir = (row >> (w - 1 - pr)) & 1;
            int js = (col >> (w - 1 - ps)) & 1, jr = (col >> (w - 1 - pr)) & 1;
            for (int t = 0; t < w && ok; t++) {
                if (t == ps || t == pr) continue;
                int rb = (row >> (w - 1 - t)) & 1, cb = (col >> (w - 1 - t)) & 1;
                if (rb != cb) ok = 0;     /* identity on the unaffected qubits */
            }
            out[row * dim + col] =
                ok ? h[(2 * is + ir) * 4 + (2 * js + jr)] : 0.0;
        }
}

/* ||[term1, term2]|| over the union of their supports. */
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
    /* sort ascending so a stable HIGH..LOW ordering. */
    for (int a = 0; a < w; a++)
        for (int b = a + 1; b < w; b++)
            if (qubits[b] < qubits[a]) {
                int tmp = qubits[a]; qubits[a] = qubits[b]; qubits[b] = tmp;
            }
    /* count shared qubits. */
    int shared = 0;
    for (int t = 0; t < w; t++)
        if ((qubits[t] == s1 || qubits[t] == r1) &&
            (qubits[t] == s2 || qubits[t] == r2))
            shared++;
    if (shared == 0) return 0.0;   /* disjoint support => exact commute */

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
            iC[i * dim + j] = I * (pq - qp);   /* i*[L1,L2], Hermitian */
        }
    double nrm = rac_opnxn_opnorm_herm_d(iC, dim);
    free(L1); free(L2); free(iC);
    return nrm;
}

/* max pairwise commutator over a whole Hamiltonian (the precondition / output
 * oracle, INDEPENDENT of the library's own max_pair_comm). */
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

/* ---- random eps-almost-commuting Hamiltonian construction -----------------
 * STEP 1 (exactly-commuting base): one random 2x2 unitary U_q per qubit q; each
 *   edge (s,r) is diagonal in U_s (x) U_r (random real diagonal). Terms sharing a
 *   qubit q are both diagonal in U_q on the shared factor -> commute EXACTLY.
 * STEP 2 (eps perturbation): h = h0 + delta P, P a random unit-norm 2x2-pair
 *   Hermitian; rescale ||h|| <= 1.
 * STEP 3 (measure-and-rescale loop): measure the ACTUAL max pairwise commutator;
 *   if > eps, scale ALL perturbations by (eps/c_max)*0.95 and recompute, until
 *   c_max <= eps. GUARANTEES the hypothesis ||[h_I,h_J]|| <= eps (Rule 4). */

/* build a triangle/edge set on n qubits: returns m edges into E (pairs s<r). */
static int make_edges(int n, int (*E)[2], int max_edges)
{
    int m = 0;
    for (int s = 0; s < n && m < max_edges; s++)
        for (int r = s + 1; r < n && m < max_edges; r++)
            if ((rand() & 3) != 0)        /* ~3/4 density */
                { E[m][0] = s; E[m][1] = r; m++; }
    if (m == 0) { E[0][0] = 0; E[0][1] = 1; m = 1; }   /* never empty */
    return m;
}

/* fills H (already-allocated terms[]) with a random eps-almost-commuting instance
 * on n qubits using edge set E (m edges). adversarial: if `degen` make some terms
 * nearly degenerate on a factor (forces step-A snapping). Returns measured c_max. */
static double build_random_H(rac_hamiltonian_t *H, int n, int (*E)[2], int m,
                             double eps, int degen)
{
    double _Complex U[16][4];          /* per-qubit unitary (n <= 16) */
    for (int q = 0; q < n; q++) rand_unitary2(U[q]);

    double _Complex h0[64][16], P[64][16];   /* base + perturbation per edge */
    for (int e = 0; e < m; e++) {
        int s = E[e][0], r = E[e][1];
        double d[4];
        for (int k = 0; k < 4; k++) d[k] = frand();
        if (degen && (e % 2 == 0)) {
            /* near-degenerate on the r-factor: make d[0]~d[1], d[2]~d[3] so the
             * r-components have tiny gaps (forces a step-A snap on r). */
            d[1] = d[0] + 1e-4 * frand();
            d[3] = d[2] + 1e-4 * frand();
        }
        conj_diag4(h0[e], U[s], U[r], d);
        unit_norm16(h0[e]);
        /* random unit-norm Hermitian perturbation */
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

    double delta = eps / 8.0;
    for (int iter = 0; iter < 40; iter++) {
        for (int e = 0; e < m; e++) {
            for (int k = 0; k < 16; k++) H->terms[e].h[k] = h0[e][k] + delta * P[e][k];
            H->terms[e].s = E[e][0]; H->terms[e].r = E[e][1];
            unit_norm16(H->terms[e].h);
        }
        double cmax = max_pair_comm(H);
        if (cmax <= eps) return cmax;
        delta *= (eps / cmax) * 0.95;
    }
    /* final clamp */
    for (int e = 0; e < m; e++) {
        for (int k = 0; k < 16; k++) H->terms[e].h[k] = h0[e][k] + delta * P[e][k];
        H->terms[e].s = E[e][0]; H->terms[e].r = E[e][1];
        unit_norm16(H->terms[e].h);
    }
    return max_pair_comm(H);
}

/* ---- (1) §A3 TRIANGLE END-TO-END (the crown oracle) ---------------------- */

static void build_triangle(rac_hamiltonian_t *H, rac_term_t terms[3])
{
    const double _Complex X[4]  = {0, 1, 1, 0};
    const double _Complex Z[4]  = {1, 0, 0, -1};
    const double _Complex P0[4] = {1, 0, 0, 0};   /* |0><0| */
    const double _Complex P1[4] = {0, 0, 0, 1};   /* |1><1| */
    double _Complex XP0[16], ZP1[16], XX[16], P0X[16], P1Z[16];
    kron22(XP0, X, P0); kron22(ZP1, Z, P1);
    kron22(XX, X, X);
    kron22(P0X, P0, X); kron22(P1Z, P1, Z);
    /* h_12 = X(x)|0><0| + (1/100) Z(x)|1><1| ; (qubit1=s=0, qubit2=r=1) */
    terms[0].s = 0; terms[0].r = 1;
    for (int k = 0; k < 16; k++) terms[0].h[k] = XP0[k] + 0.01 * ZP1[k];
    /* h_13 = X(x)X ; (qubit1=0, qubit3=2) */
    terms[1].s = 0; terms[1].r = 2;
    for (int k = 0; k < 16; k++) terms[1].h[k] = XX[k];
    /* h_23 = |0><0|(x)X + (1/100)|1><1|(x)Z ; (qubit2=1, qubit3=2) */
    terms[2].s = 1; terms[2].r = 2;
    for (int k = 0; k < 16; k++) terms[2].h[k] = P0X[k] + 0.01 * P1Z[k];
    H->n = 3; H->m = 3; H->terms = terms;
}

static void test_triangle(char *summary)
{
    rac_term_t terms[3];
    rac_hamiltonian_t H;
    build_triangle(&H, terms);

    /* PART (a): full ALGORITHM. eps tiny (well below the 1/100 coefficients), so
     * all terms are gapped on both factors -> steps A,B are no-ops, all level 2. */
    double eps = 1e-6;
    rac_rounded_t out = {0};
    double mte = rac_round_hamiltonian_d(&out, &H, eps);
    double bound = 216.0 * pow(eps, 1.0 / 6.0);
    assert(out.max_pair_comm <= 1e-10 &&
           "A3 algorithm: rounded Hhat must commute exactly (eq:exact-commutation)");
    assert(mte <= bound + 1e-12 &&
           "A3 algorithm: ||hat_h - h|| <= 216 eps^{1/6} (eq:overall-rounding-term-error)");
    /* the rounded terms must keep their supports (locality preserved). */
    for (int e = 0; e < 3; e++)
        assert(out.Hhat.terms[e].s == terms[e].s &&
               out.Hhat.terms[e].r == terms[e].r &&
               "A3: locality (s,r) preserved per term");
    double alg_resid = out.max_pair_comm;
    rac_rounded_clear(&out);

    /* PART (b): PUBLISHED-PIVOT ORACLE (main.tex:905-909). Inject the paper pivots
     * directly via the double-cheese apply and match the explicit rounded terms. */
    const double _Complex X[4]  = {0, 1, 1, 0};
    const double _Complex P0[4] = {1, 0, 0, 0};
    double _Complex o12[16], o13[16], o23[16], t12[16], t13[16], t23[16];
    rac_double_cheese_apply_d(o12, terms[0].h, X, P0);   /* R1=X, R2=|0><0| */
    rac_double_cheese_apply_d(o13, terms[1].h, X, X);    /* R1=X, R3=X */
    rac_double_cheese_apply_d(o23, terms[2].h, P0, X);   /* R2=|0><0|, R3=X */
    kron22(t12, X, P0);   /* hat_h_12 = X(x)|0><0| */
    kron22(t13, X, X);    /* hat_h_13 = X(x)X */
    kron22(t23, P0, X);   /* hat_h_23 = |0><0|(x)X */
    double rmax = 0;
    for (int k = 0; k < 16; k++) {
        double r12 = cabs(o12[k] - t12[k]), r13 = cabs(o13[k] - t13[k]),
               r23 = cabs(o23[k] - t23[k]);
        if (r12 > rmax) rmax = r12;
        if (r13 > rmax) rmax = r13;
        if (r23 > rmax) rmax = r23;
    }
    assert(rmax < 1e-12 &&
           "A3 oracle: published pivots must reproduce main.tex:905-909 exactly");

    sprintf(summary,
            "A3: algorithm max_pair_comm=%.2e, ||hat_h-h||max=%.3e (bound %.2f); "
            "published-pivot oracle residual %.2e (== main.tex:905-909)",
            alg_resid, mte, bound, rmax);
}

/* ---- (2)+(3) EXACT COMMUTATION + THE BOUND on RANDOM H -------------------- */

static void test_random_bound(char *summary)
{
    const double epslist[4] = {1e-1, 1e-2, 1e-3, 1e-4};
    double global_max_ratio = 0.0, global_max_comm = 0.0;
    double global_max_total_ratio = 0.0;
    int trials = 0;

    for (int ei = 0; ei < 4; ei++) {
        double eps = epslist[ei];
        for (int t = 0; t < 120; t++) {
            int n = 3 + (rand() % 4);          /* 3..6 qubits */
            int E[64][2];
            int m = make_edges(n, E, 64);
            rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
            rac_hamiltonian_t H = {n, m, terms};
            int degen = (t % 3 == 0);
            double cin = build_random_H(&H, n, E, m, eps, degen);
            assert(cin <= eps + 1e-12 &&
                   "construction: input must satisfy ||[h_I,h_J]|| <= eps (Rule 4)");

            rac_rounded_t out = {0};
            double mte = rac_round_hamiltonian_d(&out, &H, eps);
            double bound = 216.0 * pow(eps, 1.0 / 6.0);

            /* EXACT COMMUTATION (the strongest oracle), measured INDEPENDENTLY. */
            double comm = max_pair_comm(&out.Hhat);
            assert(comm <= 1e-10 &&
                   "random: Hhat must commute exactly (eq:exact-commutation)");
            assert(out.max_pair_comm <= 1e-10 &&
                   "random: library max_pair_comm must agree");
            if (comm > global_max_comm) global_max_comm = comm;

            /* THE BOUND per term + total. */
            double total = 0.0;
            for (int e = 0; e < m; e++) {
                double _Complex D[16];
                for (int k = 0; k < 16; k++)
                    D[k] = out.Hhat.terms[e].h[k] - H.terms[e].h[k];
                double err = opnorm4(D);
                assert(err <= bound + 1e-9 &&
                       "random: ||hat_h_I - h_I|| <= 216 eps^{1/6} VIOLATED");
                double ratio = err / bound;
                if (ratio > global_max_ratio) global_max_ratio = ratio;
                total += err;
            }
            assert(mte <= bound + 1e-9 && "random: max_term_err <= bound");
            /* total bound ||Hhat - H|| <= 216 m eps^{1/6} (triangle ineq). */
            double tot_bound = bound * m;
            assert(total <= tot_bound + 1e-9 &&
                   "random: sum ||hat_h - h|| <= 216 m eps^{1/6}");
            double tr = total / tot_bound;
            if (tr > global_max_total_ratio) global_max_total_ratio = tr;

            rac_rounded_clear(&out);
            free(terms);
            trials++;
        }
    }
    sprintf(summary,
            "random (%d instances, eps in {1e-1..1e-4}): max per-term ratio "
            "err/216eps^1/6 = %.4f (<=1), max total ratio = %.4f, "
            "max exact-commutation residual = %.2e",
            trials, global_max_ratio, global_max_total_ratio, global_max_comm);
}

/* ---- EPS=0 ORACLE: exactly-commuting base -> Hhat ~ H -------------------- */

static void test_eps0_oracle(char *summary)
{
    double max_err = 0.0, max_comm = 0.0;
    for (int t = 0; t < 200; t++) {
        int n = 3 + (rand() % 3);
        int E[64][2];
        int m = make_edges(n, E, 64);
        rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, m, terms};
        /* STEP-1 ONLY (no perturbation): exactly commuting base. */
        build_random_H(&H, n, E, m, 0.0, 0);
        double cin = max_pair_comm(&H);
        assert(cin <= 1e-12 && "eps=0: base must be exactly commuting");

        double eps = 1e-12;             /* tiny eps -> tiny eta_2, eta_1 */
        rac_rounded_t out = {0};
        rac_round_hamiltonian_d(&out, &H, eps);
        for (int e = 0; e < m; e++) {
            double _Complex D[16];
            for (int k = 0; k < 16; k++)
                D[k] = out.Hhat.terms[e].h[k] - H.terms[e].h[k];
            double err = opnorm4(D);
            if (err > max_err) max_err = err;
        }
        double comm = max_pair_comm(&out.Hhat);
        if (comm > max_comm) max_comm = comm;
        assert(max_err <= 1e-9 &&
               "eps=0: already-commuting terms must be left ~unchanged");
        assert(comm <= 1e-10 && "eps=0: Hhat must be exactly commuting");
        rac_rounded_clear(&out);
        free(terms);
    }
    sprintf(summary, "eps=0 oracle: max ||hat_h - h|| = %.2e, max residual = %.2e",
            max_err, max_comm);
}

/* ---- DOUBLE vs ARB@prec=53 ----------------------------------------------- */

static void test_double_vs_arb(char *summary)
{
    const slong prec = 53;
    double eps = 1e-3;
    double worst_rad = 0.0;
    int n = 4, E[64][2];
    int m = make_edges(n, E, 64);
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t H = {n, m, terms};
    build_random_H(&H, n, E, m, eps, 0);
    rac_rounded_t out = {0};
    rac_round_hamiltonian_d(&out, &H, eps);

    /* per-term error ball certified <= bound; contains double value. */
    for (int e = 0; e < m; e++) {
        double _Complex D[16];
        for (int k = 0; k < 16; k++)
            D[k] = out.Hhat.terms[e].h[k] - H.terms[e].h[k];
        double err_d = opnorm4(D);

        arb_t err_a, bound_a;
        arb_init(err_a); arb_init(bound_a);
        rac_round_term_err_arb(err_a, bound_a, &out, &H, e, eps, prec);
        assert(arb_le(err_a, bound_a) &&
               "arb: certified per-term error <= 216 eps^{1/6}");
        arb_t wide, slack; arf_t y;
        arb_init(wide); arb_init(slack); arf_init(y);
        arb_set_d(slack, 1e-9);
        arb_set(wide, err_a); arb_add_error(wide, slack);
        arf_set_d(y, err_d);
        assert(arb_contains_arf(wide, y) &&
               "arb: double-path per-term error escapes the certified ball");
        double rad = mag_get_d(arb_radref(err_a));
        if (rad > worst_rad) worst_rad = rad;
        arb_clear(wide); arb_clear(slack); arf_clear(y);
        arb_clear(err_a); arb_clear(bound_a);
    }

    /* exact-commutation residual certified ~0. */
    arb_t res_a;
    arb_init(res_a);
    rac_round_max_pair_comm_arb(res_a, &out.Hhat, prec);
    double res_d = rac_round_max_pair_comm_d(&out.Hhat);
    double lo = arf_get_d(arb_midref(res_a), ARF_RND_DOWN);
    assert(lo < 1e-8 && "arb: certified commutation residual must be ~0");
    arb_clear(res_a);

    sprintf(summary,
            "double-vs-arb@prec=53: per-term err balls contain double value, "
            "worst radius %.2e; commutation residual double=%.2e arb~0",
            worst_rad, res_d);
    rac_rounded_clear(&out);
    free(terms);
}

/* is the 4x4 term `h` 1-local on the r-factor (acts as I_s (x) g_r)? i.e. the s
 * factor is a multiple of I: blocks (0,1),(1,0) in 2x2 are ~0 and (0,0)==(1,1). */
static int is_1local_on_r(const double _Complex h[16])
{
    /* h = I (x) g  <=>  h[(2 is+ir),(2 js+jr)] = delta(is,js) g[ir,jr]. */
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

/* is `h` ~ c I_4 (0-local)? */
static int is_0local(const double _Complex h[16])
{
    double _Complex c = h[0];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex want = (i == j) ? c : 0.0;
            if (cabs(h[i * 4 + j] - want) > 1e-9) return 0;
        }
    return 1;
}

/* build the 3-term coverage instance: term_0 on (0,1) is nearly I (x) X with a
 * tiny s=Z component (coefficient c) -> NOT (0,eta_2)-gapped -> STEP A snaps qubit
 * 0 away -> 1-local on qubit 1; term_1 on (1,2)=X(x)X and term_2 on (0,2)=X(x)X
 * are gapped (level 2) and keep qubit 1 / qubit 0 at degree >= 2. The s-gap of
 * term_0 is ~2c and its commutator with term_2 is ~2c, so pick c <= eps/2 to
 * respect the pairwise-eps hypothesis while staying NOT-(0,eta_2)-gapped (2c <
 * eta_2 = eps^{1/3} for c <= eps/2, eps <= 1). */
static void build_cover(rac_term_t terms[3], double c)
{
    const double _Complex I2[4] = {1, 0, 0, 1};
    const double _Complex X[4]  = {0, 1, 1, 0};
    const double _Complex Z[4]  = {1, 0, 0, -1};
    double _Complex IX[16], ZX[16], XX[16];
    kron22(IX, I2, X); kron22(ZX, Z, X); kron22(XX, X, X);
    terms[0].s = 0; terms[0].r = 1;
    for (int k = 0; k < 16; k++) terms[0].h[k] = IX[k] + c * ZX[k];
    unit_norm16(terms[0].h);
    terms[1].s = 1; terms[1].r = 2;
    for (int k = 0; k < 16; k++) terms[1].h[k] = XX[k];
    terms[2].s = 0; terms[2].r = 2;
    for (int k = 0; k < 16; k++) terms[2].h[k] = XX[k];
}

/* ---- ADVERSARIAL SNAPPING COVERAGE (proves STEP A/B are NON-VACUOUS) ------
 * Two regimes of the SAME instance distinguish the snapping levels:
 *  - eps = 1e-3: eta_1 = sqrt(eps + 16 eps^{1/3}) ~ 1.265 < Delta(X) = 2, so the
 *    snapped term_0 = I (x) X STAYS 1-local (gapped on qubit 1) -> H^snp_1, and
 *    qubit 1 (deg 2) is Case 2a with the REAL pivot R_1 = X. We assert term_0 is
 *    1-LOCAL on qubit 1 in the rounded output (STEP A fired, STEP B did not).
 *  - eps = 1e-1: eta_1 ~ 2.74 > Delta(X) = 2, so STEP B snaps term_0 all the way
 *    to c I (0-local). We assert term_0 is ~0-local (STEP B fired).
 * Both regimes: the rounded Hamiltonian commutes exactly and meets 216 eps^{1/6}.
 * This makes the level-1 (Case 2a) and level-0 (STEP B) paths non-vacuous. */
static void test_snapping_coverage(char *summary)
{
    rac_term_t terms[3];
    rac_hamiltonian_t H = {3, 3, terms};

    /* regime 1: eps small -> term_0 stays 1-local (Case 2a). c = eps/4 keeps the
     * commutator (~2c) within eps with headroom. */
    double eps1 = 1e-3;
    build_cover(terms, eps1 / 4.0);
    assert(max_pair_comm(&H) <= eps1 + 1e-12 &&
           "snapping-coverage: instance must satisfy ||[h_I,h_J]|| <= eps");
    rac_rounded_t o1 = {0};
    double mte1 = rac_round_hamiltonian_d(&o1, &H, eps1);
    double b1 = 216.0 * pow(eps1, 1.0 / 6.0);
    double _Complex D0[16];
    for (int k = 0; k < 16; k++) D0[k] = o1.Hhat.terms[0].h[k] - terms[0].h[k];
    double e1 = opnorm4(D0);
    /* STEP A non-vacuity (structural, not magnitude): the INPUT term_0 is genuinely
     * 2-local (the s=Z component makes it NOT 1-local-on-r), but the ROUNDED term_0
     * IS 1-local on qubit 1 -> qubit 0 was snapped away in STEP A. */
    assert(!is_1local_on_r(terms[0].h) &&
           "coverage(1): the INPUT term_0 must be genuinely 2-local (Z component)");
    assert(is_1local_on_r(o1.Hhat.terms[0].h) &&
           "coverage(1): rounded term_0 must be 1-local on qubit 1 (STEP A snapped qubit 0)");
    assert(!is_0local(o1.Hhat.terms[0].h) &&
           "coverage(1): term_0 must NOT be 0-local at eps=1e-3 (STEP B does not fire)");
    assert(o1.max_pair_comm <= 1e-10 && mte1 <= b1 + 1e-9 &&
           "coverage(1): Hhat commutes + bound holds");
    rac_rounded_clear(&o1);

    /* regime 2: eps larger -> term_0 snapped to 0-local (STEP B). */
    double eps2 = 1e-1;
    build_cover(terms, eps2 / 4.0);
    assert(max_pair_comm(&H) <= eps2 + 1e-12 &&
           "snapping-coverage(2): instance must satisfy ||[h_I,h_J]|| <= eps");
    rac_rounded_t o2 = {0};
    double mte2 = rac_round_hamiltonian_d(&o2, &H, eps2);
    double b2 = 216.0 * pow(eps2, 1.0 / 6.0);
    assert(is_0local(o2.Hhat.terms[0].h) &&
           "coverage(2): term_0 must be ~0-local at eps=1e-1 (STEP B fired)");
    assert(o2.max_pair_comm <= 1e-10 && mte2 <= b2 + 1e-9 &&
           "coverage(2): Hhat commutes + bound holds");
    rac_rounded_clear(&o2);

    sprintf(summary,
            "snapping-coverage: eps=1e-3 term_0 -> 1-local (Case 2a, err %.3e); "
            "eps=1e-1 term_0 -> 0-local (STEP B, err %.3e); both commute exactly",
            e1, mte2);
}

/* ---- corpus fixture: the Delta >< eta_2 STEP-A straddle --------------------
 * rac_adv_gap_at (rac_adversarial.h, FINDINGS §E2/§A6) builds a 2x2 with gap
 * EXACTLY eta + delta. Here eta = eta_2 = eps^{1/3} is the STEP-A gapped/degenerate
 * threshold (rac_round_pivot.c: a component with gap >= eta_2 is a valid Case-2b
 * pivot; below it the factor is snapped). We assert the +-delta knob STRADDLES the
 * threshold deterministically — a wrong-branch bug at Delta >< eta_2 flips which
 * side delta selects. */
static void test_corpus_gap_straddle(char *summary)
{
    const double eps = 1e-3;
    const double eta_2 = cbrt(eps); /* eps^{1/3} = 0.1, the STEP-A threshold */
    const double delta = 1e-9;

    double _Complex Aabove[4], Abelow[4];
    rac_adv_gap_at(Aabove, eta_2, +delta);
    rac_adv_gap_at(Abelow, eta_2, -delta);
    double g_above = rac_2x2_gap_d(Aabove);
    double g_below = rac_2x2_gap_d(Abelow);

    assert(fabs(g_above - (eta_2 + delta)) < 1e-14 &&
           "corpus: Delta(A) = eta_2 + delta exactly (above)");
    assert(g_above >= eta_2 && g_below < eta_2 &&
           "corpus: +delta gapped (>= eta_2), -delta degenerate (< eta_2) -- STEP A decision");
    assert((g_above - eta_2) * (g_below - eta_2) < 0.0 &&
           "corpus: the +-delta knob STRADDLES the eta_2 threshold");
    sprintf(summary,
            "corpus gap-straddle: Delta-eta_2 = %+.1e (gapped arm) / %+.1e "
            "(snap arm) at eta_2 = eps^{1/3} = %.3f",
            g_above - eta_2, g_below - eta_2, eta_2);
}

/* ---- JULIA-FIXTURE CROSS-CHECK: rac_round output == fixture hat_h (rac-4ak.2) -
 * For each Julia-generated triangle fixture (tools/gen_fixtures_triangle.jl), build
 * the 3-term Hamiltonian from the fixture's INPUT terms, run the FULL pipeline
 * rac_round_hamiltonian_d, and assert each rounded term equals the fixture's
 * MECHANICAL hat_h_{i,j} to ~1e-10 -- a C-vs-Julia cross-check against an
 * INDEPENDENT recomputation, not author-typed numbers. Also re-asserts the
 * theorem guarantees (exact commutation + 216 eps^{1/6}) on the same instance. */
#ifdef RAC_HAVE_TRIANGLE_FIXTURES
static void test_triangle_fixtures(char *summary)
{
    double worst = 0.0;
    for (int fi = 0; fi < RAC_TRIANGLE_NFIX; fi++) {
        const rac_triangle_fixture *f = &rac_triangle_fixtures[fi];
        rac_term_t terms[3];
        for (int e = 0; e < 3; e++) {
            terms[e].s = f->s[e]; terms[e].r = f->r[e];
            for (int k = 0; k < 16; k++)
                terms[e].h[k] = f->h_re[e * 16 + k] + f->h_im[e * 16 + k] * I;
        }
        rac_hamiltonian_t H = {3, 3, terms};
        rac_rounded_t out = {0};
        double mte = rac_round_hamiltonian_d(&out, &H, f->eps);
        double bound = 216.0 * pow(f->eps, 1.0 / 6.0);

        /* theorem guarantees on the same instance. */
        assert(out.max_pair_comm <= 1e-10 &&
               "fixture: Hhat must commute exactly (eq:exact-commutation)");
        assert(mte <= bound + 1e-9 &&
               "fixture: ||hat_h - h|| <= 216 eps^{1/6}");

        /* THE cross-check: each rounded term == the Julia MECHANICAL hat_h. */
        for (int e = 0; e < 3; e++) {
            assert(out.Hhat.terms[e].s == f->s[e] &&
                   out.Hhat.terms[e].r == f->r[e] &&
                   "fixture: rounded support (s,r) must match the fixture");
            for (int k = 0; k < 16; k++) {
                double _Complex want =
                    f->hat_h_re[e * 16 + k] + f->hat_h_im[e * 16 + k] * I;
                double d = cabs(out.Hhat.terms[e].h[k] - want);
                if (d > worst) worst = d;
                assert(d < 1e-10 &&
                       "fixture: rac_round output != Julia hat_h_{i,j} (C-vs-Julia)");
            }
        }
        rac_rounded_clear(&out);
    }
    sprintf(summary,
            "triangle fixtures (%d, Julia-generated): rac_round output == hat_h, "
            "worst entry residual %.2e (< 1e-10)",
            RAC_TRIANGLE_NFIX, worst);
}
#endif

/* ---- unused-helper guards (some helpers used only by certain paths) ------- */
static void touch_unused(void)
{
    double _Complex U[4], M[4]; double d[2] = {0.3, -0.2};
    rand_unitary2(U); conj_diag2(M, U, d); (void)M;
}

int main(void)
{
    srand(20260615u);
    char s1[512], s2[512], s3[512], s4[512], s5[512], s6[512];
    touch_unused();
    test_triangle(s1);
    test_eps0_oracle(s2);
    test_random_bound(s3);
    test_double_vs_arb(s4);
    test_snapping_coverage(s5);
    test_corpus_gap_straddle(s6);
    printf("test_round: all assertions passed\n");
    printf("  %s\n  %s\n  %s\n  %s\n  %s\n  %s\n", s1, s2, s3, s4, s5, s6);
#ifdef RAC_HAVE_TRIANGLE_FIXTURES
    {
        char s7[512];
        test_triangle_fixtures(s7);
        printf("  %s\n", s7);
    }
#else
    printf("  triangle fixtures: none (fixtures_triangle.inc.h not generated yet)\n");
#endif
    return 0;
}
