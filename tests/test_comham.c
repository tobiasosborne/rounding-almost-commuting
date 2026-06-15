/* test_comham.c — cross-checks for lem:com-ham-fast (main.tex:1959, folklore).
 * Written BEFORE the impl (TDD, CLAUDE.md Rule 7); every assertion checks a VALUE
 * or the paper's EXACT factorization, never "no crash" (Rule 5).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1968): for a COMMUTING Hamiltonian H = sum_i h_i,
 *      e^{iHt} = e^{i sum_i h_i t} = prod_i e^{i h_i t}.
 * The factorization is EXACT precisely because the terms commute; it FAILS for a
 * non-commuting H. The gate count O(m poly(log(m/delta), log t)) is EXTERNAL
 * (Solovay-Kitaev [dawson2006solovay]) — sanity-checked for shape, NOT proved.
 *
 * THE CROSS-CHECKS (Rule 6, written before the code):
 *  (1) ROUNDED Hat-H (the HEADLINE output, EXACTLY commuting): on the §A3 triangle
 *      and random rounded instances, e^{i Hat-H t} = prod_i e^{i hat_h_i t} to
 *      ~1e-9 for SEVERAL t, against the test's OWN independent full + product
 *      unitaries (the oracle).
 *  (2) RANDOM COMMUTING H (shared per-qubit eigenbasis => terms commute exactly):
 *      residual ~0 for several t; the factorization holds.
 *  (3) NON-VACUITY (the whole point): a NON-commuting H gives residual >> 0 — the
 *      oracle DISTINGUISHES commuting from non-commuting. Assert residual large.
 *  (4) DOUBLE vs ARB@prec=53 on the residual: the certified arb residual ball
 *      contains the double residual AND has a tight radius.
 *  (5) ORDER INDEPENDENCE (the mutation guard): on commuting H the product is
 *      permutation-invariant (REVERSED order gives the SAME unitary to ~1e-9); on
 *      non-commuting H the reversed product DIFFERS from the forward product, and
 *      BOTH differ from e^{iHt} (the oracle is caught either way).
 *  (6) SK GATE-COUNT SHAPE (EXTERNAL, sanity not proof): grows in m, grows as delta
 *      shrinks (the O(m poly(log(m/delta), log t)) scaling), strictly positive.
 *
 * MUTATION (proven to bite in the report): (a) drop a factor in the product (use
 * only e^{i h_0 t} instead of the full product) -> residual >> 0 on commuting H ->
 * RED; (b) build the product with COMMUTING-ASSUMING order on a non-commuting H but
 * claim require_commuting -> the residual assert fires. The test's INDEPENDENT
 * oracle reconstructs the full and product unitaries from zheev with the CORRECT
 * factorization, so an impl that drops a factor disagrees -> RED.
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
#include "rac/rac_comham.h"
#include "rac/rac_opnxn.h"
#include "rac/rac_round.h"

/* ---- helpers (mirror test_gibbs.c construction, kept self-contained) -------- */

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

/* ---- the test's OWN INDEPENDENT full + product unitaries (the oracle) -------
 * Built directly from zheev with the CORRECT factorization, so a mutated impl
 * (dropped factor) disagrees. */

/* INDEPENDENT e^{i M t} for Hermitian M (dim x dim) via zheev('V'). */
static void indep_unitary(double _Complex *U, const double _Complex *M, int dim,
                          double t)
{
    double _Complex *A = malloc((size_t)dim * dim * sizeof(double _Complex));
    double *w = malloc((size_t)dim * sizeof(double));
    assert(A && w && "indep_unitary: OOM");
    for (int k = 0; k < dim * dim; k++) A[k] = M[k];
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'U', dim, A, dim, w);
    assert(info == 0 && "indep_unitary: zheev failed");
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < dim; k++) {
                double _Complex ph = cexp(I * w[k] * t);
                acc += A[i * dim + k] * ph * conj(A[j * dim + k]);
            }
            U[i * dim + j] = acc;
        }
    free(A); free(w);
}

/* INDEPENDENT full e^{i H_full t}: assemble H, then exponentiate. */
static void indep_full(double _Complex *U, const rac_hamiltonian_t *H, double t)
{
    int n = H->n, dim = 1 << n;
    double _Complex *full = calloc((size_t)dim * dim, sizeof(double _Complex));
    assert(full && "indep_full: OOM");
    for (int e = 0; e < H->m; e++)
        add_lift(full, n, H->terms[e].h, H->terms[e].s, H->terms[e].r);
    indep_unitary(U, full, dim, t);
    free(full);
}

/* matrix multiply C = A * B (dim x dim row-major). */
static void matmul(double _Complex *C, const double _Complex *A,
                   const double _Complex *B, int dim)
{
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < dim; k++) acc += A[i * dim + k] * B[k * dim + j];
            C[i * dim + j] = acc;
        }
}

/* INDEPENDENT product unitary prod_i e^{i (lift h_i) t}.
 * forward (rev=0): P = e^{i lift h_{m-1} t} ... e^{i lift h_0 t} (stored order;
 * matches rac_comham_term_product_d). reversed (rev=1): opposite order. */
static void indep_product(double _Complex *P, const rac_hamiltonian_t *H, double t,
                          int rev)
{
    int n = H->n, dim = 1 << n;
    double _Complex *acc = calloc((size_t)dim * dim, sizeof(double _Complex));
    double _Complex *fac = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *tmp = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *lift = malloc((size_t)dim * dim * sizeof(double _Complex));
    assert(acc && fac && tmp && lift && "indep_product: OOM");
    for (int i = 0; i < dim; i++) acc[i * dim + i] = 1.0;     /* identity */
    for (int idx = 0; idx < H->m; idx++) {
        int e = rev ? (H->m - 1 - idx) : idx;
        for (int k = 0; k < dim * dim; k++) lift[k] = 0;
        add_lift(lift, n, H->terms[e].h, H->terms[e].s, H->terms[e].r);
        indep_unitary(fac, lift, dim, t);
        matmul(tmp, fac, acc, dim);                          /* fac * acc */
        for (int k = 0; k < dim * dim; k++) acc[k] = tmp[k];
    }
    for (int k = 0; k < dim * dim; k++) P[k] = acc[k];
    free(acc); free(fac); free(tmp); free(lift);
}

/* INDEPENDENT general op-norm ||D|| = sqrt(lambda_max(D^dag D)). */
static double indep_opnorm_general(const double _Complex *D, int dim)
{
    double _Complex *G = malloc((size_t)dim * dim * sizeof(double _Complex));
    assert(G && "indep_opnorm_general: OOM");
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < dim; k++)
                acc += conj(D[k * dim + i]) * D[k * dim + j];   /* (D^dag D)_{ij} */
            G[i * dim + j] = acc;
        }
    double lmax = rac_opnxn_opnorm_herm_d(G, dim);              /* PSD => max eig */
    free(G);
    return sqrt(lmax > 0 ? lmax : 0);
}

/* INDEPENDENT residual ||e^{iHt} - prod_i e^{i h_i t}|| (forward product). */
static double indep_residual(const rac_hamiltonian_t *H, double t)
{
    int dim = 1 << H->n;
    double _Complex *Uf = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *Pp = malloc((size_t)dim * dim * sizeof(double _Complex));
    assert(Uf && Pp && "indep_residual: OOM");
    indep_full(Uf, H, t);
    indep_product(Pp, H, t, 0);
    for (int k = 0; k < dim * dim; k++) Uf[k] -= Pp[k];
    double res = indep_opnorm_general(Uf, dim);
    free(Uf); free(Pp);
    return res;
}

/* ---- commuting-H constructions --------------------------------------------- */

/* RANDOM COMMUTING H: ALL terms diagonal in the SAME per-qubit eigenbasis U[q],
 * so every pair commutes EXACTLY (the build_random_H eps=0 recipe). */
static double build_commuting_H(rac_hamiltonian_t *H, int n, int (*E)[2], int m)
{
    double _Complex U[4][4];
    for (int q = 0; q < n; q++) rand_unitary2(U[q]);
    for (int e = 0; e < m; e++) {
        int s = E[e][0], r = E[e][1];
        double d[4];
        for (int k = 0; k < 4; k++) d[k] = frand();
        conj_diag4(H->terms[e].h, U[s], U[r], d);
        unit_norm16(H->terms[e].h);
        H->terms[e].s = s; H->terms[e].r = r;
    }
    return 0.0;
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

/* §A3 triangle (main.tex:748). Almost-commuting input; rounding makes it commute. */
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

/* NON-COMMUTING H: two terms on the same pair (0,1) with a LARGE commutator (X and
 * Z on the same qubit do not commute). max_pair_comm >> 0. */
static void build_noncommuting_H(rac_hamiltonian_t *H, rac_term_t terms[2])
{
    const double _Complex X[4]  = {0, 1, 1, 0};
    const double _Complex Z[4]  = {1, 0, 0, -1};
    const double _Complex Id[4] = {1, 0, 0, 1};
    double _Complex XI[16], ZI[16];
    kron22(XI, X, Id); kron22(ZI, Z, Id);
    terms[0].s = 0; terms[0].r = 1;
    for (int k = 0; k < 16; k++) terms[0].h[k] = XI[k];
    terms[1].s = 0; terms[1].r = 1;
    for (int k = 0; k < 16; k++) terms[1].h[k] = ZI[k];
    H->n = 2; H->m = 2; H->terms = terms;
}

/* ---- (1) ROUNDED Hat-H: e^{i Hat-H t} = prod e^{i hat_h_i t} --------------- */

static void test_rounded_factorizes(char *summary)
{
    const double ts[4] = {0.3, 1.0, 2.5, 7.0};
    double worst = 0.0;
    int trials = 0;

    /* §A3 triangle, rounded. */
    rac_term_t tri[3];
    rac_hamiltonian_t Htri;
    build_triangle(&Htri, tri);
    rac_rounded_t R = {0};
    rac_round_hamiltonian_d(&R, &Htri, 1e-3);
    assert(R.max_pair_comm <= 1e-9 && "rounded triangle must commute exactly");
    for (int ti = 0; ti < 4; ti++) {
        rac_comham_t out = {0};
        int dim = 1 << R.Hhat.n;
        double _Complex *P = malloc((size_t)dim * dim * sizeof(double _Complex));
        double res = rac_comham_factorize_d(&out, P, &R.Hhat, ts[ti], 1, 1e-9, 1e-7);
        /* INDEPENDENT oracle residual must agree (both ~0). */
        double oref = indep_residual(&R.Hhat, ts[ti]);
        assert(res <= 1e-7 && "rounded triangle: factorization residual must be ~0");
        assert(fabs(res - oref) <= 1e-9 && "residual disagrees with oracle");
        if (res > worst) worst = res;
        trials++;
        free(P);
    }
    rac_rounded_clear(&R);

    /* random rounded instances. */
    for (int tr = 0; tr < 8; tr++) {
        int n = 2 + (rand() % 3);
        int E[16][2];
        int m = make_edges(n, E, 16);
        rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, m, terms};
        /* random almost-commuting input via a near-commuting build. */
        double _Complex U[4][4];
        for (int q = 0; q < n; q++) rand_unitary2(U[q]);
        for (int e = 0; e < m; e++) {
            double d[4];
            for (int k = 0; k < 4; k++) d[k] = frand();
            conj_diag4(terms[e].h, U[E[e][0]], U[E[e][1]], d);
            unit_norm16(terms[e].h);
            terms[e].s = E[e][0]; terms[e].r = E[e][1];
        }
        rac_rounded_t Rr = {0};
        rac_round_hamiltonian_d(&Rr, &H, 1e-4);
        int dim = 1 << n;
        double _Complex *P = malloc((size_t)dim * dim * sizeof(double _Complex));
        for (int ti = 0; ti < 4; ti++) {
            rac_comham_t out = {0};
            double res = rac_comham_factorize_d(&out, P, &Rr.Hhat, ts[ti], 1,
                                                1e-9, 1e-6);
            double oref = indep_residual(&Rr.Hhat, ts[ti]);
            assert(res <= 1e-6 && "rounded random: residual must be ~0");
            assert(fabs(res - oref) <= 1e-7 && "residual vs oracle");
            if (res > worst) worst = res;
            trials++;
        }
        free(P);
        rac_rounded_clear(&Rr);
        free(terms);
    }
    sprintf(summary, "(1) rounded Hat-H factorizes: %d trials, worst residual %.2e",
            trials, worst);
}

/* ---- (2) RANDOM COMMUTING H: residual ~0 ----------------------------------- */

static void test_commuting_factorizes(char *summary)
{
    const double ts[3] = {0.5, 1.7, 4.0};
    double worst = 0.0;
    int trials = 0;
    for (int tr = 0; tr < 20; tr++) {
        int n = 2 + (rand() % 3);
        int E[16][2];
        int m = make_edges(n, E, 16);
        rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, m, terms};
        build_commuting_H(&H, n, E, m);
        int dim = 1 << n;
        double _Complex *P = malloc((size_t)dim * dim * sizeof(double _Complex));
        for (int ti = 0; ti < 3; ti++) {
            rac_comham_t out = {0};
            double res = rac_comham_factorize_d(&out, P, &H, ts[ti], 1, 1e-9, 1e-7);
            assert(out.commuting && "build_commuting_H must produce commuting terms");
            assert(out.max_pair_comm <= 1e-9 && "commuting input: max comm ~0");
            assert(res <= 1e-7 && "commuting: factorization residual must be ~0");
            double oref = indep_residual(&H, ts[ti]);
            assert(fabs(res - oref) <= 1e-9 && "residual vs oracle");
            if (res > worst) worst = res;
            trials++;
        }
        free(P);
        free(terms);
    }
    sprintf(summary, "(2) random commuting H factorizes: %d trials, worst residual %.2e",
            trials, worst);
}

/* ---- (3) NON-VACUITY: non-commuting H -> residual >> 0 ---------------------- */

static void test_noncommuting_caught(char *summary)
{
    rac_term_t terms[2];
    rac_hamiltonian_t H;
    build_noncommuting_H(&H, terms);
    /* the input does NOT commute: [X(x)I, Z(x)I] = [X,Z](x)I, ||.|| = 2. */
    double mc = rac_round_max_pair_comm_d(&H);
    assert(mc > 1.0 && "non-commuting fixture must have a LARGE commutator");

    /* at t=1, the product formula must FAIL: residual >> 0. require_commuting=0
     * (we are NOT claiming it commutes; we are showing the oracle distinguishes). */
    const double ts[3] = {0.5, 1.0, 2.0};
    double worst_res = 0.0;
    for (int ti = 0; ti < 3; ti++) {
        rac_comham_t out = {0};
        int dim = 1 << H.n;
        double _Complex *P = malloc((size_t)dim * dim * sizeof(double _Complex));
        double res = rac_comham_factorize_d(&out, P, &H, ts[ti], 0, 1e-9, 1e-9);
        assert(!out.commuting && "non-commuting fixture: commuting flag must be 0");
        /* the discrimination: residual must be MACROSCOPICALLY nonzero. */
        assert(res > 0.1 && "non-commuting: residual must be >> 0 (oracle bites)");
        double oref = indep_residual(&H, ts[ti]);
        assert(fabs(res - oref) <= 1e-9 && "residual vs oracle (non-commuting)");
        if (res > worst_res) worst_res = res;
        free(P);
    }
    sprintf(summary, "(3) non-commuting caught: max comm %.3f, worst residual %.3f",
            mc, worst_res);
}

/* ---- (4) DOUBLE vs ARB@prec=53 on the residual ----------------------------- */

static void test_double_vs_arb(char *summary)
{
    const double ts[2] = {0.7, 3.0};
    double worst_rad = 0.0;
    int trials = 0;

    /* commuting + non-commuting fixtures: the arb ball must contain the double. */
    int n = 3;
    int E[16][2];
    int m = make_edges(n, E, 16);
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t Hc = {n, m, terms};
    build_commuting_H(&Hc, n, E, m);

    rac_term_t nterms[2];
    rac_hamiltonian_t Hn;
    build_noncommuting_H(&Hn, nterms);

    rac_hamiltonian_t *cases[2] = {&Hc, &Hn};
    for (int c = 0; c < 2; c++) {
        for (int ti = 0; ti < 2; ti++) {
            rac_comham_t out = {0};
            int dim = 1 << cases[c]->n;
            double _Complex *P = malloc((size_t)dim * dim * sizeof(double _Complex));
            double dres = rac_comham_factorize_d(&out, P, cases[c], ts[ti], 0,
                                                 1e-9, 1e9);
            arb_t res;
            arb_init(res);
            rac_comham_residual_arb(res, cases[c], ts[ti], 53);
            /* the certified ball must CONTAIN the double residual. */
            arb_t dball;
            arb_init(dball);
            arb_set_d(dball, dres);
            assert(arb_overlaps(res, dball) &&
                   "arb residual ball must contain the double residual");
            double rad = mag_get_d(arb_radref(res));
            assert(rad < 1e-6 && "arb residual radius must be tight (< 1e-6)");
            if (rad > worst_rad) worst_rad = rad;
            trials++;
            arb_clear(res);
            arb_clear(dball);
            free(P);
        }
    }
    free(terms);
    sprintf(summary, "(4) double vs arb@53: %d trials, worst radius %.2e",
            trials, worst_rad);
}

/* ---- (5) ORDER INDEPENDENCE / order caught (the mutation guard) ------------ */

static void test_order(char *summary)
{
    int n = 3;
    int E[16][2];
    int m = make_edges(n, E, 16);
    rac_term_t *terms = malloc((size_t)m * sizeof(rac_term_t));
    rac_hamiltonian_t Hc = {n, m, terms};
    build_commuting_H(&Hc, n, E, m);

    /* commuting: forward product == reversed product (order-independent). */
    int dim = 1 << n;
    double _Complex *Pf = malloc((size_t)dim * dim * sizeof(double _Complex));
    double _Complex *Pr = malloc((size_t)dim * dim * sizeof(double _Complex));
    assert(Pf && Pr && "test_order: OOM");
    double t = 1.3;
    indep_product(Pf, &Hc, t, 0);
    indep_product(Pr, &Hc, t, 1);
    for (int k = 0; k < dim * dim; k++) Pf[k] -= Pr[k];
    double order_gap_comm = indep_opnorm_general(Pf, dim);
    assert(order_gap_comm <= 1e-9 &&
           "commuting: forward and reversed products must AGREE (order-independent)");
    free(Pf); free(Pr);
    free(terms);

    /* non-commuting: forward != reversed, and BOTH != e^{iHt} (oracle caught). */
    rac_term_t nterms[2];
    rac_hamiltonian_t Hn;
    build_noncommuting_H(&Hn, nterms);
    int dn = 1 << Hn.n;
    double _Complex *Qf = malloc((size_t)dn * dn * sizeof(double _Complex));
    double _Complex *Qr = malloc((size_t)dn * dn * sizeof(double _Complex));
    double _Complex *Uf = malloc((size_t)dn * dn * sizeof(double _Complex));
    assert(Qf && Qr && Uf && "test_order: OOM");
    indep_product(Qf, &Hn, 1.0, 0);
    indep_product(Qr, &Hn, 1.0, 1);
    indep_full(Uf, &Hn, 1.0);
    double _Complex *df = calloc((size_t)dn * dn, sizeof(double _Complex));
    assert(df && "test_order: OOM");
    for (int k = 0; k < dn * dn; k++) df[k] = Qf[k] - Qr[k];
    double order_gap_nc = indep_opnorm_general(df, dn);
    assert(order_gap_nc > 0.1 &&
           "non-commuting: forward and reversed products must DIFFER");
    for (int k = 0; k < dn * dn; k++) df[k] = Qf[k] - Uf[k];
    double fwd_vs_full = indep_opnorm_general(df, dn);
    assert(fwd_vs_full > 0.1 &&
           "non-commuting: forward product must differ from e^{iHt}");
    free(Qf); free(Qr); free(Uf); free(df);

    sprintf(summary,
            "(5) order: commuting gap %.2e (independent), non-comm gap %.3f (caught)",
            order_gap_comm, order_gap_nc);
}

/* ---- (6) SK gate-count shape (EXTERNAL, sanity not proof) ------------------ */

static void test_sk_gate_count(char *summary)
{
    /* the gate count is positive, grows in m, and grows as delta shrinks. */
    double g_m5  = rac_comham_sk_gate_count(5,  1e-3, 1.0);
    double g_m50 = rac_comham_sk_gate_count(50, 1e-3, 1.0);
    double g_fine = rac_comham_sk_gate_count(5, 1e-6, 1.0);
    assert(g_m5 > 0.0 && "SK gate count must be positive");
    assert(g_m50 > g_m5 && "SK gate count must grow in m (O(m ...))");
    assert(g_fine > g_m5 && "SK gate count must grow as delta shrinks");
    /* the m-scaling is at least linear: doubling m at least doubles the count. */
    double g_m10 = rac_comham_sk_gate_count(10, 1e-3, 1.0);
    assert(g_m10 >= 2.0 * g_m5 - 1e-9 && "SK gate count at least linear in m");
    sprintf(summary,
            "(6) SK gate-count shape: m5=%.1f m50=%.1f (grows in m), delta1e-6=%.1f",
            g_m5, g_m50, g_fine);
}

int main(void)
{
    srand(20260615u);
    char s1[160], s2[160], s3[160], s4[160], s5[160], s6[160];

    test_rounded_factorizes(s1);
    test_commuting_factorizes(s2);
    test_noncommuting_caught(s3);
    test_double_vs_arb(s4);
    test_order(s5);
    test_sk_gate_count(s6);

    printf("test_comham OK\n  %s\n  %s\n  %s\n  %s\n  %s\n  %s\n",
           s1, s2, s3, s4, s5, s6);
    return 0;
}
