/* bench_round.c — full-pipeline rac_round_hamiltonian_d scaling in m (bead
 * rac-3md.7; CLAUDE.md Law 4: performance is a first-class audition gate).
 * rac_round_hamiltonian_d (src/rac_round.c) is THE HEADLINE
 * (thm:transforming-hamiltonian, main.tex:1601): per term it runs STEP A/B
 * (snapping), STEP C (pivot selection), STEP D (global pinch), then verifies
 * via rac_round_max_pair_comm_d (8x8 lifts for the one-shared-qubit pairs). The
 * paper states the running time is classical deterministic O(m)
 * (main.tex:1620), so its ns/op should grow approximately LINEARLY in m. This
 * bench is the rac analogue of the sibling's per-driver hot-path ranking
 * (../almost-idempotent-channels/bench/bench_contraction.c): one BENCH line per
 * size, plus an auxiliary canary line so the bench doubles as a budget check.
 *
 * THE FAMILY (a path/chain graph). On n qubits the chain has edges
 * (0,1),(1,2),...,(n-2,n-1), so m = n-1 and each interior qubit has degree 2,
 * exterior qubits degree 1 — the minimal connected overlap graph, where
 * consecutive terms share exactly ONE qubit (the case that costs an 8x8 lift in
 * rac_round_max_pair_comm_d). Sizes n in {4,8,16,32,64} -> m in {3,7,15,31,63}.
 *
 * IN-HYPOTHESIS CONSTRUCTION (mirrors tests/test_round.c build_random_H, the
 * exemplar). STEP 1 exactly-commuting base: one random 2x2 unitary U_q per
 * qubit; each edge (s,r) is diagonal in U_s (x) U_r, so terms sharing qubit q
 * are both diagonal in U_q on the shared factor -> commute EXACTLY. STEP 2 a
 * small unit-norm Hermitian perturbation delta*P per edge. STEP 3
 * measure-and-rescale: measure the ACTUAL max pairwise commutator (the 8x8 lift
 * for adjacent terms); if > eps, shrink delta and retry, until c_max <= eps.
 * This GUARANTEES the theorem hypothesis ||[h_I,h_J]|| <= eps (CLAUDE.md Rule
 * 4) at a small FIXED eps = 1e-3.
 *
 * THE CANARY (CLAUDE.md Law 3, the bound is the spec). After each warm-up run
 * we print one line reporting the realized max_term_err and max_pair_comm and
 * ASSERT max_term_err <= 216 eps^{1/6} (eq:overall-rounding-term-error,
 * main.tex:1620) and max_pair_comm ~ 0 (eq:exact-commutation) — so the bench
 * fails loud if a size silently drifts out of hypothesis. eps is FIXED so the
 * bound 216 eps^{1/6} is the same constant across sizes; only m varies.
 *
 * Output: one greppable BENCH round_m{N} line per size (concrete numbers, no
 * adjectives, CLAUDE.md Rule 12) plus one CANARY round_m{N} line. The measured
 * body frees its output via rac_rounded_clear so the per-op cost includes the
 * full allocate+round+verify+free cycle the caller pays.
 */
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "rac/rac_opnxn.h"
#include "rac/rac_round.h"

#include "rac_bench.h"

/* uniform random in [-1,1]. */
static double frand(void) { return 2.0 * ((double) rand() / RAND_MAX) - 1.0; }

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

/* scale a 4x4 Hermitian so ||h|| <= 1 (divide by op-norm if > 1). */
static void unit_norm16(double _Complex h[16])
{
    double nrm = opnorm4(h);
    if (nrm > 1.0)
        for (int k = 0; k < 16; k++) h[k] /= nrm;
}

/* a random 2x2 unitary = eigenvectors of a random 2x2 Hermitian (columns are
 * the eigenvectors); closed form (mirrors tests/test_round.c rand_unitary2). */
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

/* M = (Us (x) Ur) diag(d0..d3) (Us (x) Ur)^dag, 4x4 over |i_s i_r>. */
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

/* ||[h1@(s,_), h2@(s,_)]|| for two ADJACENT chain terms sharing the LOW qubit s
 * of h1 = h1's r and HIGH qubit of h2 = h2's s (chain: term e on (e,e+1)). They
 * share exactly one qubit; lift both to the shared 3-qubit (8x8) space and take
 * the commutator op-norm. The shared qubit is r1 == s2 (the chain middle). */
static double adj_comm(const double _Complex h1[16], const double _Complex h2[16])
{
    /* qubits ordered HIGH..LOW: q0 = s1, q1 = (r1 == s2) shared, q2 = r2.
     * h1 acts on (q0,q1), h2 on (q1,q2). dim = 8. */
    const int dim = 8;
    double _Complex L1[64] = {0}, L2[64] = {0}, iC[64];
    for (int row = 0; row < dim; row++)
        for (int col = 0; col < dim; col++) {
            int r0 = (row >> 2) & 1, r1 = (row >> 1) & 1, r2 = row & 1;
            int c0 = (col >> 2) & 1, c1 = (col >> 1) & 1, c2 = col & 1;
            /* h1 on (q0,q1), identity on q2 */
            if (r2 == c2)
                L1[row * dim + col] = h1[(2 * r0 + r1) * 4 + (2 * c0 + c1)];
            /* h2 on (q1,q2), identity on q0 */
            if (r0 == c0)
                L2[row * dim + col] = h2[(2 * r1 + r2) * 4 + (2 * c1 + c2)];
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
    return rac_opnxn_opnorm_herm_d(iC, dim);
}

/* max pairwise commutator over a chain Hamiltonian: only consecutive terms
 * overlap (share one qubit); all others are disjoint -> commute exactly. */
static double chain_max_comm(const rac_hamiltonian_t *H)
{
    double mx = 0.0;
    for (int e = 0; e + 1 < H->m; e++) {
        double c = adj_comm(H->terms[e].h, H->terms[e + 1].h);
        if (c > mx) mx = c;
    }
    return mx;
}

/* Build an in-hypothesis chain Hamiltonian on n qubits (m = n-1). Returns the
 * realized input max pairwise commutator (asserted <= eps by the caller). */
static double build_chain_H(rac_hamiltonian_t *H, int n, double eps)
{
    int m = n - 1;
    H->n = n; H->m = m;
    double _Complex *U = malloc((size_t) n * 4 * sizeof(double _Complex));
    double _Complex *h0 = malloc((size_t) m * 16 * sizeof(double _Complex));
    double _Complex *P = malloc((size_t) m * 16 * sizeof(double _Complex));
    assert(U && h0 && P && "bench_round: OOM");
    for (int q = 0; q < n; q++) rand_unitary2(&U[q * 4]);

    for (int e = 0; e < m; e++) {
        int s = e, r = e + 1;          /* chain edge (e, e+1) */
        double d[4];
        for (int k = 0; k < 4; k++) d[k] = frand();
        conj_diag4(&h0[e * 16], &U[s * 4], &U[r * 4], d);
        unit_norm16(&h0[e * 16]);
        double _Complex Pe[16];
        for (int i = 0; i < 4; i++) {
            Pe[i * 4 + i] = frand();
            for (int j = i + 1; j < 4; j++) {
                double _Complex z = frand() + frand() * I;
                Pe[i * 4 + j] = z; Pe[j * 4 + i] = conj(z);
            }
        }
        unit_norm16(Pe);
        for (int k = 0; k < 16; k++) P[e * 16 + k] = Pe[k];
        H->terms[e].s = s; H->terms[e].r = r;
    }

    double delta = eps / 8.0, cmax = 0.0;
    for (int iter = 0; iter < 60; iter++) {
        for (int e = 0; e < m; e++) {
            for (int k = 0; k < 16; k++)
                H->terms[e].h[k] = h0[e * 16 + k] + delta * P[e * 16 + k];
            unit_norm16(H->terms[e].h);
        }
        cmax = chain_max_comm(H);
        if (cmax <= eps) break;
        delta *= (eps / cmax) * 0.95;
    }
    free(P); free(h0); free(U);
    return cmax;
}

int main(void)
{
    srand(20260615u);
    const double eps = 1e-3;                 /* small FIXED eps: bound is constant */
    const double bound = 216.0 * pow(eps, 1.0 / 6.0);
    const int ns[5] = {4, 8, 16, 32, 64};
    /* iteration counts shrink with m so total wall stays bounded across sizes. */
    const long iters[5] = {20000, 10000, 4000, 1500, 500};

    for (int si = 0; si < 5; si++) {
        int n = ns[si];
        long it = iters[si];
        rac_term_t *terms = malloc((size_t) (n - 1) * sizeof(rac_term_t));
        rac_hamiltonian_t H = {n, n - 1, terms};
        double cin = build_chain_H(&H, n, eps);
        assert(cin <= eps + 1e-12 &&
               "bench_round: input must satisfy ||[h_I,h_J]|| <= eps (Rule 4)");

        /* Warm up once AND capture the canary (realized error + commutation). */
        rac_rounded_t warm = {0};
        rac_round_hamiltonian_d(&warm, &H, eps);
        double mte = warm.max_term_err, mpc = warm.max_pair_comm;
        rac_rounded_clear(&warm);

        /* CANARY (the bound is the spec). max_term_err <= 216 eps^{1/6}, the
         * rounded terms commute exactly -> the run stays in-hypothesis. */
        assert(mte <= bound + 1e-9 &&
               "bench_round: max_term_err <= 216 eps^{1/6} (eq:overall-rounding-term-error)");
        assert(mpc <= 1e-10 &&
               "bench_round: rounded terms commute exactly (eq:exact-commutation)");
        printf("CANARY round_m%d eps=%.0e max_term_err=%.3e bound=%.2f "
               "max_pair_comm=%.2e\n", n - 1, eps, mte, bound, mpc);

        /* Measure the full pipeline: allocate+round+verify+free per op. */
        char name[32];
        snprintf(name, sizeof name, "round_m%d", n - 1);
        rac_rounded_t out = {0};
        RAC_BENCH(name, it,
                  (rac_round_hamiltonian_d(&out, &H, eps),
                   rac_rounded_clear(&out)));

        free(terms);
    }
    return 0;
}
