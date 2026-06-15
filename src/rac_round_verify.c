/* rac_round_verify.c — exact-commutation verification for the rounded Hamiltonian
 * (eq:exact-commutation, main.tex:1615). For every pair of rounded terms, compute
 * ||[hat_h_I, hat_h_J]|| over the UNION of their supports:
 *   - disjoint support  -> exactly 0 (skip, no lift);
 *   - share one qubit   -> lift both to 8x8 on the 3-qubit union;
 *   - same pair (s,r)   -> 4x4 directly.
 * The headline guarantees the max is EXACTLY 0; the test certifies <= ~1e-10.
 *
 * The lift places the union's qubits in ASCENDING order (lowest index = HIGH bit),
 * matching rac.h / rac_comm_propagates.h's |i_s i_r ...> convention. ||[.,.]|| is
 * computed as max|lambda(i*[.,.])| via the FROZEN n x n Hermitian op-norm
 * (rac_opnxn_opnorm_herm_d) — the same i*C trick used throughout (never the
 * M^dag M closed form, FINDINGS §C8).
 *
 * Runtime is O(m^2) pairs each at most 16x16; the paper's O(m) claim is about the
 * CONSTRUCTION, not this verification cross-check.
 */
#include "rac/rac_round.h"

#include "rac/rac_opnxn.h"

#include <complex.h>
#include <stdlib.h>

/* lift a 4x4 term on support (s,r) into a w-qubit operator (dim = 2^w) over the
 * qubits in `qubits[]` (qubits[0] = HIGH bit). Identity on the unaffected qubits. */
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
                if (((row >> (w - 1 - t)) & 1) != ((col >> (w - 1 - t)) & 1)) ok = 0;
            }
            out[row * dim + col] =
                ok ? h[(2 * is + ir) * 4 + (2 * js + jr)] : 0.0;
        }
}

/* ||[term1, term2]|| over the union of their supports (0 if disjoint). */
static double pair_comm(const double _Complex h1[16], int s1, int r1,
                        const double _Complex h2[16], int s2, int r2)
{
    int qubits[4], w = 0;
    int cand[4] = {s1, r1, s2, r2};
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

double rac_round_max_pair_comm_d(const rac_hamiltonian_t *Hhat)
{
    double mx = 0.0;
    for (int a = 0; a < Hhat->m; a++)
        for (int b = a + 1; b < Hhat->m; b++) {
            double c = pair_comm(Hhat->terms[a].h, Hhat->terms[a].s,
                                 Hhat->terms[a].r, Hhat->terms[b].h,
                                 Hhat->terms[b].s, Hhat->terms[b].r);
            if (c > mx) mx = c;
        }
    return mx;
}
