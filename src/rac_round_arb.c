/* rac_round_arb.c — certified (arb/acb) path of thm:transforming-hamiltonian
 * (main.tex:1601). Certifies the two headline conclusions on the ALREADY-ROUNDED
 * output of the double path:
 *   - eq:overall-rounding-term-error: ||hat_h_idx - h_idx|| <= 216 eps^{1/6}, as a
 *     verified arb ball (err) against a bound ball (216 eps^{1/6}); asserts err <=
 *     bound (rigorous).
 *   - eq:exact-commutation: max over overlapping rounded pairs of
 *     ||[hat_h_I, hat_h_J]|| as a verified arb ball (~0).
 *
 * Norms via the FROZEN certified n x n Hermitian op-norm (rac_opnxn_opnorm_herm_arb,
 * nan-free on any spectrum, FINDINGS §C8); the i*[.,.] trick (commutator of
 * Hermitians is anti-Hermitian -> i*[.,.] Hermitian), never the M^dag M closed form.
 * The lift convention matches rac_round_verify.c (union qubits ascending = HIGH..LOW).
 */
#include "rac/rac_round.h"

#include "rac/rac_opnxn.h"

#include <assert.h>
#include <complex.h>
#include <math.h>

/* Replace M by its exact Hermitian part (M + M^dag)/2. M is Hermitian in exact
 * arithmetic, but acb arithmetic (mul, scalar*i) leaves a ~2^{-prec} asymmetry
 * that the RIGOROUS acb_overlaps Hermiticity check (zero-radius inputs) rejects.
 * The Hermitian part still ENCLOSES the true Hermitian value, so the op-norm
 * enclosure stays rigorous. */
static void herm_symmetrize(acb_mat_t M, int dim, slong prec)
{
    acb_t avg;
    acb_init(avg);
    for (int i = 0; i < dim; i++)
        for (int j = i; j < dim; j++) {
            acb_conj(avg, acb_mat_entry(M, j, i));
            acb_add(avg, avg, acb_mat_entry(M, i, j), prec);
            acb_mul_2exp_si(avg, avg, -1);          /* (M_ij + conj(M_ji))/2 */
            acb_set(acb_mat_entry(M, i, j), avg);
            acb_conj(acb_mat_entry(M, j, i), avg);
        }
    acb_clear(avg);
}

/* ||hat_h_idx - h_idx|| as a certified ball; bound = 216 eps^{1/6}. */
void rac_round_term_err_arb(arb_t err, arb_t bound, const rac_rounded_t *out,
                            const rac_hamiltonian_t *H, int idx, double eps,
                            slong prec)
{
    assert(out && H && idx >= 0 && idx < H->m && "round_arb: bad index");
    acb_mat_t D;
    acb_mat_init(D, 4, 4);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex d =
                out->Hhat.terms[idx].h[i * 4 + j] - H->terms[idx].h[i * 4 + j];
            acb_set_d_d(acb_mat_entry(D, i, j), creal(d), cimag(d));
        }
    herm_symmetrize(D, 4, prec);                      /* clamp pinch residue */
    rac_opnxn_opnorm_herm_arb(err, D, prec);          /* ||D|| = max|lambda| */
    arb_set_d(bound, 216.0 * pow(eps, 1.0 / 6.0));
    assert(arb_le(err, bound) &&
           "round_arb: certified ||hat_h - h|| <= 216 eps^{1/6} VIOLATED");
    acb_mat_clear(D);
}

/* lift a 4x4 term on (s,r) into a w-qubit acb operator (dim 2^w), qubits ascending. */
static void lift_term(acb_mat_t out, const int *qubits, int w,
                      const acb_mat_t h, int s, int r)
{
    int ps = -1, pr = -1, dim = 1 << w;
    for (int t = 0; t < w; t++) {
        if (qubits[t] == s) ps = t;
        if (qubits[t] == r) pr = t;
    }
    acb_mat_zero(out);
    for (int row = 0; row < dim; row++)
        for (int col = 0; col < dim; col++) {
            int ok = 1;
            int is = (row >> (w - 1 - ps)) & 1, ir = (row >> (w - 1 - pr)) & 1;
            int js = (col >> (w - 1 - ps)) & 1, jr = (col >> (w - 1 - pr)) & 1;
            for (int t = 0; t < w && ok; t++) {
                if (t == ps || t == pr) continue;
                if (((row >> (w - 1 - t)) & 1) != ((col >> (w - 1 - t)) & 1)) ok = 0;
            }
            if (ok)
                acb_set(acb_mat_entry(out, row, col),
                        acb_mat_entry(h, 2 * is + ir, 2 * js + jr));
        }
}

/* ||[h1,h2]|| over the union of supports as a certified ball (0 if disjoint). */
static void pair_comm_arb(arb_t res, const double _Complex h1[16], int s1, int r1,
                          const double _Complex h2[16], int s2, int r2, slong prec)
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
    if (shared == 0) { arb_zero(res); return; }

    int dim = 1 << w;
    acb_mat_t A1, A2, L1, L2, C, t, iC;
    acb_mat_init(A1, 4, 4); acb_mat_init(A2, 4, 4);
    acb_mat_init(L1, dim, dim); acb_mat_init(L2, dim, dim);
    acb_mat_init(C, dim, dim); acb_mat_init(t, dim, dim); acb_mat_init(iC, dim, dim);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            acb_set_d_d(acb_mat_entry(A1, i, j), creal(h1[i * 4 + j]),
                        cimag(h1[i * 4 + j]));
            acb_set_d_d(acb_mat_entry(A2, i, j), creal(h2[i * 4 + j]),
                        cimag(h2[i * 4 + j]));
        }
    lift_term(L1, qubits, w, A1, s1, r1);
    lift_term(L2, qubits, w, A2, s2, r2);
    acb_mat_mul(C, L1, L2, prec);
    acb_mat_mul(t, L2, L1, prec);
    acb_mat_sub(C, C, t, prec);
    acb_t iu; acb_init(iu); acb_onei(iu);
    acb_mat_scalar_mul_acb(iC, C, iu, prec);
    herm_symmetrize(iC, dim, prec);             /* clamp acb_mat_mul asymmetry */
    rac_opnxn_opnorm_herm_arb(res, iC, prec);
    acb_clear(iu);
    acb_mat_clear(A1); acb_mat_clear(A2);
    acb_mat_clear(L1); acb_mat_clear(L2);
    acb_mat_clear(C); acb_mat_clear(t); acb_mat_clear(iC);
}

void rac_round_max_pair_comm_arb(arb_t res, const rac_hamiltonian_t *Hhat,
                                 slong prec)
{
    arb_t c;
    arb_init(c);
    arb_zero(res);
    for (int a = 0; a < Hhat->m; a++)
        for (int b = a + 1; b < Hhat->m; b++) {
            pair_comm_arb(c, Hhat->terms[a].h, Hhat->terms[a].s, Hhat->terms[a].r,
                          Hhat->terms[b].h, Hhat->terms[b].s, Hhat->terms[b].r, prec);
            if (arb_gt(c, res)) arb_set(res, c);   /* max by midpoint */
        }
    arb_clear(c);
}
