/* rac_partition_transfer.c — the O(n) CHAIN TRANSFER-MATRIX exact-Z routine for an
 * EXACTLY COMMUTING 1D OPEN-CHAIN 2-local qubit Hamiltonian Hhat (rac_partition.h).
 * bead rac-gf8.7 (M7 of the condensed-matter comparison study, epic rac-gf8). This
 * is the LINEAR-TIME partition-function payoff of the rounding for 1D systems: it
 * computes Z(beta) = Tr[e^{-beta Hhat}] with NO 2^n dense matrix -- per-bond 4x4
 * exponentials chained through a 2x2 transfer environment -- so it scales linearly
 * in n, past the dense cap (n <= 4) the M5/M6 paths are bounded by.
 *
 * GROUND TRUTH (main.tex:1614, eq:exact-commutation): the rounded terms satisfy
 *   [hat_h_I, hat_h_J] = 0,
 * so the matrix exponential FACTORISES into a product of the per-term exponentials
 * (the SAME identity lem:com-ham-fast uses, main.tex:1967-1968, VERBATIM:
 *   "e^{iHt} = e^{i sum_i h_i t} = prod_i e^{i h_i t}"):
 *   e^{-beta Hhat} = prod_e e^{-beta hat_h_e}  (beta in place of -it),
 * hence
 *   Z(beta) = Tr[ e^{-beta hat_h_{01}} e^{-beta hat_h_{12}} ... e^{-beta hat_h_{n-2,n-1}} ].
 * On a 1D OPEN CHAIN each factor M_e = e^{-beta hat_h_e} is a 4x4 operator on the
 * ADJACENT pair (e, e+1) (identity elsewhere), so this trace is a 1D MATRIX-PRODUCT-
 * OPERATOR contraction with the SHARED qubit as the bond index (dimension 2):
 * contract a 2x2 environment Env along the chain, then close the trace. This is the
 * classical transfer-matrix reduction the rounding buys for chains (Pfeuty 1970;
 * Sachdev, "Quantum Phase Transitions"; cf. main.tex:1953, reduction to classical
 * Gibbs of hwang2025). Crucially it works for ANY exactly-commuting chain, NOT only
 * computational-basis-diagonal ones (the rounded TFIM bonds are e.g.
 * -ZZ - cX_s, which commute across the chain but are NOT product-diagonal).
 *
 * THE CONTRACTION (validated to ~1e-16 against the dense product, see the test).
 * Index M_e[(i_e i_{e+1}), (j_e j_{e+1})] with i = bra, j = ket (row, col). Starting
 * Env = I_2 on qubit 0, each bond updates the 2x2 environment on the frontier qubit:
 *   Env'[a'][b'] = sum_{a,b} Env[a][b] * M_e[(a, a'), (b, b')],
 * (a,a' = bra/ket on qubit e; a',b' = bra/ket on qubit e+1), then Z = sum_a Env[a][a].
 *
 * OVERFLOW-SAFETY (the SAME lambda_min-shift spirit as the dense path). Per bond,
 * shift hat_h_e by its minimum eigenvalue lmin_e (M_e <- e^{-beta(hat_h_e - lmin_e I)},
 * eigenvalues in (0,1], no overflow) and accumulate S += lmin_e; renormalise Env to
 * max-magnitude 1 after each bond, tracking a running log-scale. Final
 *   ln Z = logscale + ln(sum_a Env[a][a]) - beta * S,   Z = exp(ln Z).
 *
 * REUSE (Law 2). The per-bond exponential is e^{-beta hat_h_e} = U diag(e^{-beta lam}) U^dag
 * via LAPACKE_zheev('V') (diagonalise + exponentiate eigenvalues; NEVER a hand-rolled
 * expm -- the same move rac_gibbs_state_d makes). The commutation precondition is the
 * SAME 8x8-lift oracle the rounding API uses (rac_round_max_pair_comm_d,
 * eq:exact-commutation). The dense rac_partition_Z_d (M5) and joint-basis
 * rac_partition_commuting_d (M6) are the INDEPENDENT cross-checks (agree ~1e-10).
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): ASSERTS the input is a 1D chain (m == n-1, each
 * term on consecutive (i,i+1), every bond present exactly once), commutation
 * (max ||[hat_h_I,hat_h_J]|| < 1e-10 -- otherwise the prod-of-exp factorisation is
 * INVALID and Z would be silently wrong), beta > 0, n >= 1, and Z > 0. NOT
 * n<=4-capped: the contraction is O(n) and never builds the 2^n matrix.
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_partition.h"
#include "rac/rac_opnxn.h"
#include "rac/rac_round.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <lapacke.h>

/* ||[h_e, h_f]|| for two ADJACENT chain bonds h_e on (e,e+1) and h_f on (e+1,e+2),
 * lifted to the 3-qubit union {e,e+1,e+2} (8x8): qubit e = HIGH bit. On a chain
 * the ONLY non-disjoint pairs are consecutive bonds, so checking these is an O(n)
 * commutation verification (vs the O(m^2) all-pairs rac_round_max_pair_comm_d). The
 * commutator of Hermitians is anti-Hermitian, so i*[.,.] is Hermitian and its
 * op-norm is via rac_opnxn_opnorm_herm_d (the i*C trick used throughout). */
static double adjacent_bond_comm(const double _Complex he[16],
                                 const double _Complex hf[16])
{
    double _Complex Le[64] = {0}, Lf[64] = {0}, iC[64];
    /* h_e on (q0=e, q1=e+1) of the 3-qubit union; identity on q2 = e+2. */
    for (int row = 0; row < 8; row++)
        for (int col = 0; col < 8; col++) {
            int i0 = (row >> 2) & 1, i1 = (row >> 1) & 1, i2 = row & 1;
            int j0 = (col >> 2) & 1, j1 = (col >> 1) & 1, j2 = col & 1;
            if (i2 == j2)
                Le[row * 8 + col] = he[(2 * i0 + i1) * 4 + (2 * j0 + j1)];
        }
    /* h_f on (q1=e+1, q2=e+2); identity on q0 = e. */
    for (int row = 0; row < 8; row++)
        for (int col = 0; col < 8; col++) {
            int i0 = (row >> 2) & 1, i1 = (row >> 1) & 1, i2 = row & 1;
            int j0 = (col >> 2) & 1, j1 = (col >> 1) & 1, j2 = col & 1;
            if (i0 == j0)
                Lf[row * 8 + col] = hf[(2 * i1 + i2) * 4 + (2 * j1 + j2)];
        }
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++) {
            double _Complex ef = 0, fe = 0;
            for (int k = 0; k < 8; k++) {
                ef += Le[i * 8 + k] * Lf[k * 8 + j];
                fe += Lf[i * 8 + k] * Le[k * 8 + j];
            }
            iC[i * 8 + j] = I * (ef - fe);
        }
    return rac_opnxn_opnorm_herm_d(iC, 8);
}

/* M_e = e^{-beta (h - lmin I)} for a 4x4 Hermitian h: diagonalise h = U diag(w) U^dag
 * (zheev('V'), Law 2 -- never a hand-rolled expm), shift by w[0] (ascending), and
 * exponentiate. Returns lmin = w[0]; fills out (4x4 row-major) with eigenvalues in
 * (0,1] (overflow-safe). */
static double bond_exp_shifted(double _Complex out[16], const double _Complex h[16],
                               double beta)
{
    double _Complex A[16];
    memcpy(A, h, sizeof A);
    double w[4];
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'U', 4, A, 4, w);
    assert(info == 0 && "rac_partition_transfer: bond zheev('V') failed");
    double lmin = w[0];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < 4; k++)
                acc += A[i * 4 + k] * exp(-beta * (w[k] - lmin)) * conj(A[j * 4 + k]);
            out[i * 4 + j] = acc;
        }
    return lmin;
}

double rac_partition_transfer_d(const rac_hamiltonian_t *Hhat, double beta)
{
    assert(Hhat != NULL && "rac_partition_transfer: null argument");
    assert(beta > 0.0 && "rac_partition_transfer: beta > 0 (partition function)");
    int n = Hhat->n, m = Hhat->m;
    assert(n >= 1 && "rac_partition_transfer: n >= 1");

    /* CHAIN STRUCTURE (Rule 4): exactly the n-1 consecutive bonds (i,i+1), each once.
     * bond[i] = index of the term on (i,i+1); all must be filled, none duplicated. */
    assert(m == n - 1 && "rac_partition_transfer: a 1D chain has m == n-1 bonds");
    int *bond = malloc((size_t)(n > 1 ? n - 1 : 1) * sizeof(int));
    assert(bond != NULL && "rac_partition_transfer: allocation failed");
    for (int i = 0; i < n - 1; i++) bond[i] = -1;
    for (int e = 0; e < m; e++) {
        int s = Hhat->terms[e].s, r = Hhat->terms[e].r;
        assert(r == s + 1 && 0 <= s && r < n &&
               "rac_partition_transfer: each term must be a consecutive bond (i,i+1)");
        assert(bond[s] == -1 && "rac_partition_transfer: duplicate bond");
        bond[s] = e;
    }
    for (int i = 0; i < n - 1; i++)
        assert(bond[i] >= 0 && "rac_partition_transfer: missing bond (i,i+1)");

    if (n == 1) { free(bond); return 2.0; }   /* no bonds: Tr I_2 = 2 */

    /* COMMUTATION precondition (Rule 4). A non-commuting input makes
     * prod_e e^{-beta h_e} != e^{-beta sum h_e}, so Z would be silently wrong --
     * abort loudly. On a chain ONLY consecutive bonds overlap (all other pairs are
     * disjoint => commute trivially), so we check the O(n) ADJACENT pairs here (not
     * the O(m^2) all-pairs rac_round_max_pair_comm_d), keeping the routine O(n).
     * Cross-checked: on the rounded chains the two agree to ~1e-16 (the test). */
    for (int e = 0; e + 1 < m; e++) {
        double c = adjacent_bond_comm(Hhat->terms[bond[e]].h,
                                      Hhat->terms[bond[e + 1]].h);
        assert(c < 1e-10 &&
               "rac_partition_transfer: input must commute exactly "
               "(max ||[hat_h_e, hat_h_{e+1}]|| < 1e-10)");
    }

    /* O(n) MPO contraction of Z = Tr[ prod_e M_e ], M_e = e^{-beta hat_h_e} on the
     * adjacent pair (e,e+1). Env is a 2x2 on the frontier qubit; per bond shift by
     * lmin_e (overflow-safe) and renormalise Env to max 1 (running log-scale). */
    double _Complex Env[4] = {1, 0, 0, 1};    /* I_2, row-major [a*2+b] */
    double logscale = 0.0, Sshift = 0.0;
    for (int e = 0; e < m; e++) {
        double _Complex M[16];
        Sshift += bond_exp_shifted(M, Hhat->terms[bond[e]].h, beta);
        /* Env'[a'][b'] = sum_{a,b} Env[a][b] M[(a a'),(b b')]. */
        double _Complex NE[4] = {0, 0, 0, 0};
        for (int ap = 0; ap < 2; ap++)
            for (int bp = 0; bp < 2; bp++) {
                double _Complex acc = 0;
                for (int a = 0; a < 2; a++)
                    for (int b = 0; b < 2; b++)
                        acc += Env[a * 2 + b] * M[(2 * a + ap) * 4 + (2 * b + bp)];
                NE[ap * 2 + bp] = acc;
            }
        double mx = 0.0;
        for (int k = 0; k < 4; k++) { double v = cabs(NE[k]); if (v > mx) mx = v; }
        assert(mx > 0.0 && "rac_partition_transfer: transfer environment vanished");
        for (int k = 0; k < 4; k++) Env[k] = NE[k] / mx;
        logscale += log(mx);
    }

    /* close the trace: Z = sum_a Env[a][a] (the diagonal of the frontier 2x2). The
     * environment is the partial trace closure; its diagonal sum is real up to noise. */
    double trace = creal(Env[0] + Env[3]);
    assert(trace > 0.0 && "rac_partition_transfer: closed trace must be positive");
    double lnZ = logscale + log(trace) - beta * Sshift;
    double Z = exp(lnZ);
    assert(Z > 0.0 && "rac_partition_transfer: Z must be positive");
    free(bond);
    return Z;
}
