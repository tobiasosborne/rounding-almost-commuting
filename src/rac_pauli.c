/* rac_pauli.c — double-path Pauli basis, single-qubit coefficient extraction,
 * and the 2-qubit LOCAL Pauli decomposition (rac-bsi.2). Realizes the Pauli
 * matrices (main.tex:1078-1081), fact:pauli-properties (main.tex:1084-1094), and
 * algebra-fact-pauli-decomposition (main.tex:1437-1467). The arb (certified)
 * path lives in rac_pauli_arb.c so each file stays under the ~200 LOC limit
 * (CLAUDE.md Rule 10).
 *
 * THE 1/2 (paper/FINDINGS.md §B1, LOAD-BEARING). Tr[sigma^a sigma^b] = 2 delta_ab,
 * so the Pauli coefficient is c_a = (1/2) Tr[sigma^a A] (NOT Tr[sigma^a A]; the
 * printed expansion at main.tex:1092 drops the 1/2 and reconstructs 2A). Every
 * extraction below multiplies by 1/2; the local decomposition inherits it via
 * A_s^(a) = (1/2) Tr_r[(I (x) sigma^a) h] (main.tex:1457).
 *
 * STORAGE (rac.h, rac_pauli.h). 2x2 row-major [A00,A01,A10,A11]; 4x4 two-qubit
 * h[16] row-major in the |i_s i_r> basis, row = 2*i_s + i_r, col = 2*j_s + j_r,
 * qubit s = HIGH bit (first tensor factor). The index algebra of the partial
 * trace is derived in rac_pauli.h and re-stated at decompose() below.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): assert 0 <= a <= 3 in the accessor. The
 * decomposition is exact linear algebra (no spectral branch); the lemma holds for
 * general linear h (main.tex:1438), so no Hermiticity precondition is imposed.
 */
#include "rac/rac_pauli.h"

#include <assert.h>
#include <complex.h>

/* The four Paulis, row-major (main.tex:1080-1081). Indexed by a = 0..3. */
static const double _Complex RAC_PAULI[4][4] = {
    {1, 0, 0, 1},          /* sigma^(0) = I */
    {0, 1, 1, 0},          /* sigma^(1) = X */
    {0, -1.0 * I, 1.0 * I, 0}, /* sigma^(2) = Y */
    {1, 0, 0, -1},         /* sigma^(3) = Z */
};

void rac_pauli_d(double _Complex out[4], int a)
{
    assert(a >= 0 && a <= 3 && "rac_pauli_d: a out of range 0..3");
    for (int k = 0; k < 4; k++) out[k] = RAC_PAULI[a][k];
}

double _Complex rac_pauli_coeff_d(const double _Complex A[4], int a)
{
    assert(a >= 0 && a <= 3 && "rac_pauli_coeff_d: a out of range 0..3");
    const double _Complex *P = RAC_PAULI[a];
    /* Tr[P A] = sum_{i,k} P_{ik} A_{ki}, row-major 2x2 (P[i*2+k], A[k*2+i]). */
    double _Complex tr = P[0] * A[0] + P[1] * A[2]   /* P_00 A_00 + P_01 A_10 */
                       + P[2] * A[1] + P[3] * A[3];  /* P_10 A_01 + P_11 A_11 */
    return 0.5 * tr; /* the 1/2 (FINDINGS §B1): c_a = (1/2) Tr[sigma^a A]. */
}

void rac_pauli_expand_d(double _Complex A[4], const double _Complex c[4])
{
    for (int k = 0; k < 4; k++) A[k] = 0.0;
    for (int a = 0; a < 4; a++) {
        const double _Complex *P = RAC_PAULI[a];
        for (int k = 0; k < 4; k++) A[k] += c[a] * P[k];
    }
}

/* h[16] entry accessor: <i_s i_r| h |j_s j_r> = h[(2*i_s + i_r)*4 + (2*j_s + j_r)]. */
static inline double _Complex hget(const double _Complex h[16], int is, int ir,
                                   int js, int jr)
{
    return h[(2 * is + ir) * 4 + (2 * js + jr)];
}

void rac_local_pauli_decompose_d(double _Complex As[4][4],
                                 const double _Complex h[16])
{
    /* algebra-fact-pauli-decomposition (main.tex:1457):
     *   (A_s^(a))_{i_s j_s} = (1/2) sum_{k_r,l_r} (sigma^a)_{k_r l_r}
     *                                * <i_s l_r| h |j_s k_r>
     * (the I_s (x) sigma^a factor fixes the s bra-index to i_s and contracts
     *  sigma^a against the r-indices; Tr_r identifies the outgoing/incoming r). */
    for (int a = 0; a < 4; a++) {
        const double _Complex *P = RAC_PAULI[a];
        for (int is = 0; is < 2; is++) {
            for (int js = 0; js < 2; js++) {
                double _Complex acc = 0.0;
                for (int kr = 0; kr < 2; kr++) {
                    for (int lr = 0; lr < 2; lr++) {
                        /* (sigma^a)_{kr lr} = P[kr*2 + lr]. */
                        acc += P[kr * 2 + lr] * hget(h, is, lr, js, kr);
                    }
                }
                As[a][is * 2 + js] = 0.5 * acc; /* the 1/2 (FINDINGS §B1). */
            }
        }
    }
}

void rac_local_pauli_recompose_d(double _Complex h[16],
                                 double _Complex As[4][4])
{
    /* h_{(i_s i_r),(j_s j_r)} = sum_a (A_s^(a))_{i_s j_s} (sigma^a)_{i_r j_r}
     * (eqn:local-pauli-decomposition, main.tex:1440). */
    for (int is = 0; is < 2; is++) {
        for (int ir = 0; ir < 2; ir++) {
            for (int js = 0; js < 2; js++) {
                for (int jr = 0; jr < 2; jr++) {
                    double _Complex acc = 0.0;
                    for (int a = 0; a < 4; a++) {
                        acc += As[a][is * 2 + js] * RAC_PAULI[a][ir * 2 + jr];
                    }
                    h[(2 * is + ir) * 4 + (2 * js + jr)] = acc;
                }
            }
        }
    }
}
