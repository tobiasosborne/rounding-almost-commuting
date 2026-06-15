/* test_comm_propagates.c — cross-checks for thm:comm-propagates-down
 * (main.tex:1534), the local-to-global theorem that pushes a 2-qubit commutator
 * bound down onto every 2x2 Pauli-component commutator. Written BEFORE the impl
 * (TDD, CLAUDE.md Rule 7). Every assertion checks a VALUE or the paper
 * (in)equality, never "no crash" (Rule 5).
 *
 * GROUND TRUTH (verbatim, main.tex:1536-1541, with the §D1 H/h case slip noted in
 * paper/FINDINGS.md — "H_{s,r}" and "h_{s,r}" are the SAME object):
 *   "Let h_{s,r} and h_{s,q} be two 2-qubit linear operators on a shared qubit
 *    with index s. ... h_{s,r} = sum_alpha A_s^(alpha) (x) sigma_r^(alpha),
 *    h_{s,q} = sum_beta B_s^(beta) (x) sigma_q^(beta). Then, if
 *    ||[h_{s,r}, h_{s,q}]|| <= eps, for some eps >= 0, this implies that
 *    ||[A_s^(alpha), B_s^(beta)]|| <= eps, for all alpha, beta."
 * PROOF (main.tex:1543-1566): lift to 3 qubits (s,r,q) with identities on the
 * unaffected qubit; then
 *   [h_{s,r}, h_{s,q}] = sum_{alpha,beta} [A^(alpha), B^(beta)] (x)
 *                                          (sigma_r^(alpha) (x) sigma_q^(beta)),
 * the 16 {sigma_r^(alpha) (x) sigma_q^(beta)} are pairwise-orthogonal Hermitian
 * binary observables on H_r (x) H_q (d_2 = 4); lem:opnorm-orthog-components then
 * gives ||[A^(alpha), B^(beta)]|| <= ||[h_{s,r}, h_{s,q}]|| <= eps.
 *
 * STORAGE (rac.h, row-major). 2x2 = length-4 [.,.,.,.]; 4x4 = length-16 over
 * |i_s i_r> (s = high bit); 8x8 = length-64 over |i_s i_r i_q>, index
 * (4 i_s + 2 i_r + i_q), so qubit s = HIGH-order bits, r = MIDDLE, q = LOW. The
 * lift places I_q on the LOW slot for h_{s,r} and I_r on the MIDDLE slot for
 * h_{s,q} — the ORDERING is load-bearing (a swapped r/q lift breaks check 1).
 *
 * STRONGEST CHECKS (Rule 6), the cross-check list mandated for this leaf:
 *  (1) PROOF IDENTITY: the lifted 8x8 commutator C = [h_{s,r}_up, h_{s,q}_up]
 *      (formed by 8x8 matmul in the impl) equals the RHS built INDEPENDENTLY from
 *      the 2x2 component commutators and the Pauli Kron products,
 *        sum_{alpha,beta} [A^(alpha),B^(beta)] (x) (sigma_r^(alpha) (x) sigma_q^(beta)),
 *      to ~1e-12. This validates the lift + tensor ordering.
 *  (2) BOUND CERTIFICATION at the boundary: on random / adversarial Hermitian
 *      pairs, ||[A^(alpha),B^(beta)]|| <= ||C|| for ALL 16 (alpha,beta), and the
 *      empirical max ratio over many trials is <= 1 (the paper's constant is not
 *      beaten).
 *  (3) eps = 0: commuting h_{s,r}, h_{s,q} (disjoint support / function of one
 *      operator) -> all 16 component commutators ~0.
 *  (4) TIGHTNESS: a single-component pair where ||[A^(alpha),B^(beta)]||
 *      approaches ||C|| (the bound is achieved, so 1/1 is the best constant).
 *  (5) DOUBLE vs ARB@prec=53: ||C|| via the arb path certifies the double value,
 *      and all 16 bounds are certified (the ||C|| ball provably >= each
 *      ||[A,B]|| ball).
 *
 * MUTATION (proven to bite in the report): SWAP the r,q slots in the lift (place
 * I on the LOW slot of h_{s,q} and sigma on the MIDDLE) -> the proof identity (1)
 * breaks RED; restore -> GREEN. Also: claim ||[A,B]|| <= ||C||/4 (too tight) -> a
 * boundary pair violates -> RED.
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

#include "rac/rac_comm_propagates.h"
#include "rac/rac_opnxn.h"
#include "rac/rac_pauli.h"
#include "rac/rac_qubit2x2.h"

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random 4x4 Hermitian, row-major H[i*4+j], H[j*4+i] = conj(H[i*4+j]). */
static void rand_herm16(double _Complex H[16])
{
    for (int i = 0; i < 4; i++) {
        H[i * 4 + i] = frand();
        for (int j = i + 1; j < 4; j++) {
            double _Complex z = frand() + frand() * I;
            H[i * 4 + j] = z;
            H[j * 4 + i] = conj(z);
        }
    }
}

/* tensor product P (x) Q of an (a x a) and a (b x b) row-major buffer into an
 * (ab x ab) row-major H: H[(b i_p + i_q)*ab + (b j_p + j_q)] = P_{ip jp} Q_{iq jq}. */
static void kron(double _Complex *H, const double _Complex *P, int a,
                 const double _Complex *Q, int b)
{
    int ab = a * b;
    for (int ip = 0; ip < a; ip++)
        for (int iq = 0; iq < b; iq++)
            for (int jp = 0; jp < a; jp++)
                for (int jq = 0; jq < b; jq++)
                    H[(b * ip + iq) * ab + (b * jp + jq)] =
                        P[ip * a + jp] * Q[iq * b + jq];
}

/* build an n x n acb_mat_t (exact, zero-radius) from a row-major double buffer. */
static void d_to_acb_mat(acb_mat_t out, const double _Complex *H, int n)
{
    acb_mat_init(out, n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(H[i * n + j]), cimag(H[i * n + j]));
}

/* ---- (1) PROOF IDENTITY: the lifted 8x8 commutator equals the Pauli-Kron sum -- */

/* Build the proof's RHS INDEPENDENTLY of the impl:
 *   RHS = sum_{alpha,beta} [A^(alpha),B^(beta)] (x) (sigma_r^(alpha) (x) sigma_q^(beta)),
 * an 8x8 over |i_s i_r i_q> (s = high). Returns it in C (length-64). This is the
 * exact RHS of main.tex:1559. */
static void rhs_pauli_kron(double _Complex C[64], const double _Complex hsr[16],
                           const double _Complex hsq[16])
{
    double _Complex A[4][4], B[4][4];
    rac_local_pauli_decompose_d(A, hsr); /* A^(alpha) on qubit s */
    rac_local_pauli_decompose_d(B, hsq); /* B^(beta)  on qubit s */
    for (int k = 0; k < 64; k++) C[k] = 0;
    for (int al = 0; al < 4; al++)
        for (int be = 0; be < 4; be++) {
            double _Complex cab[4];
            rac_2x2_commutator_d(cab, A[al], B[be]); /* [A^al, B^be] (2x2 on s) */
            double _Complex sr[4], sq[4], srq[16], term[64];
            rac_pauli_d(sr, al);                 /* sigma_r^(alpha) */
            rac_pauli_d(sq, be);                 /* sigma_q^(beta)  */
            kron(srq, sr, 2, sq, 2);             /* sigma_r (x) sigma_q (4x4 on r,q) */
            kron(term, cab, 2, srq, 4);          /* [A,B] (x) (sigma_r (x) sigma_q) */
            for (int k = 0; k < 64; k++) C[k] += term[k];
        }
}

static void test_proof_identity(void)
{
    for (int t = 0; t < 2000; t++) {
        double _Complex hsr[16], hsq[16];
        rand_herm16(hsr);
        rand_herm16(hsq);

        /* impl's lifted 8x8 commutator C (matmul of the two 8x8 lifts). */
        double _Complex C[64];
        rac_comm_propagates_lift_comm_d(C, hsr, hsq);

        /* independent RHS from the 2x2 component commutators + Pauli Krons. */
        double _Complex R[64];
        rhs_pauli_kron(R, hsr, hsq);

        for (int k = 0; k < 64; k++)
            assert(cabs(C[k] - R[k]) < 1e-12 &&
                   "proof identity [h_sr,h_sq]_up = sum [A,B](x)(sig(x)sig) VIOLATED");
    }
}

/* ---- (2) BOUND CERTIFICATION at the boundary ----------------------------- */

static void test_bound_certification(void)
{
    double max_ratio = 0.0;
    for (int t = 0; t < 4000; t++) {
        double _Complex hsr[16], hsq[16];
        rand_herm16(hsr);
        rand_herm16(hsq);

        double cnorm = 0.0;
        double cmp[16]; /* the 16 component-commutator norms */
        assert(rac_comm_propagates_down_d(hsr, hsq, &cnorm, cmp) == 1 &&
               "comm-propagates: ||[A^al,B^be]|| <= ||C|| VIOLATED for some pair");

        /* every component commutator norm is <= ||C|| (the spec) and the ratio
         * never beats 1 (the paper's constant is not improved). */
        for (int p = 0; p < 16; p++) {
            assert(cmp[p] <= cnorm + 1e-12 &&
                   "||[A^al,B^be]|| must be <= ||[h_sr,h_sq]||");
            double r = cmp[p] / (cnorm > 1e-300 ? cnorm : 1.0);
            if (r > max_ratio) max_ratio = r;
        }
    }
    /* empirical max ratio <= 1 (with a hair of float slack). */
    assert(max_ratio <= 1.0 + 1e-9 &&
           "empirical max ||[A,B]||/||C|| must not exceed the paper's 1");
}

/* ---- (3) eps = 0: commuting h_sr, h_sq -> all 16 component commutators ~0 -- */

static void test_eps_zero(void)
{
    /* DISJOINT-support commuting pair: h_{s,r} = A_s (x) I_r (only sigma^0
     * component), h_{s,q} = B_s (x) I_q. Both lifts then commute IFF [A_s,B_s]=0;
     * take B_s a polynomial in A_s (here B_s = A_s) so [A_s,B_s] = 0 exactly and
     * EVERY component commutator vanishes. */
    const double _Complex I2[4] = {1, 0, 0, 1};
    double _Complex As[4], hsr[16], hsq[16];
    /* a generic 2x2 Hermitian A_s */
    As[0] = 0.7;
    As[3] = -0.3;
    As[1] = 0.4 + 0.2 * I;
    As[2] = conj(As[1]);
    kron(hsr, As, 2, I2, 2); /* h_{s,r} = A_s (x) I */
    kron(hsq, As, 2, I2, 2); /* h_{s,q} = A_s (x) I, [A_s,A_s]=0 */

    double cnorm = 0.0, cmp[16];
    assert(rac_comm_propagates_down_d(hsr, hsq, &cnorm, cmp) == 1);
    assert(cnorm < 1e-12 && "eps=0: ||C|| must be ~0 for commuting lifts");
    for (int p = 0; p < 16; p++)
        assert(cmp[p] < 1e-12 &&
               "eps=0: every component commutator must be ~0 for a commuting pair");
}

/* ---- (4) TIGHTNESS: a single-component pair achieves ||[A,B]|| = ||C|| ------ */

static void test_tightness(void)
{
    /* h_{s,r} = A_s (x) sigma_r^(1) = A_s (x) X, single component A^(1) = A_s.
     * h_{s,q} = B_s (x) sigma_q^(1) = B_s (x) X, single component B^(1) = B_s.
     * Then [h_sr,h_sq]_up = [A_s,B_s] (x) (X_r (x) X_q), and since X_r (x) X_q is
     * a unitary involution (norm 1, sigma^2 = I), ||C|| = ||[A_s,B_s]||. So the
     * lower bound is ACHIEVED with EQUALITY for the (1,1) pair. */
    const double _Complex X[4] = {0, 1, 1, 0};
    for (int t = 0; t < 2000; t++) {
        double _Complex As[4], Bs[4];
        As[0] = frand(); As[3] = frand();
        double _Complex z = frand() + frand() * I; As[1] = z; As[2] = conj(z);
        Bs[0] = frand(); Bs[3] = frand();
        z = frand() + frand() * I; Bs[1] = z; Bs[2] = conj(z);

        double _Complex hsr[16], hsq[16];
        kron(hsr, As, 2, X, 2);
        kron(hsq, Bs, 2, X, 2);

        double cnorm = 0.0, cmp[16];
        assert(rac_comm_propagates_down_d(hsr, hsq, &cnorm, cmp) == 1);

        /* the (alpha=1, beta=1) component is [A_s,B_s]; its norm must equal ||C||
         * (the index of (1,1) in the 4*alpha+beta layout is 4*1+1 = 5). */
        double cAB = rac_2x2_commutator_norm_d(As, Bs);
        assert(fabs(cmp[5] - cAB) < 1e-12 &&
               "tightness: (1,1) component commutator norm must be ||[A_s,B_s]||");
        assert(fabs(cnorm - cAB) < 1e-12 &&
               "tightness: ||C|| must equal ||[A_s,B_s]|| (bound achieved)");
    }
}

/* ---- mutation witness (b): the ||C||/4 claim is FALSE at the boundary ------- */

static void test_too_tight_witness(void)
{
    /* The tightness pair above already gives a (1,1) component with
     * ||[A,B]|| = ||C||, i.e. ratio EXACTLY 1. A mutant claiming ||[A,B]|| <=
     * ||C||/4 would then need 1 <= 1/4, FALSE. Build one explicit witness and
     * assert cmp[5] > cnorm/4 + slack, so the /4 claim is provably violated. */
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex Z[4] = {1, 0, 0, -1};
    double _Complex hsr[16], hsq[16];
    /* A_s = X, B_s = Z, [X,Z] = -2 i Y, ||[X,Z]|| = 2. */
    kron(hsr, X, 2, X, 2); /* A^(1) = X */
    kron(hsq, Z, 2, X, 2); /* B^(1) = Z */

    double cnorm = 0.0, cmp[16];
    assert(rac_comm_propagates_down_d(hsr, hsq, &cnorm, cmp) == 1);
    assert(fabs(cnorm - 2.0) < 1e-12 && "witness: ||C|| = ||[X,Z]|| = 2");
    assert(fabs(cmp[5] - 2.0) < 1e-12 && "witness: (1,1) commutator norm = 2");
    /* the CORRECT bound cmp[5] <= cnorm holds with EQUALITY; a /4 mutant fails. */
    assert(cmp[5] > cnorm / 4.0 + 1e-9 &&
           "witness: ||[A,B]|| > ||C||/4, so the /4 claim is FALSE (mutant RED)");
}

/* ---- (5) DOUBLE vs ARB@prec=53 certified --------------------------------- */

#define RAC_ARB_SLACK  1e-11
#define RAC_ARB_RADMAX 1e-10

static void check_double_vs_arb(const double _Complex hsr[16],
                                const double _Complex hsq[16], slong prec)
{
    double cnorm_d = 0.0, cmp[16];
    assert(rac_comm_propagates_down_d(hsr, hsq, &cnorm_d, cmp) == 1);

    acb_mat_t Asr, Asq;
    d_to_acb_mat(Asr, hsr, 4);
    d_to_acb_mat(Asq, hsq, 4);

    /* ||C|| as a certified ball, and the certified per-pair check. */
    arb_t cnorm_a;
    arb_init(cnorm_a);
    rac_comm_propagates_normC_arb(cnorm_a, Asr, Asq, prec);

    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set_d(slack, RAC_ARB_SLACK);

    arb_set(wide, cnorm_a); arb_add_error(wide, slack);
    arf_set_d(y, cnorm_d);
    assert(arb_contains_arf(wide, y) && "arb: ||C|| double escapes ball");
    assert(mag_get_d(arb_radref(cnorm_a)) < RAC_ARB_RADMAX &&
           "arb: ||C|| ball too wide");

    /* the certified routine reports the bound holds for every (alpha,beta). */
    assert(rac_comm_propagates_down_arb(Asr, Asq, prec) == 1 &&
           "arb certification: ||[A^al,B^be]|| <= ||C|| for every pair");

    arb_clear(wide); arb_clear(slack); arf_clear(y);
    arb_clear(cnorm_a);
    acb_mat_clear(Asr);
    acb_mat_clear(Asq);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    for (int t = 0; t < 300; t++) {
        double _Complex hsr[16], hsq[16];
        rand_herm16(hsr);
        rand_herm16(hsq);
        check_double_vs_arb(hsr, hsq, prec);
    }
}

int main(void)
{
    srand(20260615u);
    test_proof_identity();
    test_bound_certification();
    test_eps_zero();
    test_tightness();
    test_too_tight_witness();
    test_double_vs_arb();
    printf("test_comm_propagates: all assertions passed\n");
    return 0;
}
