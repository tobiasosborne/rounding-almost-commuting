/* test_opnorm_orthog.c — cross-checks for lem:opnorm-orthog-components
 * (main.tex:1483), the operator-norm lower bound from orthogonal Pauli
 * components. Written BEFORE the impl (TDD, CLAUDE.md Rule 7). Every assertion
 * checks a VALUE or the paper (in)equality, never "no crash" (Rule 5).
 *
 * GROUND TRUTH (verbatim, main.tex:1493-1497):
 *   "any operator of the form  T = sum_i M_i (x) N_i  satisfies
 *        ||T|| >= ||M_i||,   for every i."
 * with N_i = Pauli sigma^(i) (Hermitian, sigma^2 = I, Tr[sigma_a sigma_b] =
 * 2 delta_ab = d_2 delta_ab) and M_i = A_s^(i) the local Pauli components, so T
 * is a 4x4 two-qubit operator (d_1 = d_2 = 2).
 *
 * STRONGEST CHECKS (Rule 6), the cross-check list mandated for this leaf:
 *  (1) CERTIFY ||T|| >= ||M_alpha|| for EVERY alpha, on random Hermitian T built
 *      from random local components (decompose -> per-component check). The four
 *      slacks ||T|| - ||M_alpha|| are all >= 0.
 *  (2) PROOF-CORE identity Tr_2[T^dag T] = 2 sum_alpha M_alpha^dag M_alpha to
 *      ~1e-12 (the load-bearing step; reuses fact:op-norm-ptrace's Tr_2 helper).
 *  (3) TIGHTNESS: a single-term T = M_0 (x) I (one component) gives ||T|| = ||M_0||
 *      (equality), so the lower bound is ACHIEVED — it is the best constant.
 *  (4) DOUBLE vs ARB@prec=53 certified: the double ||T|| and each ||M_alpha|| lie
 *      in their arb balls, and the certified inequality (every ||M_alpha|| ball
 *      provably <= the ||T|| ball) holds.
 *
 * MUTATION (documented; proven to bite in the report): the orthogonality use is
 * what makes the per-component bound true. Two mutations are falsified here:
 *  (a) DROP the d_2 factor in the core identity (claim Tr_2[T^dag T] =
 *      sum_alpha M_alpha^dag M_alpha, no factor 2) -> identity check (2) RED on
 *      any T with a nonzero component;
 *  (b) replace "every ||M_alpha||" by "||sum_alpha M_alpha||" -> a multi-component
 *      witness with ||sum M_alpha|| > ||T|| makes the claimed bound FALSE; we
 *      build such a witness and assert ||T|| < ||sum_alpha M_alpha||, so a
 *      sum-based impl would assert ||T|| >= ||sum M_alpha|| and go RED.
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

#include "rac/rac_opnorm_orthog.h"
#include "rac/rac_op4x4.h"
#include "rac/rac_op_norm_ptrace.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_pauli.h"

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* a random 2x2 Hermitian, row-major [A00,A01,A10,A11]. */
static void rand_herm2(double _Complex A[4])
{
    A[0] = frand();
    A[3] = frand();
    double _Complex z = frand() + frand() * I;
    A[1] = z;
    A[2] = conj(z);
}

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

/* T^dag T (4x4 row-major) from a 4x4 row-major T. */
static void TdagT(double _Complex out[16], const double _Complex T[16])
{
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < 4; k++)
                acc += conj(T[k * 4 + i]) * T[k * 4 + j];
            out[i * 4 + j] = acc;
        }
}

/* build a 4x4 acb_mat_t (exact) from a row-major double buffer. */
static void d16_to_acb_mat(acb_mat_t out, const double _Complex H[16])
{
    acb_mat_init(out, 4, 4);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(H[i * 4 + j]), cimag(H[i * 4 + j]));
}

/* ---- (1) the per-component lower bound on random Hermitian T -------------- */

static void test_lower_bound(void)
{
    const double SLACK = 1e-12;
    for (int t = 0; t < 4000; t++) {
        double _Complex T[16];
        rand_herm16(T);

        double slack[4];
        assert(rac_opnorm_orthog_lower_d(T, slack) == 1 &&
               "lem:opnorm-orthog: ||T|| >= ||M_alpha|| VIOLATED for some alpha");

        /* independent re-derivation of the four components and norms, to confirm
         * the returned slacks are exactly ||T|| - ||M_alpha|| and all >= 0. */
        double normT = rac_op4x4_opnorm_herm_d(T);
        double _Complex As[4][4];
        rac_local_pauli_decompose_d(As, T);
        for (int a = 0; a < 4; a++) {
            double normM = rac_2x2_opnorm_d(As[a]);
            assert(slack[a] >= -SLACK &&
                   "slack ||T|| - ||M_alpha|| must be >= 0");
            assert(fabs(slack[a] - (normT - normM)) < 1e-12 &&
                   "slack must equal ||T|| - ||M_alpha||");
            assert(normT >= normM - SLACK && "||T|| >= ||M_alpha|| failed");
        }
    }
}

/* ---- (2) PROOF-CORE identity Tr_2[T^dag T] = 2 sum_alpha M_alpha^dag M_alpha - */

static void test_core_identity(void)
{
    for (int t = 0; t < 4000; t++) {
        double _Complex T[16];
        rand_herm16(T);

        /* LHS: Tr_2[T^dag T] via the frozen fact:op-norm-ptrace Tr_2 helper. */
        double _Complex G[16];
        TdagT(G, T);
        double _Complex lhs[4];
        rac_op_norm_ptrace_tr2_d(lhs, G);

        /* RHS: 2 sum_alpha M_alpha^dag M_alpha from the local components. */
        double _Complex As[4][4];
        rac_local_pauli_decompose_d(As, T);
        double _Complex rhs[4];
        rac_opnorm_orthog_core_d(rhs, As);

        for (int k = 0; k < 4; k++)
            assert(cabs(lhs[k] - rhs[k]) < 1e-12 &&
                   "core identity Tr_2[T^dag T] = 2 sum M^dag M VIOLATED");
    }
}

/* ---- (3) TIGHTNESS: a single-term T = M_0 (x) I achieves equality ---------- */

/* tensor P (x) Q (2x2 row-major) into 4x4 row-major (qubit s = high bit). */
static void kron2(double _Complex H[16], const double _Complex P[4],
                  const double _Complex Q[4])
{
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++)
                    H[(2 * is + ir) * 4 + (2 * js + jr)] =
                        P[is * 2 + js] * Q[ir * 2 + jr];
}

static void test_tightness(void)
{
    const double _Complex I2[4] = {1, 0, 0, 1};
    for (int t = 0; t < 2000; t++) {
        /* T = M_0 (x) I_2: a SINGLE orthogonal component (alpha = 0). Then
         *   ||T|| = ||M_0|| ||I_2|| = ||M_0||, and the only nonzero component is
         * A_s^(0) = M_0, so the lower bound ||T|| >= ||M_0|| is ACHIEVED with
         * EQUALITY: 1/1 is the best constant for the single-term case. */
        double _Complex M0[4];
        rand_herm2(M0);
        double _Complex T[16];
        kron2(T, M0, I2);

        double normT = rac_op4x4_opnorm_herm_d(T);
        double normM0 = rac_2x2_opnorm_d(M0);
        assert(fabs(normT - normM0) < 1e-12 &&
               "tightness: ||M_0 (x) I|| must equal ||M_0|| (bound achieved)");

        /* the slack for alpha = 0 is ~0 (equality); the others are full ||T||
         * since their component is zero. */
        double slack[4];
        assert(rac_opnorm_orthog_lower_d(T, slack) == 1);
        assert(fabs(slack[0]) < 1e-12 &&
               "tightness: slack for the achieved component must be ~0");
    }
}

/* ---- (b) MUTATION witness: ||sum M_alpha|| can EXCEED ||T|| ----------------- */

static void test_sum_mutation_witness(void)
{
    /* A multi-component witness where sum_alpha M_alpha has STRICTLY LARGER norm
     * than ||T||, so the lemma's per-component bound is TRUE but a sum-based
     * mutant ("||T|| >= ||sum_alpha M_alpha||") is FALSE. Take the Hermitian
     * M = [[-1,-1],[-1,-1]] (||M|| = 2) on sigma^0=I, sigma^1=X, sigma^3=Z:
     *   T = M (x) I + M (x) X + M (x) Z = M (x) (I + X + Z),
     * so the only components are M_0 = M_1 = M_3 = M, M_2 = 0. Then
     *   ||T|| = ||M|| * ||I + X + Z|| = 2 * (1 + sqrt(2)) = 2 + 2 sqrt(2) ~ 4.8284,
     *   sum_alpha M_alpha = 3 M = [[-3,-3],[-3,-3]],  ||sum|| = ||3M|| = 6.
     * Hence ||T|| ~ 4.8284 < 6 = ||sum M_alpha|| (verified in /tmp witness): the
     * SUM bound is FALSE here, so a sum-based impl asserting ||T|| >= ||sum M||
     * goes RED. The CORRECT per-component bound ||T|| ~ 4.8284 >= ||M|| = 2 holds
     * (with comfortable slack ~2.83, not equality). */
    const double _Complex I2[4] = {1, 0, 0, 1};
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex M[4] = {-1, -1, -1, -1};
    double _Complex MI[16], MX[16], MZ[16], T[16];
    kron2(MI, M, I2);
    kron2(MX, M, X);
    kron2(MZ, M, Z);
    for (int k = 0; k < 16; k++) T[k] = MI[k] + MX[k] + MZ[k];

    const double normT_exact = 2.0 + 2.0 * sqrt(2.0);
    double normT = rac_op4x4_opnorm_herm_d(T);
    assert(fabs(normT - normT_exact) < 1e-12 &&
           "witness: ||M(x)(I+X+Z)|| must be 2 + 2 sqrt(2)");

    /* the decomposition recovers M_0 = M_1 = M_3 = M, M_2 = 0. */
    double _Complex As[4][4];
    rac_local_pauli_decompose_d(As, T);
    for (int k = 0; k < 4; k++) {
        assert(cabs(As[0][k] - M[k]) < 1e-12 && cabs(As[1][k] - M[k]) < 1e-12 &&
               cabs(As[3][k] - M[k]) < 1e-12 && cabs(As[2][k]) < 1e-12 &&
               "witness: components must be M, M, 0, M on I,X,Y,Z");
    }

    /* sum_alpha M_alpha = 3 M, ||3M|| = 6 > ||T|| = 2 + 2 sqrt(2) ~ 4.8284. */
    double _Complex S[4];
    for (int k = 0; k < 4; k++) S[k] = As[0][k] + As[1][k] + As[2][k] + As[3][k];
    double normSum = rac_2x2_opnorm_d(S);
    assert(fabs(normSum - 6.0) < 1e-12 && "witness: ||sum M_alpha|| must be 6");
    assert(normT < normSum - 1.0 &&
           "mutation witness: ||T|| must be < ||sum M_alpha|| (sum-bound FALSE)");

    /* the CORRECT per-component bound holds (slack ||T|| - ||M|| ~ 2.83 > 0). */
    double slack[4];
    assert(rac_opnorm_orthog_lower_d(T, slack) == 1 &&
           "correct per-component bound ||T|| >= ||M_alpha|| must hold");
    for (int a = 0; a < 4; a++)
        assert(slack[a] >= -1e-12 && "every slack ||T|| - ||M_alpha|| must be >= 0");
    /* M_0=M_1=M_3 = M with ||M||=2 -> slack = ||T|| - 2 ~ 2.8284 (NOT equality). */
    assert(fabs(slack[0] - (normT_exact - 2.0)) < 1e-12 &&
           "witness: slack for a ||M||=2 component must be ||T|| - 2");
}

/* ---- (a) MUTATION witness for the d_2 factor in the core identity ---------- */

static void test_d2_factor_witness(void)
{
    /* If the core identity dropped the factor 2 (claimed Tr_2[T^dag T] =
     * sum M^dag M instead of 2 sum M^dag M), the two sides would differ by a
     * factor of 2 on any T with a nonzero component. Build the simplest such T:
     * T = X (x) X => A_s^(1) = X, all others 0; T^dag T = I_4 (X(x)X is an
     * involution), Tr_2[I_4] = 2 I_2, while 2 sum M^dag M = 2 * X^dag X = 2 I_2.
     * They MATCH with the factor 2; the mutant (no factor) gives I_2 = 1*X^dag X,
     * which is HALF of Tr_2[T^dag T] = 2 I_2 -> RED. */
    const double _Complex X[4] = {0, 1, 1, 0};
    double _Complex T[16];
    kron2(T, X, X);

    double _Complex G[16], lhs[4];
    TdagT(G, T);
    rac_op_norm_ptrace_tr2_d(lhs, G); /* = 2 I_2 */

    double _Complex As[4][4], rhs[4];
    rac_local_pauli_decompose_d(As, T);
    rac_opnorm_orthog_core_d(rhs, As); /* = 2 X^dag X = 2 I_2 */

    /* Tr_2[T^dag T] = 2 I_2 (so diag entries are 2, off-diag 0). */
    assert(cabs(lhs[0] - 2.0) < 1e-12 && cabs(lhs[3] - 2.0) < 1e-12 &&
           cabs(lhs[1]) < 1e-12 && cabs(lhs[2]) < 1e-12 &&
           "witness: Tr_2[X(x)X dag X(x)X] must be 2 I_2");
    for (int k = 0; k < 4; k++)
        assert(cabs(lhs[k] - rhs[k]) < 1e-12 &&
               "witness: 2 sum M^dag M must equal Tr_2[T^dag T] (factor 2 present)");
    /* and the mutant value (HALF) would NOT match: confirm rhs != lhs/2. */
    assert(cabs(rhs[0] - lhs[0] / 2.0) > 0.5 &&
           "witness: a factorless core (sum M^dag M = lhs/2) would mismatch");
}

/* ---- (4) DOUBLE vs ARB@prec=53 certified --------------------------------- */

#define RAC_ARB_SLACK  1e-11
#define RAC_ARB_RADMAX 1e-11

static void check_double_vs_arb(const double _Complex T[16], slong prec)
{
    double normT_d = rac_op4x4_opnorm_herm_d(T);
    double _Complex As[4][4];
    rac_local_pauli_decompose_d(As, T);

    acb_mat_t A;
    d16_to_acb_mat(A, T);

    /* ||T|| ball. */
    arb_t normT_a;
    arb_init(normT_a);
    rac_opnorm_orthog_normT_arb(normT_a, A, prec);

    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set_d(slack, RAC_ARB_SLACK);

    arb_set(wide, normT_a); arb_add_error(wide, slack);
    arf_set_d(y, normT_d);
    assert(arb_contains_arf(wide, y) && "arb: ||T|| double escapes ball");
    assert(mag_get_d(arb_radref(normT_a)) < RAC_ARB_RADMAX &&
           "arb: ||T|| ball too wide");

    /* each ||M_alpha|| ball (certified) contains the double value AND is provably
     * <= the ||T|| ball. We re-derive the components in arb via the decompose
     * surface and the 2x2 Hermitian op-norm (M_alpha Hermitian when T is). */
    acb_mat_t Ms[4];
    for (int a = 0; a < 4; a++) acb_mat_init(Ms[a], 2, 2);
    rac_local_pauli_decompose_arb(Ms, A, prec);
    for (int a = 0; a < 4; a++) {
        arb_t normM_a;
        arb_init(normM_a);
        rac_2x2_opnorm_herm_arb(normM_a, Ms[a], prec);

        double normM_d = rac_2x2_opnorm_d(As[a]);
        arb_set(wide, normM_a); arb_add_error(wide, slack);
        arf_set_d(y, normM_d);
        assert(arb_contains_arf(wide, y) &&
               "arb: ||M_alpha|| double escapes ball");
        assert(mag_get_d(arb_radref(normM_a)) < RAC_ARB_RADMAX &&
               "arb: ||M_alpha|| ball too wide");

        /* CERTIFIED lower bound: the ||T|| ball is provably >= the ||M_alpha||
         * ball (lower(||T||) >= upper(||M_alpha||)). */
        assert(arb_ge(normT_a, normM_a) &&
               "arb certification: ||T|| >= ||M_alpha|| not verified");
        arb_clear(normM_a);
    }
    for (int a = 0; a < 4; a++) acb_mat_clear(Ms[a]);

    /* the deliverable certified routine reports the bound holds for every alpha. */
    assert(rac_opnorm_orthog_lower_arb(A, prec) == 1 &&
           "arb certification routine: ||T|| >= ||M_alpha|| for every alpha");

    arb_clear(wide); arb_clear(slack); arf_clear(y);
    arb_clear(normT_a);
    acb_mat_clear(A);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    for (int t = 0; t < 600; t++) {
        double _Complex T[16];
        rand_herm16(T);
        check_double_vs_arb(T, prec);
    }
}

int main(void)
{
    srand(20260615u);
    test_lower_bound();
    test_core_identity();
    test_tightness();
    test_sum_mutation_witness();
    test_d2_factor_witness();
    test_double_vs_arb();
    printf("test_opnorm_orthog: all assertions passed\n");
    return 0;
}
