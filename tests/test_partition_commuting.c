/* test_partition_commuting.c — cross-checks for the CLASSICAL exact-Z routine
 * rac_partition_commuting_d(Hhat, beta) of an EXACTLY COMMUTING 2-local qubit
 * Hamiltonian (rac_partition.h). Written BEFORE the impl (TDD, CLAUDE.md Rule 7);
 * every assertion checks a VALUE against an INDEPENDENT baseline, never "no crash"
 * (Rule 5/6). bead rac-gf8.6 (M6 of the condensed-matter comparison epic rac-gf8).
 *
 * GROUND TRUTH. The rounding output Hhat = sum_I hat_h_I commutes EXACTLY
 * ([hat_h_I, hat_h_J] = 0, eq:exact-commutation, main.tex:1614), so the m terms
 * SIMULTANEOUSLY DIAGONALIZE: a generic real combination C = sum_I r_I lift(hat_h_I)
 * (distinct r_I) has the JOINT eigenbasis V, and the per-config energy is
 *   E(c) = sum_I lambda_I(c),   lambda_I(c) = (V^dag lift(hat_h_I) V)_cc  (real),
 * giving the CLASSICAL partition function (cf. main.tex:1953, reduction to classical
 * Gibbs of hwang2025; the linear-algebra-light headline of Objective 3 in the
 * scoping memo):
 *   Z_round(beta) = sum_c e^{-beta E(c)} = Tr e^{-beta Hhat}.
 *
 * THE CROSS-CHECKS (Rule 6, written before the code). The INDEPENDENT baseline is
 * the DENSE rac_partition_Z_d (M5, bead rac-gf8.5), itself ALREADY certified
 * against brute-force Tr e^{-beta H} (test_partition.c (1)). The two routines share
 * NOTHING but the spectrum oracle: the dense path zheev's the assembled H and sums
 * e^{-beta lambda_k} over the 2^n eigenvalues; the classical path zheev's a GENERIC
 * REAL COMBO once and sums e^{-beta E(c)} over PER-TERM diagonal energies. Agreement
 * to 1e-12 is the scope prediction "Z_round(commuting) = classical sum, exact to
 * 1e-12" (and the verified rel diff 1.15e-15 on the triangle).
 *  (1) HAND-BUILT CLASSICAL ISING (4-qubit ring c Z_s Z_r, all diagonal, trivially
 *      commuting). The classical sum over 2^n configs E(b)=sum c z_s z_r,
 *      z_i = 1 - 2 b_i is computed INDEPENDENTLY (a 2^n loop) AND rac_partition_Z_d
 *      is computed on the same dense Hermitian; rac_partition_commuting_d must equal
 *      BOTH to 1e-12 across beta. (Three-way agreement: classical-loop oracle,
 *      dense M5, classical joint-eigenbasis M6.)
 *  (2) ROUNDED TRIANGLE (THE HEADLINE end-to-end). Round the §A3 triangle to the
 *      exactly-commuting Hhat (rac_round_hamiltonian_d); rac_partition_commuting_d
 *      (joint eigenbasis) must equal the dense rac_partition_Z_d to 1e-12 across
 *      beta in {0.1, 0.5, 1, 2, 5}. The terms here are NON-diagonal 4x4 (after the
 *      pinch they are diagonal in a per-qubit pinched basis, NOT the computational
 *      basis), so the joint-eigenbasis machinery is genuinely exercised.
 *  (3) NON-COMPUTATIONAL-BASIS COMMUTING MODEL (the joint-eigenbasis is genuinely
 *      needed, not the identity). Conjugate a diagonal commuting base by a fixed
 *      per-qubit unitary U (x) U (x) ... : edge terms U_s U_r D U_s^dag U_r^dag are
 *      still mutually commuting but NOT diagonal in the computational basis. The
 *      classical path must still equal the dense path to 1e-12.
 *  (4) ASSERT-GUARD: a NON-commuting input must trip the max_pair_comm < 1e-10
 *      assert (Rule 4). Verified out-of-process (fork) so the SIGABRT is observed,
 *      not the test killed: the un-rounded triangle (||[h_I,h_J]|| ~ 1e-2 > 1e-10)
 *      must abort rac_partition_commuting_d.
 *
 * MUTATION (proven to bite in the report): use the COMPUTATIONAL-basis diagonal
 * (skip the V^dag . V joint-basis rotation) instead of the joint eigenbasis ->
 * cross-checks (2)/(3) disagree (the rounded/conjugated terms are NOT diagonal in
 * the computational basis) -> RED. Or drop the max_pair_comm assert -> guard (4)
 * no longer aborts on the non-commuting input -> the death test goes RED.
 */
#define LAPACK_COMPLEX_C99
#ifdef NDEBUG
#error "test_partition_commuting relies on live assert(); do not compile with -DNDEBUG"
#endif
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/wait.h>
#include <unistd.h>

#include <lapacke.h>

#include "rac/rac_aclh.h"
#include "rac/rac_partition.h"
#include "rac/rac_round.h"

/* ---- helpers ------------------------------------------------------------- */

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

/* §A3 triangle (main.tex:748; same construction as test_partition.c). */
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

/* ---- (1) HAND-BUILT CLASSICAL ISING (three-way agreement) ----------------- */

static void test_classical_ising(char *summary)
{
    const double _Complex Z[4] = {1, 0, 0, -1};
    double _Complex ZZ[16];
    kron22(ZZ, Z, Z);

    int n = 4;
    int E[4][2] = {{0, 1}, {1, 2}, {2, 3}, {0, 3}};
    double c[4] = {0.7, -0.4, 1.3, -0.9};
    int m = 4;
    rac_term_t terms[4];
    for (int e = 0; e < m; e++) {
        terms[e].s = E[e][0]; terms[e].r = E[e][1];
        for (int k = 0; k < 16; k++) terms[e].h[k] = c[e] * ZZ[k];
    }
    rac_hamiltonian_t H = {n, m, terms};

    const double betas[5] = {0.1, 0.5, 1.0, 2.0, 5.0};
    double worst = 0.0;
    for (int bi = 0; bi < 5; bi++) {
        double beta = betas[bi];
        /* INDEPENDENT classical sum over 2^n configs (the original oracle). */
        double Zc = 0.0;
        for (int b = 0; b < (1 << n); b++) {
            double Eb = 0.0;
            for (int e = 0; e < m; e++) {
                int zs = 1 - 2 * ((b >> (n - 1 - E[e][0])) & 1);
                int zr = 1 - 2 * ((b >> (n - 1 - E[e][1])) & 1);
                Eb += c[e] * zs * zr;
            }
            Zc += exp(-beta * Eb);
        }
        double Zcomm = rac_partition_commuting_d(&H, beta);   /* M6 joint eigenbasis */
        double Zdense = rac_partition_Z_d(&H, beta);          /* M5 dense oracle     */
        double r1 = fabs(Zcomm - Zc) / Zc;
        double r2 = fabs(Zcomm - Zdense) / Zdense;
        if (r1 > worst) worst = r1;
        if (r2 > worst) worst = r2;
        assert(r1 <= 1e-12 &&
               "classical Ising: Z_commuting must equal the 2^n classical loop");
        assert(r2 <= 1e-12 &&
               "classical Ising: Z_commuting must equal dense Z (M5)");
    }
    sprintf(summary,
            "classical Ising ring (4-qubit c Z_s Z_r): max rel |Z_comm - {loop, "
            "dense}|/Z = %.2e (<=1e-12)", worst);
}

/* ---- (2) ROUNDED TRIANGLE (the headline end-to-end) ----------------------- */

static void test_rounded_triangle(char *summary)
{
    rac_term_t terms[3];
    rac_hamiltonian_t H;
    build_triangle(&H, terms);
    rac_rounded_t out = {0};
    rac_round_hamiltonian_d(&out, &H, 1e-4);
    assert(out.max_pair_comm <= 1e-9 &&
           "rounded: Hhat must commute exactly before the classical-Z claim");

    const double betas[5] = {0.1, 0.5, 1.0, 2.0, 5.0};
    double worst = 0.0;
    for (int bi = 0; bi < 5; bi++) {
        double beta = betas[bi];
        double Zcomm  = rac_partition_commuting_d(&out.Hhat, beta);
        double Zdense = rac_partition_Z_d(&out.Hhat, beta);
        double rel = fabs(Zcomm - Zdense) / Zdense;
        if (rel > worst) worst = rel;
        assert(rel <= 1e-12 &&
               "rounded triangle: Z_commuting (joint basis) = dense Z to 1e-12");
    }
    rac_rounded_clear(&out);
    sprintf(summary,
            "rounded triangle Hhat (exactly commuting, non-diagonal terms): max "
            "rel |Z_comm - Z_dense|/Z = %.2e (<=1e-12)", worst);
}

/* ---- (3) NON-COMPUTATIONAL-BASIS COMMUTING MODEL -------------------------- */

/* 2x2 matrix multiply C = A B (row-major). */
static void mul2(double _Complex C[4], const double _Complex A[4],
                 const double _Complex B[4])
{
    C[0] = A[0] * B[0] + A[1] * B[2];
    C[1] = A[0] * B[1] + A[1] * B[3];
    C[2] = A[2] * B[0] + A[3] * B[2];
    C[3] = A[2] * B[1] + A[3] * B[3];
}

static void test_conjugated_commuting(char *summary)
{
    /* fixed per-qubit unitary U = exp(i theta Y) (a real rotation), same on every
     * qubit so U_s (x) U_r diagonalizes a diagonal base into a common NON-diagonal
     * eigenbasis -> the terms stay mutually commuting but are not computational-
     * basis diagonal. */
    double th = 0.4;
    const double _Complex U[4]  = {cos(th), -sin(th), sin(th), cos(th)};
    const double _Complex Ud[4] = {cos(th),  sin(th), -sin(th), cos(th)}; /* U^dag */

    /* diagonal base term D_e = diag(d0,d1,d2,d3) over |i_s i_r>; conjugate each 2x2
     * factor index by U: build 4x4 (U (x) U) D (U (x) U)^dag via 2x2 conjugation in
     * the Pauli/product layout. Simpler: conjugate the WHOLE 4x4 by W = U (x) U. */
    int n = 4;
    int E[4][2] = {{0, 1}, {1, 2}, {2, 3}, {0, 3}};
    double dd[4][4] = {{0.5, -0.3, 0.2, -0.7},
                       {1.1, -0.6, 0.4,  0.9},
                       {-0.8, 0.3, -0.2, 0.5},
                       {0.7, -0.4, 1.0, -0.1}};
    int m = 4;
    rac_term_t terms[4];
    double _Complex W[16], Wd[16];
    kron22(W, U, U); kron22(Wd, Ud, Ud);
    for (int e = 0; e < m; e++) {
        terms[e].s = E[e][0]; terms[e].r = E[e][1];
        double _Complex D[16] = {0};
        for (int k = 0; k < 4; k++) D[k * 4 + k] = dd[e][k];
        /* h = W D W^dag (row-major 4x4 multiply). */
        double _Complex WD[16], h[16];
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                double _Complex acc = 0;
                for (int k = 0; k < 4; k++) acc += W[i * 4 + k] * D[k * 4 + j];
                WD[i * 4 + j] = acc;
            }
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                double _Complex acc = 0;
                for (int k = 0; k < 4; k++) acc += WD[i * 4 + k] * Wd[k * 4 + j];
                h[i * 4 + j] = acc;
            }
        for (int k = 0; k < 16; k++) terms[e].h[k] = h[k];
    }
    rac_hamiltonian_t H = {n, m, terms};

    const double betas[4] = {0.2, 0.7, 1.5, 3.0};
    double worst = 0.0;
    for (int bi = 0; bi < 4; bi++) {
        double beta = betas[bi];
        double Zcomm  = rac_partition_commuting_d(&H, beta);
        double Zdense = rac_partition_Z_d(&H, beta);
        double rel = fabs(Zcomm - Zdense) / Zdense;
        if (rel > worst) worst = rel;
        assert(rel <= 1e-12 &&
               "conjugated commuting: joint-basis Z must equal dense Z to 1e-12");
    }
    (void)mul2;  /* kept for documentation; conjugation done inline above */
    sprintf(summary,
            "conjugated commuting model (U(x)U-rotated diagonal, non-comp-basis): "
            "max rel |Z_comm - Z_dense|/Z = %.2e (<=1e-12)", worst);
}

/* ---- (4) ASSERT-GUARD: non-commuting input must abort (Rule 4) ------------- */

static void test_noncommuting_aborts(char *summary)
{
    pid_t pid = fork();
    assert(pid >= 0 && "fork failed");
    if (pid == 0) {
        /* child: the UN-rounded triangle has ||[h_I,h_J]|| ~ 1e-2 > 1e-10, so the
         * max_pair_comm assert in rac_partition_commuting_d must fire (SIGABRT). */
        rac_term_t terms[3];
        rac_hamiltonian_t H;
        build_triangle(&H, terms);
        (void)rac_partition_commuting_d(&H, 1.0);
        _exit(0);   /* reached only if the guard did NOT fire -> failure */
    }
    int status = 0;
    waitpid(pid, &status, 0);
    int aborted = WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
    assert(aborted &&
           "guard: rac_partition_commuting_d must SIGABRT on a non-commuting input");
    sprintf(summary,
            "non-commuting guard: un-rounded triangle (max comm ~1e-2) -> "
            "SIGABRT in rac_partition_commuting_d (Rule 4)");
}

int main(void)
{
    char s1[512], s2[512], s3[512], s4[512];
    test_classical_ising(s1);
    test_rounded_triangle(s2);
    test_conjugated_commuting(s3);
    test_noncommuting_aborts(s4);
    printf("test_partition_commuting: all assertions passed\n");
    printf("  %s\n  %s\n  %s\n  %s\n", s1, s2, s3, s4);
    return 0;
}
