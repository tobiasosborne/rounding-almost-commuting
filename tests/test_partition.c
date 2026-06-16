/* test_partition.c — cross-checks for the partition function Z(beta) = Tr e^{-beta H}
 * and the free energy f = -(1/beta) ln Z of an assembled 2-local qubit Hamiltonian
 * (rac_partition.h). Written BEFORE the impl (TDD, CLAUDE.md Rule 7); every
 * assertion checks a VALUE against an INDEPENDENT baseline, never "no crash"
 * (Rule 5/6). bead rac-gf8.5 (M5 of the condensed-matter comparison epic rac-gf8).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1907-1911, eq:Gibbs-state):
 *   "rho_beta(H) = e^{-beta H} / Tr[e^{-beta H}]"
 * so the partition function is Z(beta) = Tr[e^{-beta H}] = sum_k e^{-beta lambda_k}
 * over the spectrum {lambda_k} of the assembled Hermitian, and the (Helmholtz) free
 * energy is f = -(1/beta) ln Z. The lambda_min-shifted form (see rac_partition.c)
 *   ln Z = -beta lambda_min + ln( sum_k e^{-beta(lambda_k - lambda_min)} )
 * is overflow-safe at large beta*||H||; the SHIFT CANCELS so it is the SAME Z.
 *
 * THE CROSS-CHECKS (Rule 6, written before the code):
 *  (1) BRUTE-FORCE vs SHIFTED on the §A3 triangle (n=3): the INDEPENDENT oracle is
 *      the naive Z = sum_k e^{-beta lambda_k} (no shift), valid where the sum does
 *      not overflow. rac_partition_Z_d (shifted) must match it to 1e-12 across
 *      beta in {0.1, 0.5, 1, 2, 5}.
 *  (2) FREE-ENERGY RELATION f = -(1/beta) ln Z: rac_free_energy_d must equal
 *      -(1/beta) log(rac_partition_Z_d) computed from the returned Z (an
 *      independent arithmetic re-derivation, not the same code path) to 1e-12.
 *  (3) CLASSICAL-CONFIG EXACT ORACLE (the transfer-matrix / classical-sum win,
 *      scope: "Z_round(commuting) = classical sum = transfer-matrix, exact to
 *      1e-12"). A hand-built classical commuting model Hhat = sum_{(s,r)} c_{sr}
 *      Z_s (x) Z_r has KNOWN per-config energies E(b) = sum c_{sr} z_s z_r,
 *      z_i = 1 - 2 b_i. Z_classical = sum_{b in {0,1}^n} e^{-beta E(b)} is computed
 *      INDEPENDENTLY (a 2^n classical loop) and must equal rac_partition_Z_d on the
 *      assembled dense Hermitian to 1e-12 across beta.
 *  (4) OVERFLOW GUARD at large beta (the FREE ENERGY is the overflow-safe quantity;
 *      Z itself is genuinely astronomically large and may legitimately be +inf). On
 *      the triangle at beta = 800, the naive sum sum_k e^{-beta lambda_k} OVERFLOWS
 *      to +inf (e^{-800*lambda_min} with lambda_min ~ -1 is e^{800} = inf), and so
 *      a naive free energy -(1/beta) ln(naive Z) is non-finite, but the shifted
 *      rac_free_energy_d stays FINITE and equals the analytic
 *      lambda_min - (1/beta) ln(sum_k e^{-beta(lambda_k - lambda_min)}).
 *  (5) ROUNDED MODEL IS CLASSICAL. Round the triangle (THE HEADLINE) to the exactly
 *      commuting Hhat; rac_partition_Z_d(Hhat) must equal the joint-eigenstate
 *      classical sum sum_k e^{-beta lambda_k(Hhat)} (the same value, since the
 *      commuting terms simultaneously diagonalize) to 1e-12.
 *
 * MUTATION (proven to bite in the report): drop the lambda_min shift in the impl
 * (naive ln Z = ln sum e^{-beta lambda_k}) -> cross-check (4) free energy at
 * beta=800 returns -inf/nan, the finiteness assert fires RED; restore -> GREEN. Or
 * use +beta (wrong sign) in the Boltzmann weight -> (1)/(3) disagree with the
 * independent oracle -> RED.
 */
#define LAPACK_COMPLEX_C99
#ifdef NDEBUG
#error "test_partition relies on live assert(); do not compile with -DNDEBUG"
#endif
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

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

/* §A3 triangle (main.tex:748; same construction as test_gibbs.c). */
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

/* INDEPENDENT ascending spectrum {lambda_k} of the assembled dense Hermitian H. */
static void spectrum(double *w, const rac_hamiltonian_t *H)
{
    int dim = 1 << H->n;
    double _Complex *full = calloc((size_t)dim * dim, sizeof(double _Complex));
    rac_aclh_assemble_full_d(full, H);
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', dim, full, dim, w);
    assert(info == 0 && "spectrum: zheev failed");
    free(full);
}

/* INDEPENDENT NAIVE partition function Z = sum_k e^{-beta lambda_k} (NO shift). */
static double naive_Z(const rac_hamiltonian_t *H, double beta)
{
    int dim = 1 << H->n;
    double w[16];
    spectrum(w, H);
    double Z = 0.0;
    for (int k = 0; k < dim; k++) Z += exp(-beta * w[k]);
    return Z;
}

/* ---- (1) BRUTE-FORCE vs SHIFTED on the triangle --------------------------- */

static void test_brute_vs_shifted(char *summary)
{
    rac_term_t terms[3];
    rac_hamiltonian_t H;
    build_triangle(&H, terms);
    const double betas[5] = {0.1, 0.5, 1.0, 2.0, 5.0};
    double worst = 0.0;
    for (int bi = 0; bi < 5; bi++) {
        double beta = betas[bi];
        double Zd = rac_partition_Z_d(&H, beta);
        double Zn = naive_Z(&H, beta);
        double rel = fabs(Zd - Zn) / Zn;
        if (rel > worst) worst = rel;
        assert(rel <= 1e-12 &&
               "triangle: rac_partition_Z_d must match brute-force Tr e^{-bH}");
        assert(Zd > 0.0 && "partition: Z must be positive");
    }
    sprintf(summary,
            "brute-force vs shifted Z on triangle (n=3, beta in {0.1..5}): "
            "max rel diff |Z_d - sum e^{-b lam}|/Z = %.2e (<=1e-12)", worst);
}

/* ---- (2) FREE-ENERGY RELATION f = -(1/beta) ln Z -------------------------- */

static void test_free_energy_relation(char *summary)
{
    rac_term_t terms[3];
    rac_hamiltonian_t H;
    build_triangle(&H, terms);
    const double betas[5] = {0.1, 0.5, 1.0, 2.0, 5.0};
    double worst = 0.0;
    for (int bi = 0; bi < 5; bi++) {
        double beta = betas[bi];
        double Zd = rac_partition_Z_d(&H, beta);
        double fd = rac_free_energy_d(&H, beta);
        double f_indep = -(1.0 / beta) * log(Zd);   /* independent re-derivation */
        double d = fabs(fd - f_indep);
        if (d > worst) worst = d;
        assert(d <= 1e-12 &&
               "triangle: free_energy must equal -(1/beta) ln Z (returned Z)");
    }
    sprintf(summary,
            "free energy f = -(1/beta) ln Z on triangle: max |f_d - "
            "(-(1/b) ln Z_d)| = %.2e (<=1e-12)", worst);
}

/* ---- (3) CLASSICAL-CONFIG EXACT ORACLE (transfer-matrix / classical sum) --- */

/* hand-built classical commuting model: terms c_{sr} Z_s (x) Z_r (all diagonal).
 * Z (x) Z over |i_s i_r> is diag(1,-1,-1,1). Per-config energy E(b) = sum c z_s z_r,
 * z_i = 1 - 2 b_i. INDEPENDENT Z_classical = sum_b e^{-beta E(b)} (a 2^n loop). */
static void test_classical_config(char *summary)
{
    const double _Complex Z[4] = {1, 0, 0, -1};
    double _Complex ZZ[16];
    kron22(ZZ, Z, Z);

    int n = 4;
    /* a ring of 4 qubits: edges (0,1),(1,2),(2,3),(0,3) with distinct couplings. */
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
        /* INDEPENDENT classical sum over 2^n configs. */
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
        double Zd = rac_partition_Z_d(&H, beta);
        double rel = fabs(Zd - Zc) / Zc;
        if (rel > worst) worst = rel;
        assert(rel <= 1e-12 &&
               "classical: Z_d must equal the classical config sum to 1e-12");
        /* free energy of the classical model matches too. */
        double fd = rac_free_energy_d(&H, beta);
        assert(fabs(fd - (-(1.0 / beta) * log(Zc))) <= 1e-11 &&
               "classical: free energy matches -(1/beta) ln Z_classical");
    }
    sprintf(summary,
            "classical config oracle (4-qubit Ising ring c Z_s Z_r, beta in "
            "{0.1..5}): max rel |Z_d - sum_b e^{-b E(b)}|/Z = %.2e (<=1e-12)",
            worst);
}

/* ---- (4) OVERFLOW GUARD at large beta ------------------------------------- */

static void test_overflow_guard(char *summary)
{
    rac_term_t terms[3];
    rac_hamiltonian_t H;
    build_triangle(&H, terms);

    double beta = 800.0;
    /* the naive sum overflows: e^{-800*lambda_min} with lambda_min ~ -1 is e^{800}
     * = inf (> double max at exponent ~709). CONFIRM the independent naive oracle is
     * NON-FINITE at this beta (so the shift is doing real work, not a vacuous match);
     * a naive free energy -(1/beta) ln(naive Z) would then be non-finite too. */
    double Zn = naive_Z(&H, beta);
    assert(!isfinite(Zn) &&
           "overflow-guard: naive Z must be non-finite at beta=800 (the point)");

    /* the shifted FREE ENERGY stays finite (Z itself is genuinely ~e^{800}, so Z_d
     * may legitimately be +inf -- the overflow-safe quantity is ln Z / f). */
    double fd = rac_free_energy_d(&H, beta);
    assert(isfinite(fd) &&
           "overflow-guard: shifted free energy must stay finite at beta=800");

    /* analytic reference f = lambda_min - (1/beta) ln(sum e^{-beta(lam_k - lmin)}). */
    double w[16];
    spectrum(w, &H);
    double lmin = w[0];
    int dim = 1 << H.n;
    double tail = 0.0;
    for (int k = 0; k < dim; k++) tail += exp(-beta * (w[k] - lmin));
    double f_ref = lmin - log(tail) / beta;
    double d = fabs(fd - f_ref);
    assert(d <= 1e-9 &&
           "overflow-guard: f_d must match lmin - (1/beta) ln(shifted sum)");

    sprintf(summary,
            "overflow guard (triangle, beta=800): naive Z = %s (overflow), shifted "
            "free energy f_d = %.6f finite; |f_d - (lmin - ln(tail)/b)| = %.2e, "
            "lmin=%.4f", isinf(Zn) ? "+inf" : "nan", fd, d, lmin);
}

/* ---- (5) ROUNDED MODEL IS CLASSICAL --------------------------------------- */

static void test_rounded_is_classical(char *summary)
{
    rac_term_t terms[3];
    rac_hamiltonian_t H;
    build_triangle(&H, terms);
    rac_rounded_t out = {0};
    rac_round_hamiltonian_d(&out, &H, 1e-4);
    /* the rounded terms commute exactly (THE HEADLINE, eq:exact-commutation). */
    assert(out.max_pair_comm <= 1e-9 &&
           "rounded: Hhat must commute exactly before the classical-Z claim");

    const double betas[5] = {0.1, 0.5, 1.0, 2.0, 5.0};
    double worst = 0.0;
    for (int bi = 0; bi < 5; bi++) {
        double beta = betas[bi];
        double Zd = rac_partition_Z_d(&out.Hhat, beta);
        /* joint-eigenstate classical sum = naive sum over the commuting spectrum. */
        double Zc = naive_Z(&out.Hhat, beta);
        double rel = fabs(Zd - Zc) / Zc;
        if (rel > worst) worst = rel;
        assert(rel <= 1e-12 &&
               "rounded: Z_d(Hhat) = classical joint-eigenstate sum to 1e-12");
    }
    rac_rounded_clear(&out);
    sprintf(summary,
            "rounded model is classical (triangle Hhat, exactly commuting): "
            "max rel |Z_d - joint-eigenstate sum|/Z = %.2e (<=1e-12)", worst);
}

int main(void)
{
    char s1[512], s2[512], s3[512], s4[512], s5[512];
    test_brute_vs_shifted(s1);
    test_free_energy_relation(s2);
    test_classical_config(s3);
    test_overflow_guard(s4);
    test_rounded_is_classical(s5);
    printf("test_partition: all assertions passed\n");
    printf("  %s\n  %s\n  %s\n  %s\n  %s\n", s1, s2, s3, s4, s5);
    return 0;
}
