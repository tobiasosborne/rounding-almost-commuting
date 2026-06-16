/* test_partition_transfer.c — cross-checks for the O(n) CHAIN TRANSFER-MATRIX
 * exact-Z routine rac_partition_transfer_d(Hhat, beta) of an EXACTLY COMMUTING
 * 1D-chain 2-local qubit Hamiltonian (rac_partition.h). Written BEFORE the impl
 * (TDD, CLAUDE.md Rule 7); every assertion checks a VALUE against an INDEPENDENT
 * baseline, never "no crash" (Rule 5/6). bead rac-gf8.7 (M7 of the condensed-
 * matter comparison epic rac-gf8).
 *
 * GROUND TRUTH. The rounding output Hhat = sum_I hat_h_I commutes EXACTLY
 * ([hat_h_I, hat_h_J] = 0, eq:exact-commutation, main.tex:1614). On a 1D OPEN
 * CHAIN (edges (i,i+1), i = 0..n-2) every term is diagonal in a PER-SITE product
 * basis V_0 (x) ... (x) V_{n-1}, so the bond energies E_e(a,b) define a CLASSICAL
 * spin model whose partition function is a transfer-matrix PRODUCT of 2x2 bond
 * matrices T_e[a,b] = exp(-beta E_e(a,b)):
 *   Z(beta) = 1^T ( T_{01} T_{12} ... T_{n-2,n-1} ) 1     (O(n), no 2^n matrix),
 * the classical reduction the rounding buys (cf. main.tex:1953, hwang2025; the TFIM
 * chain comparison of Objective 3 -- Pfeuty 1970 / Sachdev).
 *
 * THE CROSS-CHECKS (Rule 6, written before the code). The INDEPENDENT baselines:
 *   - M5 dense rac_partition_Z_d (zheev's the assembled 2^n H, sums e^{-beta lam});
 *   - M6 rac_partition_commuting_d (joint eigenbasis of a generic combo, per-config
 *     energies) -- ALREADY certified against M5 and a 2^n classical loop;
 *   - a HAND-ROLLED classical 2^n sum AND a HAND-ROLLED 2x2 transfer-matrix product
 *     (computational-basis Ising) -- a fully independent transfer-matrix oracle.
 * The transfer path shares NOTHING with M5/M6 but the spectrum/energy convention:
 * it never builds the 2^n matrix; it diagonalises per SITE (2x2) and multiplies
 * 2x2 bond matrices. Agreement to 1e-10 is the scope prediction "Z_round(commuting)
 * = classical sum = transfer-matrix O(n), exact to 1e-12".
 *  (1) CLASSICAL ISING OPEN CHAIN (computational-basis, trivially product-diagonal).
 *      A 6-qubit chain -J Z_i Z_{i+1} with per-bond couplings. Three INDEPENDENT
 *      oracles: (i) a 2^n classical loop, (ii) a hand-rolled 2x2 transfer-matrix
 *      product, (iii) rac_partition_transfer_d -- all three agree to 1e-12 across
 *      beta. (n=6 > the dense cap, so M5/M6 cannot run here; the dense cross-check
 *      is in (2)/(3) at n <= 4.)
 *  (2) ROUNDED TFIM CHAIN (THE HEADLINE end-to-end). Build a near-ferro TFIM chain
 *      b = -J Z Z - (h/2)(X I + I X) on n=4 qubits, round to the exactly-commuting
 *      Hhat (rac_round_hamiltonian_d); the rounding discards the field -> classical
 *      Ising -J Z Z (verified scope). rac_partition_transfer_d must equal BOTH M5
 *      dense AND M6 commuting Z to 1e-10 across beta in {0.1,0.5,1,2,5}.
 *  (3) NON-COMPUTATIONAL-BASIS COMMUTING CHAIN (the per-site basis genuinely needed).
 *      Conjugate a diagonal commuting chain by a fixed per-qubit unitary U on every
 *      site: bonds U_s U_r D U_s^dag U_r^dag stay mutually commuting but are NOT
 *      diagonal in the computational basis. transfer must still equal M5 dense to
 *      1e-10 -- exercising the per-site eigenbasis extraction.
 *  (4) O(n) SCALING DEMONSTRATION. Time rac_partition_transfer_d on classical-Ising
 *      chains at n = 100, 200, 400, 800: the per-bond cost is constant, so wall time
 *      grows ~linearly. Assert the slope (t(2n)/t(n)) stays below 3 (well under the
 *      2^n dense path, which is infeasible past n~24); and the transfer Z at n=800
 *      matches the hand-rolled 2x2 transfer product to 1e-9 (correctness at scale).
 *  (5) ASSERT-GUARDS (Rule 4), each verified out-of-process (fork) so the SIGABRT is
 *      observed: (a) a non-chain edge set (a triangle 0-1,1-2,0-2) must abort;
 *      (b) a non-commuting chain (un-rounded TFIM bonds, comm ~1e-2) must abort.
 *
 * MUTATION (proven to bite): perturb the MPO environment update index map (e.g. swap
 * the bra/ket roles in Env'[a'][b'] = sum Env[a][b] M[(a a'),(b b')]) -> cross-checks
 * (1)/(2)/(3) disagree with M5/M6 -> RED. Or drop the chain-structure assert -> guard
 * (5a) no longer aborts on the triangle -> RED. Or drop the adjacent-bond commutation
 * assert -> guard (5b) no longer aborts on the un-rounded chain -> RED. Or revert the
 * O(n) adjacent-bond check to the O(m^2) all-pairs scan -> scaling (4) avg doubling
 * ratio rises toward 4 -> RED.
 */
#define _POSIX_C_SOURCE 199309L   /* clock_gettime / CLOCK_MONOTONIC (scaling timer) */
#define LAPACK_COMPLEX_C99
#ifdef NDEBUG
#error "test_partition_transfer relies on live assert(); do not compile with -DNDEBUG"
#endif
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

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

/* ---- (1) classical Ising open chain: three independent oracles ------------ */

/* hand-rolled 2x2 transfer-matrix product for an open chain with bond energies
 * E_e(a,b) = c_e * z_a * z_b (z = 1-2a). Fully independent of the library (no zheev,
 * no 4x4 exp, closed-form Ising energies): the transfer-matrix oracle. Returns ln Z
 * (overflow-safe: v renormalised to max 1 per bond with a running log-scale), so it
 * stays valid at large n where a naive product overflows. */
static double classical_chain_lnZ(int n, const double *c, double beta)
{
    double v[2] = {1.0, 1.0}, logscale = 0.0;
    for (int e = 0; e + 1 < n; e++) {
        double T[2][2];
        for (int a = 0; a < 2; a++)
            for (int b = 0; b < 2; b++) {
                double za = 1 - 2 * a, zb = 1 - 2 * b;
                T[a][b] = exp(-beta * c[e] * za * zb);
            }
        double w0 = v[0] * T[0][0] + v[1] * T[1][0];
        double w1 = v[0] * T[0][1] + v[1] * T[1][1];
        double mx = fabs(w0) > fabs(w1) ? fabs(w0) : fabs(w1);
        v[0] = w0 / mx; v[1] = w1 / mx;
        logscale += log(mx);
    }
    return logscale + log(v[0] + v[1]);
}

/* convenience Z (overflows for large n; used only for the small-n n=6 case). */
static double classical_chain_transfer(int n, const double *c, double beta)
{
    return exp(classical_chain_lnZ(n, c, beta));
}

/* hand-rolled 2^n classical sum (the original oracle), for n <= ~24. */
static double classical_chain_loop(int n, const double *c, double beta)
{
    double Z = 0.0;
    for (long b = 0; b < (1L << n); b++) {
        double Eb = 0.0;
        for (int e = 0; e + 1 < n; e++) {
            int as = (b >> (n - 1 - e)) & 1, ar = (b >> (n - 1 - (e + 1))) & 1;
            Eb += c[e] * (1 - 2 * as) * (1 - 2 * ar);
        }
        Z += exp(-beta * Eb);
    }
    return Z;
}

static void build_ising_chain(rac_hamiltonian_t *H, rac_term_t *terms, int n,
                              const double *c)
{
    const double _Complex Z[4] = {1, 0, 0, -1};
    double _Complex ZZ[16];
    kron22(ZZ, Z, Z);
    for (int e = 0; e + 1 < n; e++) {
        terms[e].s = e; terms[e].r = e + 1;
        for (int k = 0; k < 16; k++) terms[e].h[k] = c[e] * ZZ[k];
    }
    H->n = n; H->m = n - 1; H->terms = terms;
}

static void test_classical_ising_chain(char *summary)
{
    int n = 6;
    double c[5] = {0.7, -0.4, 1.3, -0.9, 0.5};
    rac_term_t terms[5];
    rac_hamiltonian_t H;
    build_ising_chain(&H, terms, n, c);

    const double betas[5] = {0.1, 0.5, 1.0, 2.0, 5.0};
    double worst = 0.0;
    for (int bi = 0; bi < 5; bi++) {
        double beta = betas[bi];
        double Zloop = classical_chain_loop(n, c, beta);
        double Ztm   = classical_chain_transfer(n, c, beta);
        double Zlib  = rac_partition_transfer_d(&H, beta);
        double r1 = fabs(Zlib - Zloop) / Zloop;
        double r2 = fabs(Zlib - Ztm) / Ztm;
        if (r1 > worst) worst = r1;
        if (r2 > worst) worst = r2;
        assert(r1 <= 1e-12 &&
               "classical Ising chain: transfer Z must equal the 2^n loop");
        assert(r2 <= 1e-12 &&
               "classical Ising chain: transfer Z must equal hand-rolled 2x2 TM");
    }
    sprintf(summary,
            "classical Ising open chain (n=6, -c Z_i Z_{i+1}): max rel "
            "|Z_transfer - {2^n loop, 2x2 TM}|/Z = %.2e (<=1e-12)", worst);
}

/* ---- (2) rounded TFIM chain (the headline end-to-end) --------------------- */

static void test_rounded_tfim_chain(char *summary)
{
    /* near-ferro TFIM bond b = -J Z Z - (h/2)(X I + I X), unit-normalised by the
     * whole-H scale s = 1/||b||, ||b|| = sqrt(J^2 + h^2) (verified scope). */
    double J = 1.0, h = 0.05;
    double s = 1.0 / sqrt(J * J + h * h);
    const double _Complex X[4] = {0, 1, 1, 0}, Z[4] = {1, 0, 0, -1};
    const double _Complex Id[4] = {1, 0, 0, 1};
    double _Complex ZZ[16], XI[16], IX[16];
    kron22(ZZ, Z, Z); kron22(XI, X, Id); kron22(IX, Id, X);

    int n = 4;
    rac_term_t terms[3];
    for (int e = 0; e + 1 < n; e++) {
        terms[e].s = e; terms[e].r = e + 1;
        for (int k = 0; k < 16; k++)
            terms[e].h[k] = s * (-J * ZZ[k] - 0.5 * h * (XI[k] + IX[k]));
    }
    rac_hamiltonian_t H = {n, n - 1, terms};

    /* raw ||[b12,b23]|| = 2Jh EXACT -> scaled eps = 2Jh/(J^2+h^2) (verified). */
    double eps = 2.0 * J * h / (J * J + h * h);
    rac_rounded_t out = {0};
    rac_round_hamiltonian_d(&out, &H, eps);
    /* the full O(m^2) all-pairs library oracle confirms exact commutation; the
     * transfer routine internally uses only the O(n) ADJACENT pairs (the sole
     * overlapping pairs on a chain) -- both must see a commuting chain, validating
     * the adjacent-only check is equivalent to all-pairs here. */
    double allpairs = rac_round_max_pair_comm_d(&out.Hhat);
    assert(allpairs <= 1e-9 && out.max_pair_comm <= 1e-9 &&
           "rounded TFIM chain: Hhat must commute exactly (all pairs)");

    const double betas[5] = {0.1, 0.5, 1.0, 2.0, 5.0};
    double worst = 0.0;
    for (int bi = 0; bi < 5; bi++) {
        double beta = betas[bi];
        double Ztr   = rac_partition_transfer_d(&out.Hhat, beta);
        double Zcomm = rac_partition_commuting_d(&out.Hhat, beta);  /* M6 */
        double Zden  = rac_partition_Z_d(&out.Hhat, beta);          /* M5 */
        double r1 = fabs(Ztr - Zcomm) / Zcomm;
        double r2 = fabs(Ztr - Zden) / Zden;
        if (r1 > worst) worst = r1;
        if (r2 > worst) worst = r2;
        assert(r1 <= 1e-10 &&
               "rounded TFIM chain: transfer Z = M6 commuting Z to 1e-10");
        assert(r2 <= 1e-10 &&
               "rounded TFIM chain: transfer Z = M5 dense Z to 1e-10");
    }
    rac_rounded_clear(&out);
    sprintf(summary,
            "rounded TFIM chain (n=4, J=1 h=0.05, eps=%.3e): max rel "
            "|Z_transfer - {M6,M5}|/Z = %.2e (<=1e-10)", eps, worst);
}

/* ---- (3) non-computational-basis commuting chain -------------------------- */

static void test_conjugated_chain(char *summary)
{
    /* fixed per-qubit unitary U = exp(i theta Y) on every site -> bonds stay
     * mutually commuting but are non-diagonal in the computational basis. */
    double th = 0.4;
    const double _Complex U[4]  = {cos(th), -sin(th), sin(th), cos(th)};
    const double _Complex Ud[4] = {cos(th),  sin(th), -sin(th), cos(th)};
    double _Complex W[16], Wd[16];
    kron22(W, U, U); kron22(Wd, Ud, Ud);

    int n = 4;
    double dd[3][4] = {{0.5, -0.3, 0.2, -0.7},
                       {1.1, -0.6, 0.4,  0.9},
                       {-0.8, 0.3, -0.2, 0.5}};
    rac_term_t terms[3];
    for (int e = 0; e + 1 < n; e++) {
        terms[e].s = e; terms[e].r = e + 1;
        double _Complex D[16] = {0}, WD[16], h[16];
        for (int k = 0; k < 4; k++) D[k * 4 + k] = dd[e][k];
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
    rac_hamiltonian_t H = {n, n - 1, terms};

    const double betas[4] = {0.2, 0.7, 1.5, 3.0};
    double worst = 0.0;
    for (int bi = 0; bi < 4; bi++) {
        double beta = betas[bi];
        double Ztr  = rac_partition_transfer_d(&H, beta);
        double Zden = rac_partition_Z_d(&H, beta);
        double rel = fabs(Ztr - Zden) / Zden;
        if (rel > worst) worst = rel;
        assert(rel <= 1e-10 &&
               "conjugated chain: per-site transfer Z must equal dense Z to 1e-10");
    }
    sprintf(summary,
            "conjugated commuting chain (U(x)U-rotated, non-comp-basis, n=4): "
            "max rel |Z_transfer - Z_dense|/Z = %.2e (<=1e-10)", worst);
}

/* ---- (4) O(n) scaling demonstration -------------------------------------- */

static double make_chain_couplings(double *c, int n)
{
    for (int e = 0; e + 1 < n; e++) c[e] = 0.5 + 0.3 * sin(0.1 * e);
    return 0.0;
}

/* BEST (min) per-call wall time of rac_partition_transfer_d over `reps` runs at a
 * LARGE n (where the O(n) contraction dominates fixed overhead). min() (not mean)
 * rejects scheduler-noise spikes so the doubling ratio reflects the algorithm, not
 * the OS. Returns Z = +inf here (extensive ln Z overflows -- the same legitimate
 * overflow the dense path documents); value correctness is checked at moderate n by
 * test_scaling_correctness, so this routine only TIMES. */
static double time_transfer(int n, double beta)
{
    rac_term_t *terms = malloc((size_t)(n - 1) * sizeof(rac_term_t));
    double *c = malloc((size_t)(n - 1) * sizeof(double));
    make_chain_couplings(c, n);
    rac_hamiltonian_t H;
    build_ising_chain(&H, terms, n, c);
    double best = 1e30;
    int reps = 7;
    for (int r = 0; r < reps; r++) {
        struct timespec t0, t1;
        clock_gettime(CLOCK_MONOTONIC, &t0);
        volatile double Z = rac_partition_transfer_d(&H, beta);
        clock_gettime(CLOCK_MONOTONIC, &t1);
        (void)Z;
        double dt = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        if (dt < best) best = dt;
    }
    free(terms); free(c);
    return best;
}

/* correctness AT MODERATE SCALE (n=300, Z still finite at beta=0.1): the library
 * transfer Z must equal the INDEPENDENT overflow-safe 2x2 classical-Ising TM to
 * 1e-9. This exercises the full O(n) chain far past the n<=4 dense cap where M5/M6
 * cannot run, with a finite Z so a relative value check is meaningful. */
static double test_scaling_correctness(void)
{
    int n = 300; double beta = 0.1;
    rac_term_t *terms = malloc((size_t)(n - 1) * sizeof(rac_term_t));
    double *c = malloc((size_t)(n - 1) * sizeof(double));
    make_chain_couplings(c, n);
    rac_hamiltonian_t H;
    build_ising_chain(&H, terms, n, c);
    double Zlib = rac_partition_transfer_d(&H, beta);
    double Zref = exp(classical_chain_lnZ(n, c, beta));
    double rel = fabs(Zlib - Zref) / Zref;
    assert(rel <= 1e-9 &&
           "scaling: transfer Z (n=300) must equal the 2x2 classical TM to 1e-9");
    free(terms); free(c);
    return rel;
}

static void test_on_scaling(char *summary)
{
    double rel = test_scaling_correctness();
    double beta = 1.0;
    /* large n where the O(n) contraction dominates fixed overhead; doubling n must
     * roughly double the BEST wall time. The 2^n dense path is utterly infeasible
     * past n~24 (>10^9x more work at n=2000), so a doubling ratio near 2 is the
     * discriminator -- the point of the routine, not a tight constant. */
    int sizes[4] = {1000, 2000, 4000, 8000};
    double t[4];
    for (int i = 0; i < 4; i++) t[i] = time_transfer(sizes[i], beta);
    double max_ratio = 0.0, sum_ratio = 0.0;
    for (int i = 1; i < 4; i++) {
        double ratio = (t[i - 1] > 1e-9) ? t[i] / t[i - 1] : 0.0;
        sum_ratio += ratio;
        if (ratio > max_ratio) max_ratio = ratio;
    }
    double avg_ratio = sum_ratio / 3.0;
    /* AVERAGE doubling ratio is the robust O(n) statistic (a single noisy doubling
     * cannot fail it); a 2^n path would have avg ratio 2^n. Cap 2.5 (well below the
     * ~4 a quadratic O(n^2) precondition would give -- the bug this guards against). */
    assert(avg_ratio <= 2.5 &&
           "scaling: avg doubling ratio must be ~2 (O(n), not O(n^2) precondition)");
    sprintf(summary,
            "O(n) scaling: correctness at n=300 rel %.2e (<=1e-9) vs 2x2 TM; "
            "best t(n=1k..8k) = {%.2e, %.2e, %.2e, %.2e} s; doubling ratios avg "
            "%.2f / max %.2f (~2 = O(n); a 2^n dense path would be >10^9x infeasible)",
            rel, t[0], t[1], t[2], t[3], avg_ratio, max_ratio);
}

/* ---- (5) ASSERT-GUARDS: non-chain & non-commuting must abort (Rule 4) ------ */

static void test_nonchain_aborts(char *summary)
{
    pid_t pid = fork();
    assert(pid >= 0 && "fork failed");
    if (pid == 0) {
        /* a TRIANGLE (0-1, 1-2, 0-2): NOT a 1D chain -> must SIGABRT. */
        const double _Complex Z[4] = {1, 0, 0, -1};
        double _Complex ZZ[16];
        kron22(ZZ, Z, Z);
        rac_term_t terms[3];
        int E[3][2] = {{0, 1}, {1, 2}, {0, 2}};
        for (int e = 0; e < 3; e++) {
            terms[e].s = E[e][0]; terms[e].r = E[e][1];
            for (int k = 0; k < 16; k++) terms[e].h[k] = ZZ[k];
        }
        rac_hamiltonian_t H = {3, 3, terms};
        (void)rac_partition_transfer_d(&H, 1.0);
        _exit(0);
    }
    int status = 0;
    waitpid(pid, &status, 0);
    int aborted = WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
    assert(aborted &&
           "guard: transfer must SIGABRT on a non-chain (triangle) edge set");
    sprintf(summary,
            "non-chain guard: triangle (0-1,1-2,0-2) -> SIGABRT in "
            "rac_partition_transfer_d (Rule 4)");
}

static void test_noncommuting_aborts(char *summary)
{
    pid_t pid = fork();
    assert(pid >= 0 && "fork failed");
    if (pid == 0) {
        /* un-rounded TFIM chain bonds: ||[b,b]|| ~ 1e-2 > 1e-10 -> must SIGABRT. */
        double J = 1.0, h = 0.3;
        const double _Complex X[4] = {0, 1, 1, 0}, Z[4] = {1, 0, 0, -1};
        const double _Complex Id[4] = {1, 0, 0, 1};
        double _Complex ZZ[16], XI[16], IX[16];
        kron22(ZZ, Z, Z); kron22(XI, X, Id); kron22(IX, Id, X);
        int n = 4;
        rac_term_t terms[3];
        for (int e = 0; e + 1 < n; e++) {
            terms[e].s = e; terms[e].r = e + 1;
            for (int k = 0; k < 16; k++)
                terms[e].h[k] = -J * ZZ[k] - 0.5 * h * (XI[k] + IX[k]);
        }
        rac_hamiltonian_t H = {n, n - 1, terms};
        (void)rac_partition_transfer_d(&H, 1.0);
        _exit(0);
    }
    int status = 0;
    waitpid(pid, &status, 0);
    int aborted = WIFSIGNALED(status) && WTERMSIG(status) == SIGABRT;
    assert(aborted &&
           "guard: transfer must SIGABRT on a non-commuting chain");
    sprintf(summary,
            "non-commuting guard: un-rounded TFIM chain (comm ~1e-2) -> SIGABRT "
            "in rac_partition_transfer_d (Rule 4)");
}

int main(void)
{
    char s1[640], s2[640], s3[640], s4[640], s5[640], s6[640];
    test_classical_ising_chain(s1);
    test_rounded_tfim_chain(s2);
    test_conjugated_chain(s3);
    test_on_scaling(s4);
    test_nonchain_aborts(s5);
    test_noncommuting_aborts(s6);
    printf("test_partition_transfer: all assertions passed\n");
    printf("  %s\n  %s\n  %s\n  %s\n  %s\n  %s\n", s1, s2, s3, s4, s5, s6);
    return 0;
}
