/* rac_comham.c — double-path of lem:com-ham-fast (main.tex:1959, folklore). An
 * APPLICATION layer: the time-evolution of an O(1)-local COMMUTING Hamiltonian
 * factors into a product of term exponentials. It composes the FROZEN assembly
 * (rac_aclh_assemble_full_d) and op-norm (rac_opnxn_opnorm_herm_d) with dense
 * matrix exponentials (LAPACK; Law 2 — diagonalise + exponentiate eigenvalues,
 * NEVER a hand-rolled expm/Pade). No new bound of its own beyond the EXACT
 * factorization oracle. The arb (certified-residual) path lives in
 * rac_comham_arb.c (Rule 10, <=200 LOC/file).
 *
 * GROUND TRUTH (main.tex:1968, VERBATIM core): for COMMUTING H = sum_i h_i,
 *      e^{iHt} = e^{i sum_i h_i t} = prod_i e^{i h_i t}.
 * EXACT because [h_i,h_j]=0 (e^{A+B}=e^A e^B iff [A,B]=0). The gate count
 * O(m poly(log(m/delta), log t)) is EXTERNAL (Solovay-Kitaev [dawson2006solovay]).
 *
 * REALIZATION.
 *   rac_comham_unitary_d:  M = U diag(lambda) U^dag (LAPACKE_zheev('V')) =>
 *     e^{i M t} = U diag(e^{i lambda t}) U^dag. ASSERT U U^dag = I (unitary, Rule 4).
 *   rac_comham_term_product_d:  lift each term to 2^n, exponentiate, MULTIPLY in
 *     stored order P = e^{i lift h_{m-1} t} ... e^{i lift h_0 t}. ASSERT P unitary.
 *   rac_comham_opnorm_general_d:  ||D|| = sqrt(lambda_max(D^dag D)) (D^dag D PSD =>
 *     rac_opnxn_opnorm_herm_d). The GENERAL singular-value op-norm (D not Hermitian).
 *   rac_comham_factorize_d:  build e^{iHt} (full) and prod e^{ih_i t} (product),
 *     residual = ||full - product|| (op-norm of the difference), max_pair_comm =
 *     rac_round_max_pair_comm_d(H). When require_commuting: ASSERT input commutes
 *     AND residual ~0 (the exact oracle). Else run on any H (the non-vacuity probe).
 *   rac_comham_sk_gate_count:  the EXTERNAL SK estimate (documented, NOT proved).
 *
 * EXTERNAL BOUNDARY. The Solovay-Kitaev / Dawson-Nielsen synthesis is cited, NOT
 * reproved (FINDINGS §F1). We compute the per-term e^{i h_i t} to MACHINE precision
 * (the proof's "finite precision" computation) and certify the FACTORIZATION; the
 * finite-gate realization of each factor and its gate count is the external piece,
 * returned only as a documented estimate (rac_comham_sk_gate_count).
 *
 * MUTATION GUARDS (Rule 7; flipped by the harness, must go RED on the test's
 * INDEPENDENT factorization oracle, then restored):
 *   MUTANT_DROP_FACTOR:  use only the FIRST term's exponential e^{i lift h_0 t}
 *                        as the "product" -> residual >> 0 on commuting H -> RED.
 *   MUTANT_NO_I:         drop the i in e^{i M t} (use e^{M t}, non-unitary) ->
 *                        the U U^dag = I assert fires / residual vs oracle diverges.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): asserts 1 <= n <= RAC_ACLH_MAX_QUBITS, m >= 1,
 * each term Hermitian + support 0 <= s < r < n, the FULL and PRODUCT unitaries are
 * unitary, and (when require_commuting) the input commutes + the factorization is
 * exact. Returns VALUES the test pins (Rule 5).
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_comham.h"
#include "rac/rac_opnxn.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

#include <lapacke.h>

static int is_herm(const double _Complex *A, int dim)
{
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            if (cabs(A[i * dim + j] - conj(A[j * dim + i])) > 1e-9) return 0;
    return 1;
}

/* ASSERT U is unitary: U U^dag = I to ~1e-10. */
static void assert_unitary(const double _Complex *U, int dim)
{
    double worst = 0.0;
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < dim; k++) acc += U[i * dim + k] * conj(U[j * dim + k]);
            double tgt = (i == j) ? 1.0 : 0.0;
            double d = cabs(acc - tgt);
            if (d > worst) worst = d;
        }
    assert(worst < 1e-10 && "rac_comham: e^{iMt} must be unitary (U U^dag = I)");
}

void rac_comham_unitary_d(double _Complex *U, const double _Complex *H_full,
                          int dim, double t)
{
    assert(U != NULL && H_full != NULL && "rac_comham: null argument");
    assert(dim >= 1 && "rac_comham: dim >= 1");
    assert(is_herm(H_full, dim) && "rac_comham: H_full must be Hermitian");

    double _Complex *A = malloc((size_t)dim * dim * sizeof(*A));
    double *w = malloc((size_t)dim * sizeof(double));
    assert(A != NULL && w != NULL && "rac_comham: allocation failed");
    for (int k = 0; k < dim * dim; k++) A[k] = H_full[k];
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'U', dim, A, dim, w);
    assert(info == 0 && "rac_comham: zheev('V') failed");

    /* e^{i M t} = U diag(e^{i lambda t}) U^dag (A[i*dim+k] = U_{ik}). */
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < dim; k++) {
#ifdef MUTANT_NO_I
                double _Complex ph = cexp(w[k] * t);     /* MUTATION: missing i */
#else
                double _Complex ph = cexp(I * w[k] * t);
#endif
                acc += A[i * dim + k] * ph * conj(A[j * dim + k]);
            }
            U[i * dim + j] = acc;
        }
    free(A); free(w);
    assert_unitary(U, dim);
}

void rac_comham_term_product_d(double _Complex *P, const rac_hamiltonian_t *H,
                               double t)
{
    assert(P != NULL && H != NULL && "rac_comham: null argument");
    int n = H->n, m = H->m, dim = 1 << n;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS && "rac_comham: n out of range");
    assert(m >= 1 && "rac_comham: m >= 1");

    double _Complex *fac = malloc((size_t)dim * dim * sizeof(*fac));
    double _Complex *tmp = malloc((size_t)dim * dim * sizeof(*tmp));
    double _Complex *lift = malloc((size_t)dim * dim * sizeof(*lift));
    assert(fac && tmp && lift && "rac_comham: allocation failed");

    for (int k = 0; k < dim * dim; k++) P[k] = 0.0;
    for (int i = 0; i < dim; i++) P[i * dim + i] = 1.0;          /* identity */

#ifdef MUTANT_DROP_FACTOR
    int m_eff = 1;                            /* MUTATION: only the first factor */
#else
    int m_eff = m;
#endif
    /* P = e^{i lift h_{m-1} t} ... e^{i lift h_0 t} (left-multiply each factor). */
    for (int idx = 0; idx < m_eff; idx++) {
        /* lift term idx into the 2^n space via a 1-term Hamiltonian. */
        rac_term_t one = H->terms[idx];
        assert(0 <= one.s && one.s < one.r && one.r < n &&
               "rac_comham: term support 0<=s<r<n");
        rac_hamiltonian_t H1 = {n, 1, &one};
        rac_aclh_assemble_full_d(lift, &H1);
        rac_comham_unitary_d(fac, lift, dim, t);                /* e^{i lift t} */
        for (int i = 0; i < dim; i++)
            for (int j = 0; j < dim; j++) {
                double _Complex acc = 0;
                for (int k = 0; k < dim; k++)
                    acc += fac[i * dim + k] * P[k * dim + j];    /* fac * P */
                tmp[i * dim + j] = acc;
            }
        for (int k = 0; k < dim * dim; k++) P[k] = tmp[k];
    }
    free(fac); free(tmp); free(lift);
    assert_unitary(P, dim);
}

double rac_comham_opnorm_general_d(const double _Complex *D, int dim)
{
    assert(D != NULL && "rac_comham: null argument");
    assert(dim >= 1 && "rac_comham: dim >= 1");
    /* G = D^dag D (Hermitian PSD); ||D|| = sqrt(lambda_max(G)). */
    double _Complex *G = malloc((size_t)dim * dim * sizeof(*G));
    assert(G != NULL && "rac_comham: allocation failed");
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < dim; k++)
                acc += conj(D[k * dim + i]) * D[k * dim + j];
            G[i * dim + j] = acc;
        }
    double lmax = rac_opnxn_opnorm_herm_d(G, dim);   /* PSD => max|eig| = max eig */
    free(G);
    return sqrt(lmax > 0.0 ? lmax : 0.0);
}

double rac_comham_factorize_d(rac_comham_t *out, double _Complex *prod_out,
                              const rac_hamiltonian_t *H, double t,
                              int require_commuting,
                              double comm_tol, double res_tol)
{
    assert(out != NULL && prod_out != NULL && H != NULL && "rac_comham: null arg");
    int n = H->n, dim = 1 << n;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS && "rac_comham: n out of range");
    assert(H->m >= 1 && "rac_comham: m >= 1");
    for (int e = 0; e < H->m; e++)
        assert(is_herm(H->terms[e].h, 4) && "rac_comham: each term Hermitian");

    out->t = t;
    /* the input commutator (commuting <=> ~0): the FROZEN headline residual. */
    out->max_pair_comm = rac_round_max_pair_comm_d(H);
    out->commuting = (out->max_pair_comm <= comm_tol) ? 1 : 0;

    /* FULL e^{i H_full t}. */
    double _Complex *Hfull = malloc((size_t)dim * dim * sizeof(*Hfull));
    double _Complex *Ufull = malloc((size_t)dim * dim * sizeof(*Ufull));
    assert(Hfull && Ufull && "rac_comham: allocation failed");
    rac_aclh_assemble_full_d(Hfull, H);
    rac_comham_unitary_d(Ufull, Hfull, dim, t);

    /* PRODUCT prod_i e^{i (lift h_i) t}. */
    rac_comham_term_product_d(prod_out, H, t);

    /* residual = ||full - product||. */
    for (int k = 0; k < dim * dim; k++) Hfull[k] = Ufull[k] - prod_out[k];
    out->residual = rac_comham_opnorm_general_d(Hfull, dim);
    free(Hfull); free(Ufull);

    if (require_commuting) {
        /* THE EXACT ORACLE (main.tex:1968): commuting => factorization exact. */
        assert(out->commuting &&
               "rac_comham: require_commuting but input does NOT commute");
        assert(out->residual <= res_tol &&
               "rac_comham: commuting input => e^{iHt} = prod e^{ih_i t} (residual ~0)");
    }
    return out->residual;
}

double rac_comham_sk_gate_count(int m, double delta, double t)
{
    /* EXTERNAL (Solovay-Kitaev [dawson2006solovay]; main.tex:1970-1972), DOCUMENTED
     * not proved. Each of the m local factors is synthesized to error delta/(100 m)
     * [main.tex:1972]; Dawson-Nielsen gives O(log^c(1/eps)) gates per factor with
     * c ~ 3.97 (the published constant). The log t dependence enters because larger
     * t needs more precision on the rotation angle (poly(log t)). We return the
     * concrete scaling m * (log(100 m / delta))^c * (1 + log(1 + |t|)) so the test
     * can pin the SHAPE (positive; grows in m; grows as delta shrinks), NOT the
     * value (the constant is asymptotic; we do not claim to certify SK). */
    assert(m >= 1 && "rac_comham_sk: m >= 1");
    assert(delta > 0.0 && delta < 1.0 && "rac_comham_sk: 0 < delta < 1");
    assert(t >= 0.0 && "rac_comham_sk: t >= 0");
    const double c = 3.97;                          /* Dawson-Nielsen exponent */
    double per_eps = 100.0 * (double)m / delta;     /* 1 / (delta/100m) */
    double per_term = pow(log(per_eps), c);
    double tfac = 1.0 + log(1.0 + t);               /* poly(log t) shape */
    return (double)m * per_term * tfac;
}
