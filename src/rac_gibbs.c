/* rac_gibbs.c — double-path of thm:gibbs-reduction (main.tex:1935, UNLABELED) +
 * the prop:continuity (main.tex:1925, Capel, EXTERNAL) numeric sanity-check. An
 * APPLICATION layer: it composes THE HEADLINE rounding (rac_round_hamiltonian_d,
 * thm:transforming-hamiltonian) with a dense Gibbs-state builder (LAPACK; Law 2 —
 * diagonalise + exponentiate eigenvalues, NEVER a hand-rolled expm). No new bound
 * of its own: the only inequality is the EXTERNAL Capel one, which we VERIFY (a
 * numeric witness), not reprove. The arb scalar-budget certificate lives in
 * rac_gibbs_arb.c (Rule 10, <=200 LOC/file).
 *
 * GROUND TRUTH (main.tex:1909-1949, VERBATIM core):
 *   rho_beta(H) = e^{-beta H}/Tr[e^{-beta H}]  (eq:Gibbs-state @1909);
 *   prop:continuity: || rho_beta(H) - rho_beta(Hhat) ||_1 <= e^{2 beta ||H-Hhat||} - 1;
 *   thm:gibbs-reduction: 216 m eps^{1/6} <= ln(1+delta/2)/2beta => (H,beta,delta)
 *   reduces to (Hhat,beta,delta/2), error delta/2 + delta/2 = delta.
 *
 * REALIZATION.
 *   rac_gibbs_state_d:  H_full = U diag(lambda) U^dag (LAPACKE_zheev('V')) =>
 *     e^{-beta H} = U diag(e^{-beta lambda}) U^dag, normalised by Z = sum e^{-beta
 *     lambda}. Shift by lambda_min before exp (e^{-beta(lambda-lambda_min)} in
 *     [0,1], cancels in the ratio) to avoid overflow at large beta*||H||.
 *   rac_gibbs_trace_norm_d:  Hermitian A => ||A||_1 = sum_k |mu_k| (zheev('N')).
 *   rac_gibbs_continuity_check_d:  assemble H_full, Hhat_full; build both Gibbs
 *     states; dist = ||rho(H)-rho(Hhat)||_1; rhs = e^{2 beta ||H-Hhat||}-1; ASSERT
 *     dist <= rhs (Capel, VERIFIED); return rhs - dist >= 0.
 *   rac_gibbs_reduction_d:  round H -> Hhat (THE HEADLINE); rounding_err =
 *     ||H-Hhat||; capel_rhs = e^{2 beta rounding_err}-1; gibbs_dist measured;
 *     param_ok = (216 m eps^{1/6} <= ln(1+delta/2)/2beta); total_err = delta/2 +
 *     capel_rhs; when param_ok ASSERT capel_rhs <= delta/2 and total_err <= delta.
 *
 * EXTERNAL BOUNDARY. prop:continuity is Capel 2025 [Prop 15] (FINDINGS §F1):
 * cited, NOT reproved. We numerically VERIFY the inequality on concrete witnesses
 * (a witness cannot prove an operator inequality) and certify the SCALAR budget it
 * feeds. The Gibbs SAMPLER for Hhat is a BLACK BOX (the reduction is the budget).
 *
 * MUTATION GUARDS (Rule 7; flipped by the harness, must go RED on the test's
 * INDEPENDENT factor-2 / trace-norm oracle, then restored):
 *   MUTANT_NO_FACTOR2:  e^{beta||.||}-1 instead of e^{2 beta||.||}-1 in the Capel
 *                       RHS -> rhs too SMALL -> dist <= rhs fails on a witness.
 *   MUTANT_FROB_NORM:   ||.||_2 (Frobenius) instead of ||.||_1 (trace) in the Gibbs
 *                       distance -> distance differs from the oracle -> margin
 *                       mismatch / Capel check fails.
 *
 * THE eps=0 BOUNDARY (FINDINGS §F2; the theorem hypothesis is eps>0 via
 * thm:transforming-hamiltonian). rac_gibbs_reduction_d special-cases eps == 0.0:
 * Hhat = H (identity round, no rac_round call which asserts eps>0), rounding_err 0,
 * gibbs_dist 0, capel_rhs 0, param_ok 1 for all beta,delta.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): asserts beta > 0, delta > 0, 0 <= eps <= 1,
 * 1 <= n <= RAC_ACLH_MAX_QUBITS, rho a valid density matrix, the Capel inequality,
 * and (when param_ok) the budget accounting.
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_gibbs.h"
#include "rac/rac_opnxn.h"
#include "rac_partition_internal.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

#include <lapacke.h>

/* Eigenvalue-noise slack for the Capel/budget asserts: the dense Gibbs state and
 * trace norm carry ~1e-12 LAPACK noise; allow a small absolute slack so a boundary
 * witness does not spuriously fire (still RED on a real factor-2/norm violation). */
#define RAC_GIBBS_TOL 1e-9

static int is_herm(const double _Complex *A, int dim)
{
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++)
            if (cabs(A[i * dim + j] - conj(A[j * dim + i])) > 1e-9) return 0;
    return 1;
}

void rac_gibbs_state_d(double _Complex *rho, const double _Complex *H_full,
                       int dim, double beta)
{
    assert(rho != NULL && H_full != NULL && "rac_gibbs: null argument");
    assert(dim >= 1 && "rac_gibbs: dim >= 1");
    assert(beta > 0.0 && "rac_gibbs: beta > 0 (prop:continuity / thm:gibbs)");
    assert(is_herm(H_full, dim) && "rac_gibbs: H_full must be Hermitian");

    /* H_full = U diag(w) U^dag, U columns in A after zheev('V'). zheev clobbers A. */
    double _Complex *A = malloc((size_t)dim * dim * sizeof(*A));
    double *w = malloc((size_t)dim * sizeof(double));
    assert(A != NULL && w != NULL && "rac_gibbs: allocation failed");
    for (int k = 0; k < dim * dim; k++) A[k] = H_full[k];
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'V', 'U', dim, A, dim, w);
    assert(info == 0 && "rac_gibbs: zheev('V') failed");

    /* Overflow-safe Boltzmann weights via the SHARED lambda_min-shifted primitive
     * (rac_partition_internal.h, factored out so the partition path and the Gibbs
     * state use ONE implementation): p_k = e^{-beta(w_k - lmin)} in (0,1]; the shift
     * cancels in p_k/Z. */
    double *p = malloc((size_t)dim * sizeof(double));
    assert(p != NULL && "rac_gibbs: allocation failed");
    (void)rac_part_boltzmann_shifted(p, w, dim, beta);  /* fills p, returns lmin */
    double Z = 0.0;
    for (int k = 0; k < dim; k++) Z += p[k];
    assert(Z > 0.0 && "rac_gibbs: partition function must be positive");

    /* rho = U diag(p/Z) U^dag (row-major; A[i*dim+k] = U_{ik}). */
    for (int i = 0; i < dim; i++)
        for (int j = 0; j < dim; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < dim; k++)
                acc += A[i * dim + k] * (p[k] / Z) * conj(A[j * dim + k]);
            rho[i * dim + j] = acc;
        }
    free(A); free(w); free(p);

    /* rho is a valid density matrix: Hermitian, trace 1, PSD (eigenvalues p_k/Z>0).
     * Assert the two cheap invariants here (Rule 4); PSD is structural (p_k>0). */
    double _Complex tr = 0;
    for (int k = 0; k < dim; k++) tr += rho[k * dim + k];
    assert(cabs(tr - 1.0) < 1e-10 && "rac_gibbs: Tr[rho] must be 1");
    assert(is_herm(rho, dim) && "rac_gibbs: rho must be Hermitian");
}

double rac_gibbs_trace_norm_d(const double _Complex *A, int dim)
{
    assert(A != NULL && "rac_gibbs: null argument");
    assert(dim >= 1 && "rac_gibbs: dim >= 1");
    assert(is_herm(A, dim) && "rac_gibbs: trace-norm input must be Hermitian");
#ifdef MUTANT_FROB_NORM
    /* MUTATION: Frobenius (||.||_2) instead of trace (||.||_1) norm. The test's
     * independent oracle uses the trace norm, so this disagrees -> RED. */
    double s2 = 0.0;
    for (int k = 0; k < dim * dim; k++) s2 += creal(A[k] * conj(A[k]));
    return sqrt(s2);
#else
    /* ||A||_1 = sum_k |mu_k(A)| for Hermitian A (real spectrum), via zheev('N'). */
    double _Complex *cp = malloc((size_t)dim * dim * sizeof(*cp));
    double *w = malloc((size_t)dim * sizeof(double));
    assert(cp != NULL && w != NULL && "rac_gibbs: allocation failed");
    for (int k = 0; k < dim * dim; k++) cp[k] = A[k];
    int info = LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', dim, cp, dim, w);
    assert(info == 0 && "rac_gibbs: zheev('N') failed");
    double s = 0.0;
    for (int k = 0; k < dim; k++) s += fabs(w[k]);
    free(cp); free(w);
    return s;
#endif
}

/* e^{2 beta x} - 1, the Capel RHS at operator-norm distance x. The factor 2 is the
 * crux (MUTANT_NO_FACTOR2 drops it). expm1 keeps small-x accuracy. */
static double capel_rhs(double beta, double x)
{
#ifdef MUTANT_NO_FACTOR2
    return expm1(beta * x);          /* MUTATION: missing factor 2 -> RHS too small */
#else
    return expm1(2.0 * beta * x);
#endif
}

/* || H - Hhat || via the assembled full Hermitian difference (op-norm = max|eig|).
 * Both H, Hhat are 2-local on the SAME n qubits; assemble each, subtract, op-norm. */
static double op_diff(const rac_hamiltonian_t *H, const rac_hamiltonian_t *Hhat)
{
    int n = H->n, dim = 1 << n;
    double _Complex *Hf = malloc((size_t)dim * dim * sizeof(*Hf));
    double _Complex *Kf = malloc((size_t)dim * dim * sizeof(*Kf));
    assert(Hf != NULL && Kf != NULL && "rac_gibbs: allocation failed");
    rac_aclh_assemble_full_d(Hf, H);
    rac_aclh_assemble_full_d(Kf, Hhat);
    for (int k = 0; k < dim * dim; k++) Hf[k] -= Kf[k];
    double nrm = rac_opnxn_opnorm_herm_d(Hf, dim);
    free(Hf); free(Kf);
    return nrm;
}

/* || rho_beta(H) - rho_beta(Hhat) ||_1 via the two dense Gibbs states. */
static double gibbs_dist(const rac_hamiltonian_t *H, const rac_hamiltonian_t *Hhat,
                         double beta)
{
    int n = H->n, dim = 1 << n;
    double _Complex *Hf = malloc((size_t)dim * dim * sizeof(*Hf));
    double _Complex *Kf = malloc((size_t)dim * dim * sizeof(*Kf));
    double _Complex *rA = malloc((size_t)dim * dim * sizeof(*rA));
    double _Complex *rB = malloc((size_t)dim * dim * sizeof(*rB));
    assert(Hf && Kf && rA && rB && "rac_gibbs: allocation failed");
    rac_aclh_assemble_full_d(Hf, H);
    rac_aclh_assemble_full_d(Kf, Hhat);
    rac_gibbs_state_d(rA, Hf, dim, beta);
    rac_gibbs_state_d(rB, Kf, dim, beta);
    for (int k = 0; k < dim * dim; k++) Hf[k] = rA[k] - rB[k];   /* reuse Hf as diff */
    double d = rac_gibbs_trace_norm_d(Hf, dim);
    free(Hf); free(Kf); free(rA); free(rB);
    return d;
}

double rac_gibbs_continuity_check_d(const rac_hamiltonian_t *H,
                                    const rac_hamiltonian_t *Hhat, double beta)
{
    assert(H != NULL && Hhat != NULL && "rac_gibbs: null argument");
    assert(beta > 0.0 && "rac_gibbs: beta > 0");
    assert(H->n == Hhat->n && "rac_gibbs: H, Hhat must share n");
    assert(H->n >= 1 && H->n <= RAC_ACLH_MAX_QUBITS &&
           "rac_gibbs: n out of [1, RAC_ACLH_MAX_QUBITS]");

    double dist = gibbs_dist(H, Hhat, beta);
    double od = op_diff(H, Hhat);
    double rhs = capel_rhs(beta, od);
    /* prop:continuity (EXTERNAL): VERIFY dist <= rhs on this witness (Rule 5). */
    assert(dist <= rhs + RAC_GIBBS_TOL &&
           "rac_gibbs: Capel ||rho(H)-rho(Hhat)||_1 <= e^{2b||.||}-1 VIOLATED");
    return rhs - dist;                          /* nonnegative certified margin */
}

int rac_gibbs_reduction_d(rac_gibbs_t *out, const rac_hamiltonian_t *H, double eps,
                          double beta, double delta)
{
    assert(out != NULL && H != NULL && "rac_gibbs: null argument");
    assert(0.0 <= eps && eps <= 1.0 && "rac_gibbs: eps out of [0,1]");
    assert(beta > 0.0 && "rac_gibbs: beta > 0 (thm:gibbs-reduction)");
    assert(delta > 0.0 && "rac_gibbs: delta > 0 (precision is positive)");
    int n = H->n, m = H->m;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS &&
           "rac_gibbs: n out of [1, RAC_ACLH_MAX_QUBITS]");
    assert(m >= 1 && "rac_gibbs: m >= 1");

    out->delta = delta;
    /* eq:paramrters (@1938): 216 m eps^{1/6} <= ln(1+delta/2)/2beta. The RHS is the
     * Capel-budget cap; round_bound is the HEADLINE op-norm bound on ||H-Hhat||. */
    double e16 = (eps == 0.0) ? 0.0 : pow(eps, 1.0 / 6.0);
    out->round_bound = 216.0 * (double)m * e16;
    double param_cap = log(1.0 + delta / 2.0) / (2.0 * beta);
    out->param_ok = (out->round_bound <= param_cap) ? 1 : 0;

    if (eps == 0.0) {
        /* eps=0 identity boundary (FINDINGS §F2): Hhat = H, no rounding. The map is
         * exact, so every Gibbs quantity is 0 and the condition holds for all beta,
         * delta. Do NOT route into rac_round (asserts eps > 0). */
        out->rounding_err = 0.0;
        out->capel_rhs = 0.0;
        out->gibbs_dist = 0.0;
        out->total_err = delta / 2.0;            /* delta/2 inner + 0 Capel */
        out->param_ok = 1;                       /* 0 <= ln(1+delta/2)/2beta always */
        assert(out->total_err <= delta + RAC_GIBBS_TOL &&
               "rac_gibbs: eps=0 total = delta/2 must be <= delta");
        return out->param_ok;
    }

    /* STEP 1: THE HEADLINE rounding (eps > 0). rac_round asserts each term
     * Hermitian, ||h|| <= 1, 0<=s<r<n, the per-stage inequalities, exact
     * commutation, and the per-term 216 eps^{1/6} error. */
    rac_rounded_t Hp = {0};
    rac_round_hamiltonian_d(&Hp, H, eps);

    /* STEP 2: measure ||H-Hhat|| (<= round_bound) and the Capel quantities. */
    out->rounding_err = op_diff(H, &Hp.Hhat);
    assert(out->rounding_err <= out->round_bound + RAC_GIBBS_TOL &&
           "rac_gibbs: ||H-Hhat|| > 216 m eps^{1/6} (HEADLINE) VIOLATED");
    out->gibbs_dist = gibbs_dist(H, &Hp.Hhat, beta);
    out->capel_rhs = capel_rhs(beta, out->rounding_err);
    /* Capel sanity (EXTERNAL prop:continuity, VERIFIED): gibbs_dist <= capel_rhs. */
    assert(out->gibbs_dist <= out->capel_rhs + RAC_GIBBS_TOL &&
           "rac_gibbs: Capel ||rho(H)-rho(Hhat)||_1 <= e^{2b||.||}-1 VIOLATED");

    /* STEP 3: the reduction accounting. total = delta/2 (inner sampler, the
     * black-box assumption) + capel_rhs (Capel half). Under eq:paramrters the Capel
     * half is <= delta/2, so total <= delta. */
    out->total_err = delta / 2.0 + out->capel_rhs;
    if (out->param_ok) {
        assert(out->capel_rhs <= delta / 2.0 + RAC_GIBBS_TOL &&
               "rac_gibbs: param_ok => Capel RHS <= delta/2 VIOLATED");
        assert(out->total_err <= delta + RAC_GIBBS_TOL &&
               "rac_gibbs: param_ok => total_err = delta/2 + Capel <= delta VIOLATED");
    }

    rac_rounded_clear(&Hp);
    return out->param_ok;
}
