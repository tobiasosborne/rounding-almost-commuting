/* rac_aclh.c — double-path of thm:aclh-to-clh-reduction (main.tex:1881), the
 * (gamma,eps)-2-ACLH -> (gamma')-2-CLH reduction. An APPLICATION layer: it
 * composes THE HEADLINE rounding (rac_round_hamiltonian_d,
 * thm:transforming-hamiltonian) with the ground-energy extractor that underlies
 * fact:weyl-corollary (rac_lambda_min_herm_d, rac_weyl.h). No new linear algebra.
 * The arb (certified) path lives in rac_aclh_arb.c (Rule 10, <=200 LOC/file).
 *
 * GROUND TRUTH (main.tex:1885-1892, VERBATIM):
 *   "let a' = a + 216 m eps^{1/6} and b' = b - 216 m eps^{1/6}. From the operator
 *    norm bound in the theorem, together with [fact:weyl-corollary],
 *        |lambda_min(H') - lambda_min(H)| <= 216 m eps^{1/6}.
 *    ... gamma' = gamma - 432 eps^{1/6}."
 *
 * REALIZATION.
 *   1. Hp <- rac_round_hamiltonian_d(H, eps)         (THE HEADLINE; exact comm.)
 *   2. M  := 216 * m * eps^{1/6}                      (the rounding op-norm bound)
 *   3. *ap = a + M ; *bp = b - M ; *gammap = (b-a)/m - 432 eps^{1/6}.
 *      NOTE 432 = 2*216 (FINDINGS §A6): BOTH a and b move inward by M, so the
 *      ABSOLUTE gap b-a shrinks by 2M and the RELATIVE gap gamma=(b-a)/m shrinks
 *      by 2M/m = 432 eps^{1/6}. Using 216 here is the slip this file refuses.
 *   4. Assemble the full 2^n Hermitians H_full, Hp_full (each term tensored with
 *      I on the absent qubits), extract lambda_min via rac_lambda_min_herm_d, and
 *      CERTIFY the reduction core (Law 3):
 *        |lambda_min(Hp_full) - lambda_min(H_full)| <= 216 m eps^{1/6}.
 *   The assembly diagonalises a 2^n matrix (n <= RAC_ACLH_MAX_QUBITS = 4), which
 *   is the CERTIFICATION engine, not the asymptotically-linear reduction itself
 *   (the reduction's O(m) claim is about EMITTING H', which step 1 does).
 *
 * THE eps=0 BOUNDARY (faithfulness, main.tex:1882 "for any 0 <= eps <= 1").
 * The composed HEADLINE rac_round_hamiltonian_d asserts the STRICT 0 < eps <= 1
 * (its §E3 schedule needs eta_2 = eps^{1/3} > 0), so eps=0 cannot be serviced by
 * routing through it. But at eps=0 the input ACLH terms ALREADY commute exactly
 * (||[h_I,h_J]|| <= eps = 0), i.e. H is itself a CLH instance, and the theorem's
 * map is the IDENTITY: M = 216 m * 0^{1/6} = 0, so H' = H, a' = a, b' = b,
 * gamma' = gamma - 432*0 = gamma, and |lambda_min(H')-lambda_min(H)| = 0. We
 * SPECIAL-CASE eps == 0.0 at the top of rac_aclh_to_clh_d (copy H into Hp with
 * per-term error 0, bound 0, exact commutation; thresholds unmoved) so the full
 * stated range 0 <= eps <= 1 is honored rather than crashing inside rac_round.
 *
 * FAIL-LOUD (Rule 4, no -DNDEBUG): asserts 0 <= eps <= 1 (theorem range), a < b
 * (defn:k-LH), 1 <= n <= RAC_ACLH_MAX_QUBITS, 0 <= s < r < n per term, and the
 * shift inequality. Inherits the rounding/Hermiticity asserts of the composed
 * primitives (eps > 0 only).
 */
#define LAPACK_COMPLEX_C99
#include "rac/rac_aclh.h"
#include "rac/rac_weyl.h"

#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdlib.h>

/* Rounding slack for the shift inequality assert: rac_round's per-term error is
 * itself bounded by 216 eps^{1/6} only up to ~1e-9 (LAPACK eigenvalue noise),
 * and lambda_min carries ~1e-12; allow a small absolute slack so the assert does
 * not spuriously fire at the boundary (still RED on a real violation). */
#define RAC_ACLH_TOL 1e-9

void rac_aclh_assemble_full_d(double _Complex *full, const rac_hamiltonian_t *H)
{
    int n = H->n;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS &&
           "rac_aclh: n out of [1, RAC_ACLH_MAX_QUBITS]");
    int dim = 1 << n;
    for (int k = 0; k < dim * dim; k++) full[k] = 0.0;

    for (int e = 0; e < H->m; e++) {
        int s = H->terms[e].s, r = H->terms[e].r;
        assert(0 <= s && s < r && r < n && "rac_aclh: term support 0<=s<r<n");
        const double _Complex *h = H->terms[e].h;
        /* lift h (4x4 over |i_s i_r>, qubit 0 = HIGH bit) into the 2^n space by
         * tensoring with I on the absent qubits, ADDING into full. */
        for (int row = 0; row < dim; row++)
            for (int col = 0; col < dim; col++) {
                int is = (row >> (n - 1 - s)) & 1, ir = (row >> (n - 1 - r)) & 1;
                int js = (col >> (n - 1 - s)) & 1, jr = (col >> (n - 1 - r)) & 1;
                int ok = 1;
                for (int t = 0; t < n && ok; t++) {
                    if (t == s || t == r) continue;
                    if (((row >> (n - 1 - t)) & 1) != ((col >> (n - 1 - t)) & 1))
                        ok = 0;
                }
                if (ok)
                    full[row * dim + col] +=
                        h[(2 * is + ir) * 4 + (2 * js + jr)];
            }
    }
}

/* eps=0 boundary (main.tex:1882): the rounding map is the identity. Copy H's
 * terms verbatim into Hp with realized per-term error 0 and bound 0; the input
 * is already exactly commuting (||[h_I,h_J]|| <= eps = 0), so Hhat = H is a bona
 * fide CLH instance. Allocates Hp->Hhat.terms / Hp->term_err like rac_round does
 * (caller frees via rac_rounded_clear). */
static void aclh_copy_identity(rac_rounded_t *Hp, const rac_hamiltonian_t *H)
{
    int m = H->m;
    Hp->Hhat.n = H->n; Hp->Hhat.m = m;
    Hp->Hhat.terms = malloc((size_t)m * sizeof(rac_term_t));
    Hp->term_err = malloc((size_t)m * sizeof(double));
    assert(Hp->Hhat.terms && Hp->term_err && "rac_aclh: eps=0 copy OOM");
    for (int e = 0; e < m; e++) {
        Hp->Hhat.terms[e].s = H->terms[e].s;
        Hp->Hhat.terms[e].r = H->terms[e].r;
        for (int k = 0; k < 16; k++)
            Hp->Hhat.terms[e].h[k] = H->terms[e].h[k];
        Hp->term_err[e] = 0.0;
    }
    Hp->bound = 0.0;             /* 216 m * 0^{1/6} = 0 */
    Hp->max_term_err = 0.0;
    /* exact-commutation residual of the (already-commuting) input. */
    Hp->max_pair_comm = rac_round_max_pair_comm_d(&Hp->Hhat);
    assert(Hp->max_pair_comm <= 1e-10 &&
           "rac_aclh: eps=0 input must already commute exactly (CLH)");
}

double rac_aclh_to_clh_d(const rac_hamiltonian_t *H, double eps,
                         double a, double b,
                         rac_rounded_t *Hp, double *ap, double *bp,
                         double *gammap)
{
    assert(H != NULL && Hp != NULL && ap != NULL && bp != NULL &&
           gammap != NULL && "rac_aclh: null argument");
    assert(0.0 <= eps && eps <= 1.0 && "rac_aclh: eps out of [0,1]");
    assert(a < b && "rac_aclh: require a < b (defn:k-LH promise)");
    int n = H->n, m = H->m;
    assert(n >= 1 && n <= RAC_ACLH_MAX_QUBITS &&
           "rac_aclh: n out of [1, RAC_ACLH_MAX_QUBITS]");
    assert(m >= 1 && "rac_aclh: m must be >= 1");

    /* eps=0 BOUNDARY (main.tex:1882, "for any 0 <= eps <= 1"). The composed
     * rac_round_hamiltonian_d asserts the STRICT eps > 0 (its eta_2 = eps^{1/3}
     * schedule), so we cannot route eps=0 through it. At eps=0 the map is the
     * identity: M = 0, H' = H (already commuting), thresholds unmoved, shift 0. */
    if (eps == 0.0) {
        aclh_copy_identity(Hp, H);
        *ap = a;                                  /* a + 216 m * 0 */
        *bp = b;                                  /* b - 216 m * 0 */
        *gammap = (b - a) / (double)m;            /* gamma - 432 * 0 = gamma */
        return 0.0;                               /* |dlambda_min| = 0 (H'=H) */
    }

    /* STEP 1: THE HEADLINE rounding (eps > 0). rac_round asserts each term
     * Hermitian, ||h|| <= 1, 0<=s<r<n, the per-stage paper inequalities, exact
     * commutation, and the per-term 216 eps^{1/6} error. */
    rac_round_hamiltonian_d(Hp, H, eps);

    /* STEP 2-3: the shifted thresholds and the relative gap (the 432 constant). */
    double e16 = pow(eps, 1.0 / 6.0);
    double M = 216.0 * (double)m * e16;          /* 216 m eps^{1/6} = ||Hp-H|| bd */
    *ap = a + M;                                  /* YES floor rises */
    *bp = b - M;                                  /* NO ceiling drops */
    *gammap = (b - a) / (double)m - 432.0 * e16;  /* gamma - 432 eps^{1/6} (§A6) */

    /* STEP 4: assemble the full Hamiltonians and CERTIFY the reduction core. */
    int dim = 1 << n;
    double _Complex *Hfull = malloc((size_t)dim * dim * sizeof(*Hfull));
    double _Complex *Pfull = malloc((size_t)dim * dim * sizeof(*Pfull));
    assert(Hfull != NULL && Pfull != NULL && "rac_aclh: allocation failed");
    rac_aclh_assemble_full_d(Hfull, H);
    rac_aclh_assemble_full_d(Pfull, &Hp->Hhat);

    double lo_in = rac_lambda_min_herm_d(Hfull, dim);
    double lo_out = rac_lambda_min_herm_d(Pfull, dim);
    free(Hfull);
    free(Pfull);

    double shift = fabs(lo_out - lo_in);
    /* The reduction core (Law 3): fact:weyl-corollary fed the HEADLINE bound. */
    assert(shift <= M + RAC_ACLH_TOL &&
           "rac_aclh: |lambda_min(Hp)-lambda_min(H)| > 216 m eps^{1/6} VIOLATED");
    return shift;
}
