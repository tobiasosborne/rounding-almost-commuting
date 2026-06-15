/* test_op_norm_ptrace.c — cross-checks for fact:op-norm-ptrace (main.tex:1055),
 * the partial-trace operator-norm bound, GENERAL-HERMITIAN version (FINDINGS §B2).
 * Written BEFORE the impl (TDD, CLAUDE.md Rule 7). Every assertion checks a VALUE
 * or the paper inequality, never "no crash" (Rule 5).
 *
 * GROUND TRUTH (verbatim, main.tex:1056-1059):
 *   "Let H_{1,2} = H_1 (x) H_2 be a bipartite Hilbert space [...] of dimension d_1
 *    and d_2 [...]. Then, it holds that
 *        ||rho_{1,2}|| >= (1/d_2) ||Tr_2(rho_{1,2})||,   for all rho_{1,2} in D(H_{1,2})."
 * Here d_1 = d_2 = 2 and the operand M is a 4x4 Hermitian. The paper states it for
 * density operators; FINDINGS §B2 records that the consumer lem:opnorm-orthog-
 * components (L1514) applies it to T†T (PSD, NOT trace-1), and the same homogeneous
 * variational argument gives it for ALL Hermitian M. We certify the GENERAL form.
 *
 * STRONGEST CHECKS (Rule 6):
 *  (1) CERTIFY the inequality ||M|| >= (1/2)||Tr_2 M|| on (a) random Hermitian 4x4 M
 *      and (b) PSD M = T†T for random complex 4x4 T — the §B2 use-case, NOT trace-1.
 *  (2) TR_2 HELPER AGREEMENT: the direct block contraction equals 2*A^(0)_s from
 *      rac_local_pauli_decompose_d, to ~1e-13 (the two independent routes for Tr_2).
 *  (3) TIGHTNESS: for product states M = sigma_1 (x) (I_2/d_2), equality is achieved
 *      ||M|| = (1/d_2)||Tr_2 M||, so the bound is not slack — it is the best constant.
 *  (4) DOUBLE vs ARB@prec=53 certified: the double rhs (1/2)||Tr_2 M|| lies in the
 *      arb rhs ball and the lhs ||M|| likewise; the certified inequality holds.
 *
 * MUTATION (documented; proven to bite in the handoff): dropping the 1/d_2 factor
 * (rhs = ||Tr_2 M||) is FALSIFIED by a maximally-mixed-ish M where Tr_2 concentrates
 * the spectrum — test_tightness_and_mutation builds exactly such a witness and
 * asserts ||M|| < ||Tr_2 M|| (the un-divided rhs), so a factorless impl goes RED.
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

#include "rac/rac_op_norm_ptrace.h"
#include "rac/rac_op4x4.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_pauli.h"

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

/* random complex 4x4 T (row-major), and M = T^dagger T (PSD, generally NOT
 * trace-1) — the §B2 use-case the consumer lemma actually feeds in. */
static void rand_pst_TdagT(double _Complex M[16])
{
    double _Complex T[16];
    for (int k = 0; k < 16; k++) T[k] = frand() + frand() * I;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            double _Complex acc = 0;
            for (int k = 0; k < 4; k++)
                acc += conj(T[k * 4 + i]) * T[k * 4 + j]; /* (T^dag T)_{ij} */
            M[i * 4 + j] = acc;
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

/* ---- (2) Tr_2 helper: direct block contraction vs 2*A^(0) Pauli route ----- */

static void test_tr2_agreement(void)
{
    for (int t = 0; t < 2000; t++) {
        double _Complex M[16];
        rand_herm16(M);

        double _Complex R[4];
        rac_op_norm_ptrace_tr2_d(R, M); /* direct block contraction */

        /* independent route: Tr_2(M) = 2 * A_s^(0) (the I-component), since
         * A_s^(0) = (1/2) Tr_r[(I (x) I) M] = (1/2) Tr_r(M). */
        double _Complex As[4][4];
        rac_local_pauli_decompose_d(As, M);
        for (int k = 0; k < 4; k++)
            assert(cabs(R[k] - 2.0 * As[0][k]) < 1e-13 &&
                   "Tr_2: block contraction disagrees with 2*A^(0)");

        /* sanity: M Hermitian => Tr_2(M) Hermitian (real diag, R01=conj(R10)). */
        assert(fabs(cimag(R[0])) < 1e-12 && fabs(cimag(R[3])) < 1e-12);
        assert(cabs(R[1] - conj(R[2])) < 1e-12);
    }
}

/* ---- (1) the certified inequality on random Hermitian + PSD T^dag T ------- */

static void test_inequality(void)
{
    const double SLACK = 1e-12; /* numeric slack on the >= comparison */
    for (int t = 0; t < 4000; t++) {
        double _Complex M[16];
        if (t & 1) rand_herm16(M);
        else       rand_pst_TdagT(M); /* §B2: PSD, NOT trace-1 */

        double lhs = rac_op4x4_opnorm_herm_d(M);            /* ||M|| */
        double rhs = rac_op_norm_ptrace_rhs_d(M);           /* (1/d_2)||Tr_2 M|| */
        assert(lhs >= rhs - SLACK &&
               "fact:op-norm-ptrace VIOLATED: ||M|| < (1/d_2)||Tr_2 M||");

        /* the deliverable certification routine returns 1 (true). */
        assert(rac_op_norm_ptrace_check_d(M) == 1);
    }
}

/* ---- (3) TIGHTNESS + the dropped-factor MUTATION witness ------------------ */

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

static void test_tightness_and_mutation(void)
{
    const double d2 = 2.0;

    /* TIGHTNESS: M = sigma_1 (x) (I_2 / d_2), a product operator. Then
     *   Tr_2(M) = sigma_1 * Tr(I_2/d_2) = sigma_1 (since Tr(I_2/2)=1), so
     *   ||Tr_2 M|| = ||sigma_1|| = 1, and ||M|| = ||sigma_1|| * ||I_2/d_2||
     *              = 1 * (1/d_2) = 1/d_2. Hence ||M|| = (1/d_2)||Tr_2 M|| EXACTLY:
     * the bound is ACHIEVED, so 1/d_2 is the best constant. Use sigma_1 = Z. */
    const double _Complex Z[4] = {1, 0, 0, -1};
    double _Complex Ihalf[4] = {1.0 / d2, 0, 0, 1.0 / d2};
    double _Complex M[16];
    kron2(M, Z, Ihalf);
    double lhs = rac_op4x4_opnorm_herm_d(M);
    double rhs = rac_op_norm_ptrace_rhs_d(M);
    assert(fabs(lhs - 1.0 / d2) < 1e-13 && "tightness: ||M|| should be 1/d_2");
    assert(fabs(rhs - 1.0 / d2) < 1e-13 && "tightness: rhs should be 1/d_2");
    assert(fabs(lhs - rhs) < 1e-13 && "tightness: bound not achieved with equality");

    /* MUTATION WITNESS for dropping the 1/d_2 factor. Take M = |0><0| (x) I_2,
     * i.e. P=diag(1,0) on qubit s and Q=I_2 on qubit r. Then ||M|| = 1, but
     * Tr_2(M) = diag(1,0)*Tr(I_2) = 2*diag(1,0), so ||Tr_2 M|| = 2. The CORRECT
     * rhs = (1/2)*2 = 1 = ||M|| (bound holds, tight). The MUTANT rhs (no 1/d_2)
     * = ||Tr_2 M|| = 2 > 1 = ||M||, i.e. ||M|| < ||Tr_2 M|| — a factorless impl
     * would assert ||M|| >= ||Tr_2 M|| and go RED here. We assert the witness
     * property the mutation hinges on, then confirm the CORRECT bound holds. */
    const double _Complex P00[4] = {1, 0, 0, 0};
    const double _Complex I2[4] = {1, 0, 0, 1};
    double _Complex W[16];
    kron2(W, P00, I2);
    double Wlhs = rac_op4x4_opnorm_herm_d(W);
    double _Complex R[4];
    rac_op_norm_ptrace_tr2_d(R, W);
    double tr2norm = rac_2x2_opnorm_herm_d(R);
    assert(fabs(Wlhs - 1.0) < 1e-13);
    assert(fabs(tr2norm - 2.0) < 1e-13);
    assert(Wlhs < tr2norm - 0.5 &&
           "mutation witness: ||M|| must be < ||Tr_2 M|| (un-divided rhs)");
    assert(rac_op_norm_ptrace_check_d(W) == 1 &&
           "correct bound ||M|| >= (1/d_2)||Tr_2 M|| must still hold on the witness");
}

/* ---- (4) DOUBLE vs ARB@prec=53 certified --------------------------------- */

#define RAC_ARB_SLACK  1e-11
#define RAC_ARB_RADMAX 1e-11

static void check_double_vs_arb(const double _Complex M[16], slong prec)
{
    double lhs_d = rac_op4x4_opnorm_herm_d(M);
    double rhs_d = rac_op_norm_ptrace_rhs_d(M);

    acb_mat_t A;
    d16_to_acb_mat(A, M);
    arb_t lhs_a, rhs_a;
    arb_init(lhs_a); arb_init(rhs_a);
    rac_op_norm_ptrace_lhs_arb(lhs_a, A, prec); /* ||M|| ball */
    rac_op_norm_ptrace_rhs_arb(rhs_a, A, prec); /* (1/d_2)||Tr_2 M|| ball */

    /* containment of each double value in its widened ball. */
    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set_d(slack, RAC_ARB_SLACK);

    arb_set(wide, lhs_a); arb_add_error(wide, slack);
    arf_set_d(y, lhs_d);
    assert(arb_contains_arf(wide, y) && "arb: ||M|| double escapes ball");
    assert(mag_get_d(arb_radref(lhs_a)) < RAC_ARB_RADMAX && "arb: lhs ball too wide");

    arb_set(wide, rhs_a); arb_add_error(wide, slack);
    arf_set_d(y, rhs_d);
    assert(arb_contains_arf(wide, y) && "arb: rhs double escapes ball");
    assert(mag_get_d(arb_radref(rhs_a)) < RAC_ARB_RADMAX && "arb: rhs ball too wide");

    /* CERTIFIED inequality: lhs ball is provably >= rhs ball. Since both are
     * tight, this certifies fact:op-norm-ptrace at arbitrary precision. We use
     * a guarded compare: the midpoint of (lhs - rhs) widened by radii must be
     * >= 0, equivalently lhs upper-or-lower cannot be provably below rhs.  We
     * assert the certified routine reports the bound holds. */
    assert(rac_op_norm_ptrace_check_arb(A, prec) == 1 &&
           "arb certification: ||M|| >= (1/d_2)||Tr_2 M|| not verified");

    arb_clear(wide); arb_clear(slack); arf_clear(y);
    arb_clear(lhs_a); arb_clear(rhs_a);
    acb_mat_clear(A);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    for (int t = 0; t < 600; t++) {
        double _Complex M[16];
        if (t & 1) rand_herm16(M);
        else       rand_pst_TdagT(M);
        check_double_vs_arb(M, prec);
    }
}

int main(void)
{
    srand(20260615u);
    test_tr2_agreement();
    test_inequality();
    test_tightness_and_mutation();
    test_double_vs_arb();
    printf("test_op_norm_ptrace: all assertions passed\n");
    return 0;
}
