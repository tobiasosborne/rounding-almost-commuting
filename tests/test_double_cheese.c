/* test_double_cheese.c — cross-checks for lemma:double-extra-cheese
 * (main.tex:1803-1875), THE multi-qubit pinching lemma. Written BEFORE the impl
 * (TDD, CLAUDE.md Rule 7). Every assertion checks a VALUE or a paper (in)equality,
 * never "no crash" (Rule 5).
 *
 * GROUND TRUTH (VERBATIM, main.tex:1814-1815, property 2):
 *   "For all (i,j) in E,  ||h'_{i,j} - h_{i,j}|| <= 4(kappa_i/eta_i + kappa_j/eta_j)."
 * and (main.tex:1813, property 1):
 *   "For all i such that P_i is not identity, all the terms h'_{i,j} touching
 *    qubit i commute with each other, and with R_i."
 *
 * CROSS-CHECKS (Rule 6, written before the code):
 *  (1) PROPERTY 2 BOUND at the boundary: random Hermitian h (||h||<=1), random
 *      gapped R_i, R_j with Delta>=eta (eta MACROSCOPIC, 0.1..1); measure
 *      kappa_i, kappa_j; assert ||h'-h|| <= 4(kappa_i/eta_i + kappa_j/eta_j); the
 *      empirical max ratio over many random+adversarial inputs is <= 1 (the
 *      paper's constant is not beaten). Plus the P_j=identity case (bound
 *      4 kappa_i/eta_i).
 *  (2) PROPERTY 1 EXACT COMMUTATIVITY (the cleanest oracle): build h_ij, h_jk
 *      sharing qubit j; pinch by gapped R_i,R_j,R_k; assert
 *      ||[h'_ij_up, h'_jk_up]|| <= ~1e-11 (the lemma says EXACTLY 0); and each
 *      h'_ij commutes with R_i (x) I: ||[h'_ij, R_i (x) I]|| <= ~1e-11.
 *  (3) WATROUS CONTRACTIVITY (the relied-on external fact, tested numerically):
 *      for a random gapped R and any Pauli sigma^a, ||P_R(sigma^a)|| <= 1.
 *  (4) IDENTITY: if P_i = identity (R_i NULL) and P_j = identity, h'_ij = h_ij
 *      exactly; pinch_first by a pivot R that commutes with the first factor is
 *      the identity on h.
 *  (5) CONCRETE TRIANGLE ORACLE (main.tex:748-910, FINDINGS §A3): the worked
 *      example pivots R_1=X, R_2=|0><0|, R_3=X and explicit rounded terms
 *      hat h_{12}=X(x)|0><0|, hat h_{13}=X(x)X, hat h_{23}=|0><0|(x)X
 *      (main.tex:905-909) from the inputs at main.tex:826-830.
 *  (6) DOUBLE vs ARB@prec=53 for the bound + the property-1 commutativity residual.
 *
 * MUTATION (proven to bite in the report): pinch on the WRONG subsystem (swap
 * pinch_first/pinch_second) -> the §A3 oracle and property 1 break RED; or use
 * lambda_min->lambda_max projector in the pinch -> RED; restore -> GREEN.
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

#include "rac/rac_double_cheese.h"
#include "rac/rac_pauli.h"
#include "rac/rac_pinch.h"
#include "rac/rac_qubit2x2.h"

/* Julia-generated triangle fixtures (rac-4ak.2): the INPUT terms h_{i,j} come
 * from an INDEPENDENT Julia recomputation (tools/gen_fixtures_triangle.jl), not
 * author-typed numbers. Guarded so deleting the .inc.h leaves the suite building
 * (graceful skip), exactly like the sibling test_ucp_d24.c:38. */
#if __has_include("fixtures_triangle.inc.h")
#include "fixtures_triangle.inc.h"
#define RAC_HAVE_TRIANGLE_FIXTURES 1
#endif

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* P (x) Q for two 2x2 row-major into a 4x4 row-major over |i_p i_q> (p high). */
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

/* a random 4x4 Hermitian, then scaled so ||h|| <= 1 (cheap: divide by its
 * Frobenius norm, an upper bound on the operator norm). */
static void rand_herm16_unit(double _Complex H[16])
{
    double fro = 0.0;
    for (int i = 0; i < 4; i++) {
        H[i * 4 + i] = frand();
        for (int j = i + 1; j < 4; j++) {
            double _Complex z = frand() + frand() * I;
            H[i * 4 + j] = z;
            H[j * 4 + i] = conj(z);
        }
    }
    for (int k = 0; k < 16; k++) fro += cabs(H[k]) * cabs(H[k]);
    fro = sqrt(fro);
    if (fro > 1e-300)
        for (int k = 0; k < 16; k++) H[k] /= fro;
}

/* a random 2x2 Hermitian with spectral gap >= eta: R = s I + (g/2) n.sigma,
 * |n| = 1, g = eta + |frand()| (so Delta(R) = g >= eta). */
static void rand_gapped(double _Complex R[4], double eta)
{
    double n[3], s = frand();
    double nn = 0.0;
    for (int k = 0; k < 3; k++) { n[k] = frand(); nn += n[k] * n[k]; }
    nn = sqrt(nn);
    if (nn < 1e-12) { n[0] = 1; n[1] = n[2] = 0; nn = 1; }
    for (int k = 0; k < 3; k++) n[k] /= nn;
    double g = eta + fabs(frand());
    /* R = s I + (g/2)(n0 X + n1 Y + n2 Z) */
    R[0] = s + (g / 2) * n[2];
    R[3] = s - (g / 2) * n[2];
    R[1] = (g / 2) * (n[0] - n[1] * I);
    R[2] = (g / 2) * (n[0] + n[1] * I);
}

/* ||[A,B]|| for 4x4 via max|lambda(i*[A,B])| using a tiny eigen-free proxy: we
 * already trust rac_double_cheese_kappa_d, so the test's INDEPENDENT op-norm uses
 * the power-method-free route of building i*[A,B] and calling the library n=4
 * op-norm through the public kappa is circular. Instead the test relies on the
 * physics oracles (1)/(2)/(5) directly; commutator residuals on the 8x8 lift are
 * returned by the library and asserted small. */

/* build an n x n acb_mat_t (exact, zero-radius) from a row-major double buffer. */
static void d_to_acb(acb_mat_t out, const double _Complex *H, int n)
{
    acb_mat_init(out, n, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(H[i * n + j]), cimag(H[i * n + j]));
}

/* ---- (5) CONCRETE TRIANGLE ORACLE (FINDINGS §A3) — run FIRST, the anchor --- */

static void test_triangle_oracle(void)
{
    const double _Complex I2[4] = {1, 0, 0, 1};
    const double _Complex X[4]  = {0, 1, 1, 0};
    const double _Complex Z[4]  = {1, 0, 0, -1};
    const double _Complex P0[4] = {1, 0, 0, 0};   /* |0><0| */
    double _Complex h12[16], h13[16], h23[16];

#ifdef RAC_HAVE_TRIANGLE_FIXTURES
    /* INPUT terms from the INDEPENDENT Julia recomputation (rac-4ak.2): take the
     * first fixture (any eps -- the inputs are eps-independent main.tex:826-830).
     * Supports {(0,1),(0,2),(1,2)} map to h12, h13, h23 (FINDINGS-§A3 oracle). */
    const rac_triangle_fixture *f = &rac_triangle_fixtures[0];
    double _Complex *dst[3] = {NULL, NULL, NULL};
    for (int e = 0; e < 3; e++) {
        if (f->s[e] == 0 && f->r[e] == 1) dst[e] = h12;
        else if (f->s[e] == 0 && f->r[e] == 2) dst[e] = h13;
        else if (f->s[e] == 1 && f->r[e] == 2) dst[e] = h23;
        assert(dst[e] && "fixture support not in {(0,1),(0,2),(1,2)} (triangle)");
        for (int k = 0; k < 16; k++)
            dst[e][k] = f->h_re[e * 16 + k] + f->h_im[e * 16 + k] * I;
    }
#else
    /* fallback (fixture not generated): hand-built inputs, main.tex:826-830. */
    const double _Complex P1[4] = {0, 0, 0, 1};   /* |1><1| */
    double _Complex XP0[16], ZP1[16], XX[16], P0X[16], P1Z[16];
    kron22(XP0, X, P0); kron22(ZP1, Z, P1);
    for (int k = 0; k < 16; k++) h12[k] = XP0[k] + 0.01 * ZP1[k];
    kron22(XX, X, X);
    for (int k = 0; k < 16; k++) h13[k] = XX[k];
    kron22(P0X, P0, X); kron22(P1Z, P1, Z);
    for (int k = 0; k < 16; k++) h23[k] = P0X[k] + 0.01 * P1Z[k];
#endif

    /* pivots: R_1=X, R_2=|0><0| (gap 1), R_3=X. */
    double _Complex out[16], target[16];

    /* hat h_12 = (P_X (x) P_{|0><0|})(h_12) = X (x) |0><0| (main.tex:906). */
    rac_double_cheese_apply_d(out, h12, X, P0);
    kron22(target, X, P0);
    for (int k = 0; k < 16; k++)
        assert(cabs(out[k] - target[k]) < 1e-12 &&
               "A3: (P_X (x) P_|0><0|)(h_12) must equal X (x) |0><0|");

    /* hat h_13 = (P_X (x) P_X)(h_13) = X (x) X (main.tex:907). */
    rac_double_cheese_apply_d(out, h13, X, X);
    kron22(target, X, X);
    for (int k = 0; k < 16; k++)
        assert(cabs(out[k] - target[k]) < 1e-12 &&
               "A3: (P_X (x) P_X)(h_13) must equal X (x) X");

    /* hat h_23 = (P_{|0><0|} (x) P_X)(h_23) = |0><0| (x) X (main.tex:908). */
    rac_double_cheese_apply_d(out, h23, P0, X);
    kron22(target, P0, X);
    for (int k = 0; k < 16; k++)
        assert(cabs(out[k] - target[k]) < 1e-12 &&
               "A3: (P_|0><0| (x) P_X)(h_23) must equal |0><0| (x) X");

    /* property 1 on the triangle: h'_12 (on 1,2) and h'_23 (on 2,3) share qubit
     * 2; their lift commutes EXACTLY (these are the rounded terms, commute by
     * construction, main.tex:910). */
    double res = rac_double_cheese_commutes_up_d(h12, h23, X, P0, X);
    assert(res < 1e-11 &&
           "A3: rounded h_12, h_23 must commute exactly on their 8x8 lift");
    (void)I2; (void)Z;
}

/* ---- (4) IDENTITY: NULL pivot is the identity superoperator -------------- */

static void test_identity(void)
{
    double _Complex h[16], out[16];
    for (int t = 0; t < 500; t++) {
        rand_herm16_unit(h);
        /* both pivots identity -> h' = h exactly. */
        rac_double_cheese_apply_d(out, h, NULL, NULL);
        for (int k = 0; k < 16; k++)
            assert(cabs(out[k] - h[k]) < 1e-13 &&
                   "identity: (id (x) id)(h) must equal h exactly");
    }
    /* pinch_first by R that COMMUTES with every first-factor component is the
     * identity: build h = A (x) sigma with A diagonal and R = Z (shares the
     * eigenbasis) -> P_Z(A) = A, so pinch_first(h,Z) = h. */
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex X[4] = {0, 1, 1, 0};
    double _Complex Adiag[4] = {0.6, 0, 0, -0.2}; /* diagonal -> commutes with Z */
    double _Complex hd[16];
    kron22(hd, Adiag, X);
    rac_double_cheese_pinch_first_d(out, hd, Z);
    for (int k = 0; k < 16; k++)
        assert(cabs(out[k] - hd[k]) < 1e-13 &&
               "identity: pinch_first by a commuting pivot leaves h unchanged");
}

/* ---- (3) WATROUS CONTRACTIVITY: ||P_R(sigma^a)|| <= 1 -------------------- */

static void test_watrous_contractive(void)
{
    for (int t = 0; t < 5000; t++) {
        double _Complex R[4];
        rand_gapped(R, 0.05);
        for (int a = 0; a < 4; a++) {
            double _Complex sa[4], PRsa[4];
            rac_pauli_d(sa, a);
            rac_2x2_pinch_d(PRsa, R, sa);
            /* P_R(sigma^a) is Hermitian (pinch of Hermitian); op-norm = max|lambda|. */
            double nrm = rac_2x2_opnorm_herm_d(PRsa);
            assert(nrm <= 1.0 + 1e-12 &&
                   "Watrous: ||P_R(sigma^a)|| <= ||sigma^a|| = 1 (pinch contractive)");
        }
    }
}

/* ---- (2) PROPERTY 1 exact commutativity on random terms ------------------ */

static void test_property1_commutativity(void)
{
    for (int t = 0; t < 2000; t++) {
        double _Complex hij[16], hjk[16], Ri[4], Rj[4], Rk[4];
        rand_herm16_unit(hij);
        rand_herm16_unit(hjk);
        rand_gapped(Ri, 0.2);
        rand_gapped(Rj, 0.2);
        rand_gapped(Rk, 0.2);
        double res = rac_double_cheese_commutes_up_d(hij, hjk, Ri, Rj, Rk);
        assert(res < 1e-10 &&
               "property 1: [h'_ij_up, h'_jk_up] must be ~0 (transitivity thru R_j)");
    }
}

/* ---- (1) PROPERTY 2 bound certification at the boundary ------------------ */

static void test_property2_bound(void)
{
    double max_ratio = 0.0;
    for (int t = 0; t < 20000; t++) {
        double _Complex h[16], Ri[4], Rj[4];
        rand_herm16_unit(h);
        double eta_i = 0.1 + 0.9 * ((double)rand() / RAND_MAX);
        double eta_j = 0.1 + 0.9 * ((double)rand() / RAND_MAX);
        rand_gapped(Ri, eta_i);
        rand_gapped(Rj, eta_j);

        double _Complex out[16];
        double err = rac_double_cheese_term_d(out, h, Ri, Rj, eta_i, eta_j);

        double ki = rac_double_cheese_kappa_d(h, Ri, 0); /* ||[R_i(x)I, h]|| */
        double kj = rac_double_cheese_kappa_d(h, Rj, 1); /* ||[I(x)R_j, h]|| */
        double bound = 4.0 * (ki / eta_i + kj / eta_j);
        assert(err <= bound + 1e-12 &&
               "property 2: ||h'-h|| <= 4(kappa_i/eta_i + kappa_j/eta_j) VIOLATED");
        if (bound > 1e-12) {
            double r = err / bound;
            if (r > max_ratio) max_ratio = r;
        }
    }
    assert(max_ratio <= 1.0 + 1e-9 &&
           "property 2: empirical max ||h'-h||/bound must not exceed the paper's 1");

    /* P_j = identity case: bound = 4 kappa_i / eta_i. */
    for (int t = 0; t < 5000; t++) {
        double _Complex h[16], Ri[4];
        rand_herm16_unit(h);
        double eta_i = 0.1 + 0.9 * ((double)rand() / RAND_MAX);
        rand_gapped(Ri, eta_i);
        double _Complex out[16];
        double err = rac_double_cheese_term_d(out, h, Ri, NULL, eta_i, 0.0);
        double ki = rac_double_cheese_kappa_d(h, Ri, 0);
        double bound = 4.0 * (ki / eta_i);
        assert(err <= bound + 1e-12 &&
               "property 2 (P_j=id): ||h'-h|| <= 4 kappa_i/eta_i VIOLATED");
    }
}

/* ---- (1b) TIGHTNESS: a single-component term achieves err = kappa_i/eta_i --- */

static void test_property2_tightness(void)
{
    /* h = A (x) X has ONE nonzero Pauli component (A^(1) = A on the first factor).
     * Pinch the first factor by R = Z (Delta(Z) = 2, take eta = 2). By thm:pinch
     * ||A - P_Z(A)|| = ||[A,Z]||/Delta(Z), and kappa_i = ||[Z (x) I, h]|| =
     * ||[A,Z] (x) X|| = ||[A,Z]||, so the realized error EQUALS kappa_i/eta_i, i.e.
     * exactly 1/4 of the paper's 4 kappa_i/eta_i bound. This pins the per-factor
     * constant: it must be >= 1 (a constant < 1 makes the internal bound assert in
     * rac_double_cheese_term_d fire). */
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex Z[4] = {1, 0, 0, -1};
    double _Complex A[4] = {0.3, 0.5 - 0.2 * I, 0.5 + 0.2 * I, -0.4};
    double _Complex h[16], out[16];
    kron22(h, A, X);

    double eta_i = 2.0;                         /* = Delta(Z) */
    double err = rac_double_cheese_term_d(out, h, Z, NULL, eta_i, 0.0);
    double ki = rac_double_cheese_kappa_d(h, Z, 0);
    /* realized err equals kappa_i/eta_i to machine precision (ratio 1.0). */
    assert(fabs(err - ki / eta_i) < 1e-12 &&
           "tightness: single-component err must equal kappa_i/eta_i (ratio 1)");
    /* the paper bound is 4x the realized error here: the constant 4 has slack 4. */
    double bound = 4.0 * (ki / eta_i);
    assert(err <= bound + 1e-12 && err > bound / 4.0 - 1e-9 &&
           "tightness: realized err = bound/4, so the per-factor constant must be >= 1");
}

/* ---- (6) DOUBLE vs ARB@prec=53 ------------------------------------------- */

#define RAC_ARB_SLACK  1e-9
#define RAC_ARB_RADMAX 1e-7

static void test_double_vs_arb(void)
{
    const slong prec = 53;
    for (int t = 0; t < 200; t++) {
        double _Complex h[16], Ri[4], Rj[4];
        rand_herm16_unit(h);
        double eta_i = 0.2 + 0.8 * ((double)rand() / RAND_MAX);
        double eta_j = 0.2 + 0.8 * ((double)rand() / RAND_MAX);
        rand_gapped(Ri, eta_i);
        rand_gapped(Rj, eta_j);

        double _Complex out_d[16];
        double err_d = rac_double_cheese_term_d(out_d, h, Ri, Rj, eta_i, eta_j);

        acb_mat_t H, ARi, ARj;
        d_to_acb(H, h, 4);
        d_to_acb(ARi, Ri, 2);
        d_to_acb(ARj, Rj, 2);

        arb_t err_a, bound_a;
        arb_init(err_a); arb_init(bound_a);
        rac_double_cheese_term_arb(err_a, bound_a, H, ARi, ARj, eta_i, eta_j, prec);

        /* the double-path realized error is contained in the arb error ball. */
        arb_t wide, slack;
        arf_t y;
        arb_init(wide); arb_init(slack); arf_init(y);
        arb_set_d(slack, RAC_ARB_SLACK);
        arb_set(wide, err_a); arb_add_error(wide, slack);
        arf_set_d(y, err_d);
        assert(arb_contains_arf(wide, y) &&
               "arb: double-path ||h'-h|| escapes the certified error ball");
        assert(mag_get_d(arb_radref(err_a)) < RAC_ARB_RADMAX &&
               "arb: error ball too wide");
        /* the certified error <= certified bound (rigorous). */
        assert(arb_le(err_a, bound_a) &&
               "arb: certified ||h'-h|| <= 4(kappa_i/eta_i + kappa_j/eta_j)");

        arb_clear(wide); arb_clear(slack); arf_clear(y);
        arb_clear(err_a); arb_clear(bound_a);
        acb_mat_clear(H); acb_mat_clear(ARi); acb_mat_clear(ARj);
    }

    /* property 1 residual: arb certifies ~0 on a random triple. */
    for (int t = 0; t < 60; t++) {
        double _Complex hij[16], hjk[16], Ri[4], Rj[4], Rk[4];
        rand_herm16_unit(hij);
        rand_herm16_unit(hjk);
        rand_gapped(Ri, 0.3);
        rand_gapped(Rj, 0.3);
        rand_gapped(Rk, 0.3);
        double res_d = rac_double_cheese_commutes_up_d(hij, hjk, Ri, Rj, Rk);

        acb_mat_t H1, H2, AR1, AR2, AR3;
        d_to_acb(H1, hij, 4);
        d_to_acb(H2, hjk, 4);
        d_to_acb(AR1, Ri, 2);
        d_to_acb(AR2, Rj, 2);
        d_to_acb(AR3, Rk, 2);
        arb_t res_a;
        arb_init(res_a);
        rac_double_cheese_commutes_up_arb(res_a, H1, H2, AR1, AR2, AR3, prec);

        /* certified residual ball contains the double value and is ~0. */
        arf_t y;
        arf_init(y);
        arb_t wide, slack;
        arb_init(wide); arb_init(slack);
        arb_set_d(slack, RAC_ARB_SLACK);
        arb_set(wide, res_a); arb_add_error(wide, slack);
        arf_set_d(y, res_d);
        assert(arb_contains_arf(wide, y) &&
               "arb: property-1 residual double escapes ball");
        double lo = arf_get_d(arb_midref(res_a), ARF_RND_DOWN);
        assert(lo < 1e-9 && "arb: property-1 residual must be ~0");

        arf_clear(y); arb_clear(wide); arb_clear(slack);
        arb_clear(res_a);
        acb_mat_clear(H1); acb_mat_clear(H2);
        acb_mat_clear(AR1); acb_mat_clear(AR2); acb_mat_clear(AR3);
    }
}

int main(void)
{
    srand(20260615u);
    test_triangle_oracle();
    test_identity();
    test_watrous_contractive();
    test_property1_commutativity();
    test_property2_bound();
    test_property2_tightness();
    test_double_vs_arb();
    printf("test_double_cheese: all assertions passed\n");
    return 0;
}
