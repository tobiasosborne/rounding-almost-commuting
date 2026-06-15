/* test_pauli.c — cross-checks for the Pauli basis, single-qubit Pauli-coefficient
 * extraction, and the 2-qubit LOCAL Pauli decomposition (include/rac/rac_pauli.h,
 * realizing main.tex:1078-1094 and algebra-fact-pauli-decomposition
 * main.tex:1437-1467). Written to assert VALUES / paper equalities, never mere
 * "no crash" (CLAUDE.md Rules 5/6). The strongest checks:
 *
 *  1. ROUND-TRIP (Rule 6, the workhorse): for random and random-Hermitian 4x4 h,
 *     recompose(decompose(h)) == h entrywise to ~1e-12. This single check catches
 *     any index/tensor-convention error AND a dropped 1/2 (which would scale by 2).
 *  2. THE 1/2 GUARD (paper/FINDINGS.md §B1): exact coefficient values that go to
 *     2x if the 1/2 is dropped. coeff(Z,3)=1 (Z = 1*Z), coeff(I,0)=1, etc.
 *  3. HERMITICITY: for Hermitian h every A_s^(a) is Hermitian; for non-Hermitian
 *     h it need not be (main.tex:1442).
 *  4. KNOWN FIXTURE: h = X (x) |0><0| + (1/100) Z (x) |1><1| (the 2-qubit slice of
 *     the triangle term main.tex:826), with the A_s^(a) checked against the
 *     hand-derived components (|0><0|=(I+Z)/2, |1><1|=(I-Z)/2; FINDINGS §A3).
 *  5. DOUBLE vs ARB@prec=53: coefficients/components agree, with CERTIFIED
 *     containment (assert_certified: widened-ball containment + tight radius,
 *     reusing the test_qubit2x2.c style, NOT midpoint slack).
 *
 * Compiled WITHOUT -DNDEBUG so assert() is live.
 */
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac/rac_pauli.h"

/* ---- helpers ------------------------------------------------------------- */

static double frand(void) { return 2.0 * ((double)rand() / RAND_MAX) - 1.0; }

/* random general (non-Hermitian) 4x4 row-major complex matrix. */
static void rand_mat16(double _Complex h[16])
{
    for (int k = 0; k < 16; k++) h[k] = frand() + frand() * I;
}

/* random 4x4 Hermitian: H = (M + M^dagger)/2 of a random M. */
static void rand_herm16(double _Complex h[16])
{
    double _Complex M[16];
    rand_mat16(M);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            h[i * 4 + j] = 0.5 * (M[i * 4 + j] + conj(M[j * 4 + i]));
}

static double cdiff16(const double _Complex P[16], const double _Complex Q[16])
{
    double m = 0.0;
    for (int k = 0; k < 16; k++) {
        double e = cabs(P[k] - Q[k]);
        if (e > m) m = e;
    }
    return m;
}

static double cdiff4(const double _Complex P[4], const double _Complex Q[4])
{
    double m = 0.0;
    for (int k = 0; k < 4; k++) {
        double e = cabs(P[k] - Q[k]);
        if (e > m) m = e;
    }
    return m;
}

/* Is a 2x2 row-major matrix Hermitian to tol? */
static int is_herm4(const double _Complex A[4], double tol)
{
    return fabs(cimag(A[0])) <= tol && fabs(cimag(A[3])) <= tol &&
           cabs(A[1] - conj(A[2])) <= tol;
}

/* ---- 1. round-trip (decompose then recompose == identity) ----------------- */

static void test_roundtrip(void)
{
    for (int t = 0; t < 5000; t++) {
        double _Complex h[16], r[16];
        double _Complex As[4][4];
        if (t & 1) rand_herm16(h); else rand_mat16(h);
        rac_local_pauli_decompose_d(As, h);
        rac_local_pauli_recompose_d(r, As);
        /* EXACT identity h = sum_a A_s^(a) (x) sigma^a (main.tex:1440). A dropped
         * 1/2 would make r = 2h here (max diff ~ |h|, not ~1e-12). */
        assert(cdiff16(h, r) < 1e-12 && "Pauli decompose/recompose round-trip");
    }

    /* single-qubit expand/extract round-trip too: A = expand(coeff(A)). */
    for (int t = 0; t < 5000; t++) {
        double _Complex A[4], c[4], B[4];
        A[0] = frand() + frand() * I; A[1] = frand() + frand() * I;
        A[2] = frand() + frand() * I; A[3] = frand() + frand() * I;
        for (int a = 0; a < 4; a++) c[a] = rac_pauli_coeff_d(A, a);
        rac_pauli_expand_d(B, c);
        assert(cdiff4(A, B) < 1e-12 && "single-qubit coeff/expand round-trip");
    }
}

/* ---- 2. the 1/2 guard (exact values; 2x if the 1/2 is dropped) ------------ */

static void test_half_guard(void)
{
    double _Complex P[4];
    /* coeff(sigma^b, a) = (1/2) Tr[sigma^a sigma^b] = delta_ab (NOT 2 delta_ab).
     * Dropping the 1/2 gives 2 on the diagonal -> these asserts go RED. */
    for (int b = 0; b < 4; b++) {
        rac_pauli_d(P, b);
        for (int a = 0; a < 4; a++) {
            double _Complex c = rac_pauli_coeff_d(P, a);
            double want = (a == b) ? 1.0 : 0.0;
            assert(cabs(c - want) < 1e-14 && "coeff(sigma^b,a) = delta_ab");
        }
    }

    /* Spelled out per the task: coeff(Z,3)=1 (Z = 1*Z, NOT 2), coeff(I,0)=1. */
    rac_pauli_d(P, 3); /* Z */
    assert(cabs(rac_pauli_coeff_d(P, 3) - 1.0) < 1e-14 && "coeff(Z,3) must be 1");
    rac_pauli_d(P, 0); /* I */
    assert(cabs(rac_pauli_coeff_d(P, 0) - 1.0) < 1e-14 && "coeff(I,0) must be 1");
    rac_pauli_d(P, 1); /* X */
    assert(cabs(rac_pauli_coeff_d(P, 1) - 1.0) < 1e-14 && "coeff(X,1) must be 1");

    /* A scaled example: A = 3*Z + 5*I has coeff_3 = 3, coeff_0 = 5 (the 1/2
     * makes this exact; without it they would be 6 and 10). */
    double _Complex A[4] = {5.0 + 3.0, 0, 0, 5.0 - 3.0}; /* 5I + 3Z = diag(8,2) */
    assert(cabs(rac_pauli_coeff_d(A, 0) - 5.0) < 1e-14 && "coeff_0 of 5I+3Z = 5");
    assert(cabs(rac_pauli_coeff_d(A, 3) - 3.0) < 1e-14 && "coeff_3 of 5I+3Z = 3");
    assert(cabs(rac_pauli_coeff_d(A, 1) - 0.0) < 1e-14);
    assert(cabs(rac_pauli_coeff_d(A, 2) - 0.0) < 1e-14);
}

/* ---- 3. hermiticity of the components (main.tex:1442) --------------------- */

static void test_hermiticity(void)
{
    /* Hermitian h => every A_s^(a) Hermitian. */
    for (int t = 0; t < 2000; t++) {
        double _Complex h[16];
        double _Complex As[4][4];
        rand_herm16(h);
        rac_local_pauli_decompose_d(As, h);
        for (int a = 0; a < 4; a++)
            assert(is_herm4(As[a], 1e-12) && "Hermitian h => A_s^(a) Hermitian");
    }

    /* A non-Hermitian h need NOT give Hermitian components: exhibit one. Use
     * h = (X (x) I) * i (purely imaginary multiple) — non-Hermitian, and its
     * A^0 = i X is not Hermitian. */
    double _Complex h[16];
    double _Complex As[4][4];
    double _Complex iX[4]   = {0, 1.0 * I, 1.0 * I, 0};
    double _Complex Id[4]   = {1, 0, 0, 1};
    /* build h = iX (x) I by recompose with only A^0 = iX. */
    for (int a = 0; a < 4; a++)
        for (int k = 0; k < 4; k++) As[a][k] = (a == 0) ? iX[k] : 0.0;
    rac_local_pauli_recompose_d(h, As);
    rac_local_pauli_decompose_d(As, h);
    assert(!is_herm4(As[0], 1e-9) && "non-Hermitian h: A^0 = iX not Hermitian");
    (void)Id;
}

/* ---- 4. known fixture (the 2-qubit triangle slice, main.tex:826) ---------- */

/* Build h = X (x) |0><0| + (1/100) Z (x) |1><1| as a 4x4 row-major matrix in the
 * |i_s i_r> basis (qubit s = high bit). |0><0|=diag(1,0), |1><1|=diag(0,1). */
static void build_fixture(double _Complex h[16])
{
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex Z[4] = {1, 0, 0, -1};
    const double _Complex p0[4] = {1, 0, 0, 0}; /* |0><0| */
    const double _Complex p1[4] = {0, 0, 0, 1}; /* |1><1| */
    for (int k = 0; k < 16; k++) h[k] = 0.0;
    /* (P (x) Q)[(2 i_s + i_r)*4 + (2 j_s + j_r)] = P_{i_s j_s} Q_{i_r j_r}. */
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++) {
                    int idx = (2 * is + ir) * 4 + (2 * js + jr);
                    h[idx] += X[is * 2 + js] * p0[ir * 2 + jr];
                    h[idx] += 0.01 * Z[is * 2 + js] * p1[ir * 2 + jr];
                }
}

static void test_fixture(void)
{
    double _Complex h[16];
    double _Complex As[4][4];
    build_fixture(h);
    rac_local_pauli_decompose_d(As, h);

    /* Hand-derived (|0><0|=(I+Z)/2, |1><1|=(I-Z)/2, FINDINGS §A3):
     *   h = (1/2)X(x)I + (1/2)X(x)Z + (1/200)Z(x)I - (1/200)Z(x)Z
     * so   A^0 = (1/2)X + (1/200)Z,  A^3 = (1/2)X - (1/200)Z,  A^1 = A^2 = 0. */
    const double _Complex X[4] = {0, 1, 1, 0};
    const double _Complex Z[4] = {1, 0, 0, -1};
    double _Complex A0[4], A3[4], ZERO[4] = {0, 0, 0, 0};
    for (int k = 0; k < 4; k++) {
        A0[k] = 0.5 * X[k] + 0.005 * Z[k];
        A3[k] = 0.5 * X[k] - 0.005 * Z[k];
    }
    assert(cdiff4(As[0], A0) < 1e-13 && "fixture A^0 = (1/2)X + (1/200)Z");
    assert(cdiff4(As[1], ZERO) < 1e-13 && "fixture A^1 = 0");
    assert(cdiff4(As[2], ZERO) < 1e-13 && "fixture A^2 = 0");
    assert(cdiff4(As[3], A3) < 1e-13 && "fixture A^3 = (1/2)X - (1/200)Z");

    /* recompose returns the fixture exactly. */
    double _Complex r[16];
    rac_local_pauli_recompose_d(r, As);
    assert(cdiff16(h, r) < 1e-13 && "fixture round-trip");

    /* h is Hermitian, so all components Hermitian. */
    for (int a = 0; a < 4; a++)
        assert(is_herm4(As[a], 1e-13) && "fixture: components Hermitian");
}

/* ---- 4b. TRANSPOSE-DISCRIMINATING fixture (pins decompose independently) ----
 *
 * The §4 fixture above (X(x)|0><0| + (1/100)Z(x)|1><1|) has A^0, A^3 both
 * SYMMETRIC (X and Z are symmetric, the (1/2)X +- (1/200)Z components have equal
 * off-diagonals and zero antisymmetric part), and uses only sigma^0=I, sigma^3=Z
 * on the r-factor — both SYMMETRIC sigmas. So it is TRANSPOSE-BLIND on both
 * indices: a shared transpose bug (a) on the s-index (swap i_s <-> j_s in the h
 * access) or (b) on the k_r/l_r r-index would leave every assertion above GREEN.
 * The round-trip in §1 only catches such a bug because recompose() is a separate
 * implementation; it does NOT pin decompose() on its own. This fixture does.
 *
 * Construction (qubit s = high bit; A0, A2 chosen with genuine asymmetry):
 *     h = A0 (x) I  +  A2 (x) Y,
 *     A0 = [[1,2],[3,4]]   (off-diagonal 2 != 3 -> s-index ASYMMETRIC),
 *     A2 = [[0,1],[0,0]]   (non-Hermitian, single asymmetric off-diagonal entry),
 *     Y  = [[0,-i],[i,0]]  (ANTISYMMETRIC -> r-index k_r/l_r transpose flips sign).
 *
 * The local Pauli decomposition is read off directly from the tensor form via
 * the orthogonality Tr[sigma^a sigma^b] = 2 delta_ab (main.tex:1452): for any
 * h = sum_b B_b (x) sigma^b, eqn:A-S-Alpha gives A^a = B_a exactly. Hence the
 * EXACT hand-derived components are
 *     A^0 = A0 = [[1,2],[3,4]],   A^2 = A2 = [[0,1],[0,0]],   A^1 = A^3 = 0.
 * (Verified entrywise by the index sum (A^a)_{i_s j_s}
 *   = (1/2) sum_{k_r,l_r}(sigma^a)_{k_r l_r} h[(2 i_s+l_r)*4 + (2 j_s+k_r)].)
 *
 * WHY this is transpose-discriminating (each index independently):
 *  - s-index transpose (swap i_s <-> j_s): A^0 -> A0^T = [[1,3],[2,4]] != A0, and
 *    A^2 -> A2^T = [[0,0],[1,0]] != A2. CAUGHT by the A^0 and A^2 asserts below.
 *  - k_r/l_r r-index transpose: A^0 is unaffected (I is symmetric), but A^2 picks
 *    up Y's antisymmetry and becomes [[0,-1],[0,0]] != A2. CAUGHT by the A^2
 *    assert below. So a transpose on EITHER index reddens THIS fixture alone,
 *    with no reliance on recompose(). */

/* Build h = A0 (x) I + A2 (x) Y, 4x4 row-major in the |i_s i_r> basis. */
static void build_asym_fixture(double _Complex h[16])
{
    const double _Complex Id[4] = {1, 0, 0, 1};
    const double _Complex Y[4]  = {0, -1.0 * I, 1.0 * I, 0};
    const double _Complex A0[4] = {1, 2, 3, 4};
    const double _Complex A2[4] = {0, 1, 0, 0};
    for (int k = 0; k < 16; k++) h[k] = 0.0;
    /* (P (x) Q)[(2 i_s + i_r)*4 + (2 j_s + j_r)] = P_{i_s j_s} Q_{i_r j_r}. */
    for (int is = 0; is < 2; is++)
        for (int ir = 0; ir < 2; ir++)
            for (int js = 0; js < 2; js++)
                for (int jr = 0; jr < 2; jr++) {
                    int idx = (2 * is + ir) * 4 + (2 * js + jr);
                    h[idx] += A0[is * 2 + js] * Id[ir * 2 + jr];
                    h[idx] += A2[is * 2 + js] * Y[ir * 2 + jr];
                }
}

/* The double-path discrimination check and the arb counterpart live in
 * test_fixture_transpose_discriminating(), placed after the §5 acb helpers it
 * reuses (assert_certified_acb, d16_to_acb_mat). */

/* ---- 5. double vs arb@prec=53 (certified) --------------------------------- */

#define RAC_ARB_SLACK  1e-12
#define RAC_ARB_RADMAX 1e-10

/* double value dval lies inside the WIDENED arb ball, and the ORIGINAL ball is
 * tight (radius < RAD_MAX). Reuses the test_qubit2x2.c assert_certified style:
 * widened-ball containment + tight radius, NOT midpoint slack. */
static void assert_certified(const arb_t ball, double dval)
{
    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set(wide, ball);
    arb_set_d(slack, RAC_ARB_SLACK);
    arb_add_error(wide, slack);
    arf_set_d(y, dval);
    assert(arb_contains_arf(wide, y) &&
           "arb certification: double value escapes widened ball");
    double rad = mag_get_d(arb_radref(ball));
    assert(rad < RAC_ARB_RADMAX &&
           "arb certification: ball radius too wide");
    arb_clear(wide); arb_clear(slack); arf_clear(y);
}

/* certify a complex value: real and imag parts each pass assert_certified. */
static void assert_certified_acb(const acb_t ball, double _Complex dval)
{
    assert_certified(acb_realref(ball), creal(dval));
    assert_certified(acb_imagref(ball), cimag(dval));
}

static void d16_to_acb_mat(acb_mat_t out, const double _Complex h[16])
{
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(h[i * 4 + j]), cimag(h[i * 4 + j]));
}

static void d4_to_acb_mat(acb_mat_t out, const double _Complex A[4])
{
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            acb_set_d_d(acb_mat_entry(out, i, j),
                        creal(A[i * 2 + j]), cimag(A[i * 2 + j]));
}

/* §4b body (defined here to reuse the §5 acb helpers above). Pins both
 * rac_local_pauli_decompose_d and _arb against the EXACT hand values
 * A^0 = [[1,2],[3,4]], A^2 = [[0,1],[0,0]], A^1 = A^3 = 0, independently of
 * recompose(). */
static void test_fixture_transpose_discriminating(void)
{
    double _Complex h[16];
    double _Complex As_d[4][4];
    build_asym_fixture(h);
    rac_local_pauli_decompose_d(As_d, h);

    /* EXACT hand-derived components (see §4b block comment): A^0 = A0, A^2 = A2,
     * A^1 = A^3 = 0. Both A^0 and A^2 are NON-symmetric in the s-index, and A^2
     * rides on the antisymmetric Y on the r-factor; either an s-index or a
     * k_r/l_r transpose in decompose() breaks at least one of these. */
    const double _Complex A0[4]   = {1, 2, 3, 4};
    const double _Complex A2[4]   = {0, 1, 0, 0};
    const double _Complex ZERO[4] = {0, 0, 0, 0};
    assert(cdiff4(As_d[0], A0) < 1e-12 &&
           "asym fixture A^0 = [[1,2],[3,4]] (s-index transpose-discriminating)");
    assert(cdiff4(As_d[1], ZERO) < 1e-12 && "asym fixture A^1 = 0");
    assert(cdiff4(As_d[2], A2) < 1e-12 &&
           "asym fixture A^2 = [[0,1],[0,0]] (s- and r-index transpose-discriminating)");
    assert(cdiff4(As_d[3], ZERO) < 1e-12 && "asym fixture A^3 = 0");

    /* arb counterpart: decompose_arb against the SAME hand values, certified
     * (assert_certified_acb: widened-ball containment + tight radius). */
    acb_mat_t H, As[4];
    acb_mat_init(H, 4, 4);
    for (int a = 0; a < 4; a++) acb_mat_init(As[a], 2, 2);
    d16_to_acb_mat(H, h);
    rac_local_pauli_decompose_arb(As, H, 53);

    const double _Complex *want[4] = {A0, ZERO, A2, ZERO};
    for (int a = 0; a < 4; a++)
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
                assert_certified_acb(acb_mat_entry(As[a], i, j),
                                     want[a][i * 2 + j]);

    for (int a = 0; a < 4; a++) acb_mat_clear(As[a]);
    acb_mat_clear(H);
}

static void test_double_vs_arb(void)
{
    const slong prec = 53;

    /* (a) single-qubit coefficient extraction: c_a^d vs c_a^arb, certified. */
    for (int t = 0; t < 1000; t++) {
        double _Complex A[4];
        A[0] = frand() + frand() * I; A[1] = frand() + frand() * I;
        A[2] = frand() + frand() * I; A[3] = frand() + frand() * I;
        acb_mat_t M;
        acb_mat_init(M, 2, 2);
        d4_to_acb_mat(M, A);
        for (int a = 0; a < 4; a++) {
            double _Complex cd = rac_pauli_coeff_d(A, a);
            acb_t ca;
            acb_init(ca);
            rac_pauli_coeff_arb(ca, M, a, prec);
            assert_certified_acb(ca, cd);
            acb_clear(ca);
        }
        acb_mat_clear(M);
    }

    /* (b) local decomposition: each entry of each A_s^(a), double vs arb,
     * certified. Hermitian and general h. */
    for (int t = 0; t < 1000; t++) {
        double _Complex h[16];
        double _Complex As_d[4][4];
        if (t & 1) rand_herm16(h); else rand_mat16(h);
        rac_local_pauli_decompose_d(As_d, h);

        acb_mat_t H, As[4];
        acb_mat_init(H, 4, 4);
        for (int a = 0; a < 4; a++) acb_mat_init(As[a], 2, 2);
        d16_to_acb_mat(H, h);
        rac_local_pauli_decompose_arb(As, H, prec);

        for (int a = 0; a < 4; a++)
            for (int i = 0; i < 2; i++)
                for (int j = 0; j < 2; j++)
                    assert_certified_acb(acb_mat_entry(As[a], i, j),
                                         As_d[a][i * 2 + j]);

        /* arb round-trip: recompose(decompose(H)) contains the input H. */
        acb_mat_t R;
        acb_mat_init(R, 4, 4);
        rac_local_pauli_recompose_arb(R, As, prec);
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                assert_certified_acb(acb_mat_entry(R, i, j), h[i * 4 + j]);

        for (int a = 0; a < 4; a++) acb_mat_clear(As[a]);
        acb_mat_clear(H); acb_mat_clear(R);
    }

    /* (c) arb Pauli accessor exactly matches the double Paulis (zero radius). */
    for (int a = 0; a < 4; a++) {
        double _Complex Pd[4];
        rac_pauli_d(Pd, a);
        acb_mat_t Pa;
        acb_mat_init(Pa, 2, 2);
        rac_pauli_arb(Pa, a);
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
                assert_certified_acb(acb_mat_entry(Pa, i, j), Pd[i * 2 + j]);
        acb_mat_clear(Pa);
    }
}

int main(void)
{
    srand(20260615u);
    test_roundtrip();
    test_half_guard();
    test_hermiticity();
    test_fixture();
    test_fixture_transpose_discriminating();
    test_double_vs_arb();
    printf("test_pauli: all assertions passed\n");
    return 0;
}
