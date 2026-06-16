/* rac_adversarial.c — the 5 adversarial instance generators declared in
 * rac_adversarial.h (bead rac-a6m.1). DETERMINISTIC closed-form 2x2 / 4x4
 * Hermitian constructions, each engineered to sit on the boundary of one rounding
 * hypothesis. See the header for the per-generator knob -> property contracts and
 * the main.tex line + paper/FINDINGS.md § each is anchored to. Test/bench
 * infrastructure (no main(), no RNG); mirrors the sibling aic_adversarial.c.
 *
 * Storage layout (include/rac/rac_pauli.h): 2x2 = length-4 row-major
 * [A00,A01,A10,A11]; 4x4 = length-16 row-major over |i_s i_r>. Hermitian, operator
 * norm (CLAUDE.md). The gap of a real-diagonal 2x2 diag(p,q) is |p-q| (the closed
 * form Delta = sqrt((a-d)^2 + 4|b|^2), main.tex:983-985, with b = 0); the
 * generators that need an EXACT gap therefore use diagonals so the property is
 * exact to rounding, not contaminated by an off-diagonal radicand. Generator (b)
 * deliberately ADDS an off-diagonal and a shift because there the conditioning IS
 * the property (FINDINGS §C7).
 *
 * MEASURED anchors (asserted by tests/test_adversarial.c, double path):
 *   (a) eta=1e-3,delta=+1e-9: Delta-eta = +1e-9; delta=-1e-9: -1e-9 (sign flip)
 *   (b) g=1.0: Delta=1.0; g=1.5e-8: Delta=1.5e-8 (1/Delta = 6.7e7), trace=1, off-diag!=0
 *   (c) eps=1.0: ||[A,B]||=1.0; eps=2.0: ||[A,B]||=2.0 (saturated); eps=0: 0
 *   (d) r=0.5: ||[A,B]||=1.0; r=1e-12: ||[A,B]||=2e-12 (zero-straddler); r=0: 0
 *   (e) eta=0.1: 2nd-factor gap 0.1, ||h||<=1; eta=0: h = A(x)I exactly 1-local
 */
#include <assert.h>
#include <complex.h>
#include <math.h>

#include "rac_adversarial.h"

/* Kronecker product of two 2x2 row-major buffers into a 4x4 row-major buffer over
 * the ordered basis |i_s i_r> (rac_pauli.h layout): h[(2a+c)*4 + (2b+d)] =
 * A[2a+b] * B[2c+d]. */
static void kron2(double _Complex h[16], const double _Complex A[4],
                  const double _Complex B[4])
{
    for (int a = 0; a < 2; a++)
        for (int b = 0; b < 2; b++)
            for (int c = 0; c < 2; c++)
                for (int d = 0; d < 2; d++)
                    h[(2 * a + c) * 4 + (2 * b + d)] = A[2 * a + b] * B[2 * c + d];
}

/* (a) near-threshold gap pivot. A = diag(-(eta+delta)/2, (eta+delta)/2), so
 * Delta(A) = |(-(eta+delta)/2) - ((eta+delta)/2)| = eta + delta EXACTLY. The
 * straddle of the Delta >< eta decision (rac_round_pivot.c). */
void rac_adv_gap_at(double _Complex A[4], double eta, double delta)
{
    assert(eta > 0.0 && "rac_adv_gap_at: eta must be > 0 (a gap threshold)");
    double half = (eta + delta) / 2.0;
    A[0] = -half;
    A[1] = 0.0;
    A[2] = 0.0;
    A[3] = half;
}

/* (b) ill-conditioned pinch pivot. A = s I + (g/2)(cos2t Z + sin2t X), s = 1/2,
 * 2t = pi/4 (so cos2t = sin2t = 1/sqrt2 != 0, A both rotated AND shifted — the two
 * FINDINGS §C7 anti-vacuity channels). Delta(A) = g EXACTLY: a unit-trace shift s
 * does not change the gap, and the spectral gap of s I + (g/2) n.sigma with unit n
 * is g (the eigenvalues are s +/- g/2). The Bloch direction n = (1/sqrt2,0,1/sqrt2)
 * is a unit vector by construction (cos2t^2 + sin2t^2 = 1), so n.sigma has gap 2 and
 * (g/2) n.sigma has gap g; we set 1/sqrt2 = sqrt(0.5) directly (no M_PI). */
void rac_adv_small_gap(double _Complex A[4], double g)
{
    assert(g > 0.0 && "rac_adv_small_gap: g (the gap) must be > 0");
    const double s = 0.5;                 /* O(1) diagonal shift: the RHS channel */
    const double inv_sqrt2 = sqrt(0.5);   /* cos(pi/4) = sin(pi/4) */
    double cz = inv_sqrt2;                /* cos2t */
    double sx = inv_sqrt2;               /* sin2t -> off-diagonal: the LHS channel */
    A[0] = s + (g / 2.0) * cz;            /* s + (g/2) cos2t */
    A[1] = (g / 2.0) * sx;                /* (g/2) sin2t (real) */
    A[2] = (g / 2.0) * sx;
    A[3] = s - (g / 2.0) * cz;            /* s - (g/2) cos2t */
}

/* (c) maximally-non-commuting pair. A = (eps/2) X, B = Y; [A,B] = (eps/2)[X,Y] =
 * (eps/2)(2 i Z) = eps i Z, so ||[A,B]|| = eps EXACTLY (||Z|| = 1). The saturating
 * witness of ||[A,B]|| <= eps (main.tex:993). */
void rac_adv_maxcomm(double _Complex A[4], double _Complex B[4], double eps)
{
    assert(eps >= 0.0 && eps <= 2.0 &&
           "rac_adv_maxcomm: eps in [0,2] (keeps ||A|| = eps/2 <= 1)");
    const double h = eps / 2.0;
    A[0] = 0.0;  A[1] = h;     A[2] = h;      A[3] = 0.0;   /* (eps/2) X */
    B[0] = 0.0;  B[1] = -1.0 * I;  B[2] = 1.0 * I;  B[3] = 0.0; /* Y */
}

/* (d) zero-straddling commutator. A = Z, B = Z + r X; [A,B] = [Z, r X] =
 * r [Z,X] = r (2 i Y), so ||[A,B]|| = 2 r EXACTLY (the Z self-commutator is 0).
 * As r -> 0 the norm ball collapses onto 0 (the §C8 arb_sqrt straddle). */
void rac_adv_near_commuting(double _Complex A[4], double _Complex B[4], double r)
{
    assert(r >= 0.0 && "rac_adv_near_commuting: r must be >= 0");
    A[0] = 1.0;  A[1] = 0.0;  A[2] = 0.0;  A[3] = -1.0;       /* Z */
    B[0] = 1.0;  B[1] = r;    B[2] = r;    B[3] = -1.0;       /* Z + r X */
}

/* (e) near-1-local 4x4 snap term. h = A (x) B with A = (1/2)(I+Z) = diag(1,0)
 * (gap 1, firmly gapped) and B = diag(1 - eta/2, 1 + eta/2) (gap = eta EXACTLY,
 * the eta_1-boundary second factor). The 4x4 is built by kron2. ||h|| = ||A||
 * ||B|| <= 1 for eta <= 2 (A, B PSD with top eigenvalue <= 1). */
void rac_adv_almost_1local(double _Complex h[16], double eta)
{
    assert(eta >= 0.0 && eta <= 2.0 &&
           "rac_adv_almost_1local: eta in [0,2] (keeps ||B|| <= 1)");
    double _Complex A[4] = {1.0, 0.0, 0.0, 0.0};            /* (1/2)(I+Z) */
    double _Complex B[4] = {1.0 - eta / 2.0, 0.0, 0.0, 1.0 + eta / 2.0};
    kron2(h, A, B);
}
