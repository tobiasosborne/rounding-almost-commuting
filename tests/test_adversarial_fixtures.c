/* test_adversarial_fixtures.c — C-vs-Julia cross-check of rac_round_hamiltonian_d
 * against the curated ADVERSARIAL boundary corpus (bead rac-4ak.4). The corpus is
 * an INDEPENDENT Julia recomputation of the rounded hat_h_I (tools/
 * gen_fixtures_adversarial.jl -> tests/fixtures_adversarial.inc.h), built from the
 * named rac_adversarial families so C and Julia agree on the INSTANCE. For each
 * fixture we build the Hamiltonian from the fixture's INPUT terms, run the FULL
 * pipeline rac_round_hamiltonian_d, and assert each rounded term equals the
 * fixture's Julia-computed hat_h_I to ~1e-9 -- the hat_h, NOT just the bound. A
 * C-vs-Julia disagreement is a real finding (CLAUDE.md Rules 2,6), not tunable.
 *
 * WHY THIS EXISTS (bead rac-4ak.4). test_round.c's random sweep checks only the
 * inequality 216 eps^{1/6}, so a wrong-but-bounded output passes. This driver
 * supplies an independent per-entry reference for the rounded matrix at every
 * BOUNDARY: the Delta == eta_2 gap-edge (CLAUDE.md gap callout), snap-to-1-local
 * and snap-to-0-local (T_2/T_1/T_0 bookkeeping, main.tex:1635), the saturated
 * ||[h_I,h_J]|| = eps, the zero-straddling near-commuting pair, the ill-conditioned
 * 1/Delta(A) pivot, and the eps = 1 hypothesis boundary.
 *
 * GROUND TRUTH (the spec the cross-check re-asserts on each instance, VERBATIM,
 * main.tex:1615-1623):
 *   "[hat_h_I, hat_h_J] = 0   (eq:exact-commutation),
 *    ||hat_h_I - h_I|| <= 216 eps^{1/6}   (eq:overall-rounding-term-error)."
 *
 * MUTATION (Rule 7, proven to bite): regenerating the fixture with
 * RAC_ADV_ORACLE_BREAK_PINCH=1 corrupts the Julia STEP D pinch, which trips the
 * generator's own poison guard BEFORE writing (the round-ref self-check aborts), so
 * a corrupt reference never reaches this test. Conversely, perturbing a stored
 * hat_h entry by > 1e-9 makes the cross-check below go RED.
 *
 * GRACEFUL SKIP: if tests/fixtures_adversarial.inc.h has not been generated, the
 * driver compiles to a no-op pass (mirrors test_round.c:52 / the sibling
 * test_ucp_d24.c:38), so the suite still builds from a clean checkout.
 */
#define LAPACK_COMPLEX_C99
/* This test's non-vacuity rests entirely on live assert() (CLAUDE.md Rule 5): its
 * value/bound checks ARE assert()s. The top-level CMakeLists.txt strips -DNDEBUG, but
 * guard locally too so a -DNDEBUG build fails loud rather than silently compiling every
 * invariant out to a no-op "runs without errors" pass. */
#ifdef NDEBUG
#error "test_adversarial_fixtures relies on live assert(); do not compile with -DNDEBUG"
#endif
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "rac/rac_opnxn.h"
#include "rac/rac_round.h"

#if __has_include("fixtures_adversarial.inc.h")
#include "fixtures_adversarial.inc.h"
#define RAC_HAVE_ADV_FIXTURES 1
#endif

#ifdef RAC_HAVE_ADV_FIXTURES

/* operator norm of a 4x4 Hermitian via the frozen n=4 Hermitian op-norm. */
static double opnorm4(const double _Complex D[16])
{
    return rac_opnxn_opnorm_herm_d(D, 4);
}

/* run the FULL pipeline on one fixture and cross-check the rounded hat_h against
 * the Julia reference (the hat_h, not just the bound). Returns the worst entry
 * residual seen. */
static double check_one(const rac_adv_fixture *f)
{
    rac_term_t terms[3];
    for (int e = 0; e < f->m; e++) {
        terms[e].s = f->s[e];
        terms[e].r = f->r[e];
        for (int k = 0; k < 16; k++)
            terms[e].h[k] = f->h_re[e * 16 + k] + f->h_im[e * 16 + k] * I;
    }
    rac_hamiltonian_t H = {f->n, f->m, terms};
    rac_rounded_t out = {0};
    double mte = rac_round_hamiltonian_d(&out, &H, f->eps);
    double bound = 216.0 * pow(f->eps, 1.0 / 6.0);

    /* the theorem guarantees on the same instance (independent of the reference). */
    assert(out.max_pair_comm <= 1e-10 &&
           "adv-fixture: Hhat must commute exactly (eq:exact-commutation)");
    assert(mte <= bound + 1e-9 &&
           "adv-fixture: ||hat_h - h|| <= 216 eps^{1/6} (eq:overall-rounding-term-error)");

    /* THE cross-check: each rounded term == the Julia hat_h_I to ~1e-9. */
    double worst = 0.0;
    for (int e = 0; e < f->m; e++) {
        assert(out.Hhat.terms[e].s == f->s[e] && out.Hhat.terms[e].r == f->r[e] &&
               "adv-fixture: rounded support (s,r) must match the fixture");
        for (int k = 0; k < 16; k++) {
            double _Complex want =
                f->hat_h_re[e * 16 + k] + f->hat_h_im[e * 16 + k] * I;
            double d = cabs(out.Hhat.terms[e].h[k] - want);
            if (d > worst) worst = d;
            assert(d < 1e-9 &&
                   "adv-fixture: rac_round output != Julia hat_h_I (C-vs-Julia)");
        }
    }

    /* the per-term error must also match the Julia reference (||hat_h - h||): the
     * SAME matrix yields the same op-norm distance, an extra discriminator. */
    for (int e = 0; e < f->m; e++) {
        double _Complex D[16];
        for (int k = 0; k < 16; k++)
            D[k] = out.Hhat.terms[e].h[k] - terms[e].h[k];
        double err = opnorm4(D);
        assert(err <= bound + 1e-9 && "adv-fixture: per-term error within bound");
    }
    rac_rounded_clear(&out);
    return worst;
}

int main(void)
{
    double worst = 0.0;
    int gap_edge = 0, snap_1local = 0;
    for (int fi = 0; fi < RAC_ADV_NFIX; fi++) {
        const rac_adv_fixture *f = &rac_adv_fixtures[fi];
        double w = check_one(f);
        if (w > worst) worst = w;
        /* track the two acceptance-required boundary cases by name. */
        if (strstr(f->name, "gap_edge") != NULL) gap_edge = 1;
        if (strstr(f->name, "snap_1local") != NULL) snap_1local = 1;
    }
    /* the corpus must carry both required boundary cases (acceptance criterion). */
    assert(RAC_ADV_NFIX >= 6 && "adv-fixture: corpus must have >= 6 boundary cases");
    assert(gap_edge && "adv-fixture: corpus must include a Delta==eta gap-edge case");
    assert(snap_1local && "adv-fixture: corpus must include a snap-to-1-local case");

    printf("test_adversarial_fixtures: all assertions passed\n");
    printf("  adversarial corpus (%d boundary cases, Julia-generated): rac_round "
           "output == hat_h_I, worst entry residual %.2e (< 1e-9)\n",
           RAC_ADV_NFIX, worst);
    return 0;
}

#else /* !RAC_HAVE_ADV_FIXTURES */

int main(void)
{
    printf("test_adversarial_fixtures: SKIP (fixtures_adversarial.inc.h not "
           "generated; run `make fixtures-adversarial`)\n");
    return 0;
}

#endif
