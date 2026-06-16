/* rac_test.h — header-only test harness for the RAC cross-check suite (bead
 * rac-a6m.3). Mirrors the sibling ../almost-idempotent-channels/tests/aic_test.h
 * (CLAUDE.md Law 2: reuse, do not reinvent), renamed aic->rac. Every later
 * module's red-green TDD (CLAUDE.md Rule 7) drives through these assertion macros
 * and the arb/acb certified-agreement predicates.
 *
 * Fail-loud (CLAUDE.md Rule 4): a failed check prints file:line + a concrete
 * message to stderr and abort()s. "Runs without errors" is not a pass (Rule 5):
 * RAC_CHECK_* assert a value/bound, and rac_test_checks counts them so a test
 * reports how many invariants it actually exercised (rac_test_report prints a
 * greppable "CHECKS <name> n=<count>" line, machine-readable).
 *
 * THE CERTIFIED PREDICATES this header centralizes (previously re-defined inline
 * per arb test, e.g. test_transitivity.c:334-355, test_pinch.c:281-299,
 * test_simdiag.c:285-306):
 *
 *  - rac_acb_close(a, b, tol): returns 1 iff the ball |a-b| is CERTAINLY <= tol.
 *    Forms a-b (acb_sub), takes its magnitude as an arb ball (acb_abs, which
 *    encloses every |a-b| value), and asks arb_le(|a-b|, tol) — nonzero by FLINT
 *    semantics only when EVERY value of the first ball is <= every value of the
 *    second. A "close" verdict is thus a rigorous enclosure statement, not a
 *    midpoint comparison; a ball that lost precision (wide |a-b|) fails LOUDLY
 *    rather than passing by accident.
 *
 *  - rac_double_close(x, ref, tol): the prec=53 cross-check (CLAUDE.md primary
 *    cross-check). x (a double-path scalar) enters as a zero-radius arb, |x-ref|
 *    keeps ref's radius, and we require it <= tol (arb_le, rigorous).
 *
 *  - rac_eigset_close(d, a, n, tol): eigenvalue/singular-value SETS compared
 *    SORTED ascending (the two solvers may order/phase differently, so position
 *    is meaningless; CLAUDE.md Rule 6: compare as sets). NEITHER input mutated.
 *
 *  - rac_assert_certified(ball, dval) / RAC_CHECK_CERTIFIED(ball, dval): the
 *    shared "assert_certified" the three arb tests each copied. It is STRONGER
 *    than rac_acb_close: it certifies (i) the prec=53 double `dval` lies in the
 *    ball WIDENED by RAC_ARB_SLACK (catches a biased midpoint) AND (ii) the
 *    ORIGINAL ball radius is tight, < RAC_ARB_RADMAX (rejects a junk-wide ball
 *    that would otherwise contain anything). Both halves are load-bearing — the
 *    radius check is what makes "the double lands in the ball" non-vacuous.
 *
 * Header-only: no test-framework dependency, no global state beyond one counter.
 * Include after the FLINT headers you need (acb / arb / arf).
 */
#ifndef RAC_TEST_H
#define RAC_TEST_H

#include <stdio.h>
#include <stdlib.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>
#include <flint/arf.h>

/* The comfortable-gap certification tolerances the three arb tests duplicated
 * verbatim (test_pinch.c:281-282, test_simdiag.c:285-286,
 * test_transitivity.c:334-335). RAC_ARB_SLACK widens the ball before the
 * containment test (so a slightly biased midpoint is still caught); RAC_ARB_RADMAX
 * is the tight-radius ceiling (a wider ball is a lost-precision failure, not a
 * pass). The near-threshold tests deliberately use their OWN Delta-scaled bounds
 * (test_pinch.c assert_certified_nt) and do not go through this header. */
#define RAC_ARB_SLACK  1e-12
#define RAC_ARB_RADMAX 1e-10

/* Count of checks exercised in the current binary (Rule 5: report how many
 * invariants ran, not just that nothing crashed). */
static long rac_test_checks = 0;

/* Fail-loud core: print file:line + message to stderr and abort(). Not a silent
 * return (Rule 4). Used by the macros below; takes a printf-style msg. */
#define RAC_FAIL(...)                                                           \
    do {                                                                       \
        fprintf(stderr, "RAC_CHECK FAILED at %s:%d: ", __FILE__, __LINE__);    \
        fprintf(stderr, __VA_ARGS__);                                          \
        fprintf(stderr, "\n");                                                 \
        abort();                                                               \
    } while (0)

/* Boolean invariant. cond must hold; otherwise abort with the source text. */
#define RAC_CHECK(cond)                                                        \
    do {                                                                       \
        rac_test_checks++;                                                     \
        if (!(cond)) RAC_FAIL("expected (%s) to be true", #cond);              \
    } while (0)

/* Same, with a caller-supplied message (printf-style) for context. */
#define RAC_CHECK_MSG(cond, ...)                                               \
    do {                                                                       \
        rac_test_checks++;                                                     \
        if (!(cond)) RAC_FAIL(__VA_ARGS__);                                    \
    } while (0)

/* Assert two acb balls agree within tol, aborting at file:line on failure. */
#define RAC_CHECK_ACB_CLOSE(a, b, tol)                                         \
    do {                                                                       \
        rac_test_checks++;                                                     \
        if (!rac_acb_close((a), (b), (tol)))                                   \
            RAC_FAIL("acb balls not within tol");                             \
    } while (0)

/* Assert a double-path scalar `x` agrees with an arb ball `ref` within tol (the
 * prec=53 double-vs-arb cross-check). Aborts on failure. */
#define RAC_CHECK_DOUBLE_CLOSE(x, ref, tol)                                    \
    do {                                                                       \
        rac_test_checks++;                                                     \
        if (!rac_double_close((x), (ref), (tol)))                              \
            RAC_FAIL("double %.17g not within tol of arb ref", (double) (x));  \
    } while (0)

/* Assert a double set `d[0..n)` matches an arb set `a[0..n)` SORTED within tol. */
#define RAC_CHECK_EIGSET_CLOSE(d, a, n, tol)                                   \
    do {                                                                       \
        rac_test_checks++;                                                     \
        slong _ek = -1;                                                        \
        if (!rac_eigset_close((d), (a), (n), (tol), &_ek))                     \
            RAC_FAIL("eigenvalue/singular-value set differs at sorted index %ld",\
                     (long) _ek);                                              \
    } while (0)

/* Assert the certified-containment + tight-radius predicate (the dedup of the
 * three inline assert_certified copies). Counts as one check, aborts on failure. */
#define RAC_CHECK_CERTIFIED(ball, dval)                                        \
    do {                                                                       \
        rac_test_checks++;                                                     \
        rac_assert_certified((ball), (dval));                                  \
    } while (0)

/* Print the check count; call at end of main() (greppable, machine-readable). */
static inline void rac_test_report(const char *name)
{
    printf("CHECKS %s n=%ld\n", name, rac_test_checks);
}

/* Return 1 iff the ball |a-b| is certainly <= tol (see header docstring). */
static inline int rac_acb_close(const acb_t a, const acb_t b, const arb_t tol)
{
    const slong prec = 64; /* tol comparison only; inputs carry their own radii */
    acb_t diff;
    arb_t mag;
    int ok;

    acb_init(diff);
    arb_init(mag);

    acb_sub(diff, a, b, prec);   /* exact-radius difference of the two balls */
    acb_abs(mag, diff, prec);    /* arb ball enclosing every |a-b|           */
    ok = arb_le(mag, tol);       /* nonzero iff that whole ball is <= tol      */

    arb_clear(mag);
    acb_clear(diff);
    return ok;
}

/* Return 1 iff the double `x` is within tol of the arb ball `ref`: x enters as a
 * zero-radius arb, |x - ref| keeps ref's radius, and we require it <= tol. */
static inline int rac_double_close(double x, const arb_t ref, const arb_t tol)
{
    const slong prec = 64; /* tol comparison only; ref carries its own radius */
    arb_t xb, diff;
    int ok;

    arb_init(xb);
    arb_init(diff);
    arb_set_d(xb, x);          /* zero-radius arb (x is exact as given) */
    arb_sub(diff, xb, ref, prec);
    arb_abs(diff, diff);       /* ball enclosing |x - ref|             */
    ok = arb_le(diff, tol);

    arb_clear(diff);
    arb_clear(xb);
    return ok;
}

/* qsort comparator for ascending doubles (sorts the double set in a private copy). */
static inline int rac_dbl_cmp(const void *p, const void *q)
{
    double a = *(const double *) p, b = *(const double *) q;
    return (a > b) - (a < b);
}

/* Return 1 iff the double set `d[0..n)` matches the arb set `a[0..n)` within tol,
 * compared SORTED ASCENDING (the correct comparison for eigenvalues / singular
 * values, whose ordering is solver-dependent). NEITHER input is mutated: `d` is
 * copied and the copy sorted; `a` is read via a sorted index permutation (by
 * midpoint) so its balls are untouched. On the first out-of-tol pair returns 0
 * and writes the sorted index to *fk. */
static inline int rac_eigset_close(const double *d, arb_srcptr a, slong n,
                                   const arb_t tol, slong *fk)
{
    const slong prec = 64;
    double *ds = (double *) malloc((size_t) n * sizeof(double));
    if (ds == NULL) { fprintf(stderr, "rac_eigset_close: OOM\n"); abort(); }
    for (slong k = 0; k < n; k++) ds[k] = d[k];
    qsort(ds, (size_t) n, sizeof(double), rac_dbl_cmp);

    /* index permutation sorting `a` ascending by midpoint (insertion sort; n is
     * small here). The arb balls themselves are not modified. */
    slong *perm = (slong *) malloc((size_t) n * sizeof(slong));
    if (perm == NULL) { fprintf(stderr, "rac_eigset_close: OOM\n"); abort(); }
    for (slong k = 0; k < n; k++) perm[k] = k;
    for (slong i = 1; i < n; i++) {
        slong p = perm[i];
        slong j = i - 1;
        while (j >= 0 &&
               arf_cmp(arb_midref(a + perm[j]), arb_midref(a + p)) > 0) {
            perm[j + 1] = perm[j];
            j--;
        }
        perm[j + 1] = p;
    }

    int ok = 1;
    arb_t xb, diff;
    arb_init(xb);
    arb_init(diff);
    for (slong k = 0; k < n; k++) {
        arb_set_d(xb, ds[k]);
        arb_sub(diff, xb, a + perm[k], prec);
        arb_abs(diff, diff);
        if (!arb_le(diff, tol)) {
            if (fk) *fk = k;
            ok = 0;
            break;
        }
    }
    arb_clear(diff);
    arb_clear(xb);
    free(perm);
    free(ds);
    return ok;
}

/* CERTIFIED containment + tight radius (the dedup of the three inline
 * assert_certified copies). Aborts (fail-loud, Rule 4) if (i) the prec=53 double
 * `dval` escapes the ball widened by RAC_ARB_SLACK, or (ii) the original ball
 * radius is not below RAC_ARB_RADMAX (a junk-wide ball is a lost-precision
 * failure, not a pass). Returns void; use RAC_CHECK_CERTIFIED for the counted
 * macro form. */
static inline void rac_assert_certified(const arb_t ball, double dval)
{
    arb_t wide, slack;
    arf_t y;
    arb_init(wide); arb_init(slack); arf_init(y);
    arb_set(wide, ball);
    arb_set_d(slack, RAC_ARB_SLACK);
    arb_add_error(wide, slack);
    arf_set_d(y, dval);
    if (!arb_contains_arf(wide, y))
        RAC_FAIL("arb certification: double %.17g escapes widened ball", dval);
    double rad = mag_get_d(arb_radref(ball));
    if (!(rad < RAC_ARB_RADMAX))
        RAC_FAIL("arb certification: ball radius %.3e not < RAC_ARB_RADMAX %.3e "
                 "(not a tight enclosure)", rad, (double) RAC_ARB_RADMAX);
    arb_clear(wide); arb_clear(slack); arf_clear(y);
}

#endif /* RAC_TEST_H */
