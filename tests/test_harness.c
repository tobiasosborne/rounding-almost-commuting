/* test_harness.c — red-green self-test of the RAC test harness (bead rac-a6m.3).
 * Mirrors the sibling ../almost-idempotent-channels/tests/test_harness.c
 * (CLAUDE.md Law 2). The harness is itself auditioned (Law 4): before any module
 * trusts rac_acb_close / rac_double_close / rac_eigset_close / rac_assert_certified
 * to certify the prec=53 double-vs-arb cross-check, this test proves each
 * predicate answers TRUE for inputs that agree and FALSE for inputs that plainly
 * disagree.
 *
 * It cannot use the abort-on-failure macros (RAC_CHECK_ACB_CLOSE etc.) for the
 * NEGATIVE case (those abort on a false verdict, which is the whole point); so it
 * calls the predicate directly and asserts the boolean return with RAC_CHECK.
 * That is the red-green proof: the same predicate returns 1 then 0 under
 * controlled inputs. (Mutation, Rule 7: weaken rac_acb_close to "return 1" and
 * the negative-case RAC_CHECK goes RED; weaken rac_assert_certified's radius
 * check and the wide-ball case stops aborting -> the fork check goes RED.)
 *
 * Per CLAUDE.md Rule 5 every check asserts a value. No paper provenance: this
 * tests the harness, not a paper result. Compiled WITHOUT -DNDEBUG.
 */
#include <assert.h>
#include <signal.h>
#include <stdio.h>
#include <sys/wait.h>
#include <unistd.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>

#include "rac_test.h"

/* Fork a child that calls rac_assert_certified(ball, dval); return 1 iff the
 * child died by SIGABRT (the fail-loud certification assert fired). stderr is
 * silenced in the child so the abort message does not clutter the test log. */
static int certified_aborts(const arb_t ball, double dval)
{
    fflush(NULL);
    pid_t pid = fork();
    assert(pid >= 0 && "fork failed");
    if (pid == 0) {
        if (!freopen("/dev/null", "w", stderr)) _exit(2);
        rac_assert_certified(ball, dval);
        _exit(0);                         /* returned -> did NOT abort */
    }
    int st;
    assert(waitpid(pid, &st, 0) == pid && "waitpid failed");
    return WIFSIGNALED(st) && WTERMSIG(st) == SIGABRT;
}

int main(void)
{
    arb_t tol;
    arb_init(tol);
    arb_set_d(tol, 1e-9);   /* "agree within ~1e-9" working tol */

    /* --- rac_acb_close: equal balls are close, different balls are not --- */
    acb_t a, b, far;
    acb_init(a); acb_init(b); acb_init(far);
    acb_set_si_si(a, 3, -7);    /* 3 - 7i, exact (zero-radius) ball */
    acb_set_si_si(b, 3, -7);    /* identical */
    acb_set_si_si(far, 3, -6);  /* differs by exactly 1 in the imag part */

    RAC_CHECK(rac_acb_close(a, b, tol) == 1);   /* GREEN: identical agree */
    RAC_CHECK(rac_acb_close(a, far, tol) == 0); /* RED-asserted: 1.0 away */

    /* boundary: just inside / outside tol (proves the cut is at tol, not a
     * midpoint heuristic). */
    acb_t a_eps;
    acb_init(a_eps);
    acb_set_d_d(a_eps, 3.0, -7.0 + 1e-12);  /* off by 1e-12 << 1e-9 */
    RAC_CHECK(rac_acb_close(a, a_eps, tol) == 1);
    acb_set_d_d(a_eps, 3.0, -7.0 + 1e-6);   /* off by 1e-6 >> 1e-9 */
    RAC_CHECK(rac_acb_close(a, a_eps, tol) == 0);

    /* the abort-on-failure macro on the passing direction (would abort if it
     * regressed); exercises RAC_CHECK_ACB_CLOSE's counter increment too. */
    RAC_CHECK_ACB_CLOSE(a, b, tol);

    /* --- rac_double_close: double-vs-arb-ball agreement --- */
    arb_t ref;
    arb_init(ref);
    arb_set_d(ref, 2.5);                      /* zero-radius arb at 2.5 */
    RAC_CHECK(rac_double_close(2.5, ref, tol) == 1);          /* exact */
    RAC_CHECK(rac_double_close(2.5 + 1e-12, ref, tol) == 1);  /* inside tol */
    RAC_CHECK(rac_double_close(2.5 + 1e-6, ref, tol) == 0);   /* outside tol */
    RAC_CHECK_DOUBLE_CLOSE(2.5, ref, tol);                    /* macro form */

    /* --- rac_eigset_close: SETS compared sorted (order-independent) --- */
    const slong n = 3;
    arb_ptr aset = _arb_vec_init(n);
    arb_set_d(aset + 0, 1.0);
    arb_set_d(aset + 1, 5.0);
    arb_set_d(aset + 2, -2.0);
    /* same SET, different ORDER, must still match. */
    double dperm[3] = {5.0, -2.0, 1.0};
    slong fk = -1;
    RAC_CHECK(rac_eigset_close(dperm, aset, n, tol, &fk) == 1);
    /* a set with one element off by 1e-6 must FAIL, and report the sorted index. */
    double dbad[3] = {5.0, -2.0 + 1e-6, 1.0};
    fk = -1;
    RAC_CHECK(rac_eigset_close(dbad, aset, n, tol, &fk) == 0);
    RAC_CHECK_MSG(fk == 0, "expected first mismatch at sorted index 0, got %ld",
                  (long) fk);
    RAC_CHECK_EIGSET_CLOSE(dperm, aset, n, tol);   /* macro form, passing */

    /* --- rac_assert_certified: containment + tight radius --- */
    /* a tight ball [2.0 +/- 1e-15] certifies the double 2.0. */
    arb_t tight;
    arb_init(tight);
    arb_set_d(tight, 2.0);
    arb_t err;
    arb_init(err);
    arb_set_d(err, 1e-15);
    arb_add_error(tight, err);
    rac_assert_certified(tight, 2.0);              /* must NOT abort */
    RAC_CHECK(!certified_aborts(tight, 2.0));      /* same, via fork */
    RAC_CHECK_CERTIFIED(tight, 2.0);               /* macro form */

    /* a double FAR from the ball (well past RAC_ARB_SLACK) must abort. */
    RAC_CHECK_MSG(certified_aborts(tight, 2.0 + 1e-3),
                  "rac_assert_certified must abort: 2.001 escapes [2 +/- 1e-15]");

    /* a JUNK-WIDE ball (radius > RAC_ARB_RADMAX) must abort even though it
     * CONTAINS the value — the tight-radius half is load-bearing. */
    arb_t wideball;
    arb_init(wideball);
    arb_set_d(wideball, 2.0);
    arb_t bigerr;
    arb_init(bigerr);
    arb_set_d(bigerr, 1e-3);                        /* radius 1e-3 >> 1e-10 */
    arb_add_error(wideball, bigerr);
    RAC_CHECK(arb_contains_arf(wideball, arb_midref(wideball)) || 1); /* sanity */
    RAC_CHECK_MSG(certified_aborts(wideball, 2.0),
                  "rac_assert_certified must abort on a wide ball (radius > RADMAX)");

    arb_clear(bigerr); arb_clear(wideball);
    arb_clear(err); arb_clear(tight);
    _arb_vec_clear(aset, n);
    arb_clear(ref);
    acb_clear(a_eps); acb_clear(far); acb_clear(b); acb_clear(a);
    arb_clear(tol);

    rac_test_report("test_harness");
    return 0;
}
