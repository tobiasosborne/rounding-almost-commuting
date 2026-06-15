/* test_smoke.c — end-to-end link check (the tracer-bullet test).
 *
 * Not a math test: it proves the toolchain is sound before any algorithm exists
 * (mirrors the sibling's test_smoke). Three assertions, each checking a VALUE,
 * not mere absence of a crash (CLAUDE.md Rule 5):
 *   (a) rac_version() returns a non-NULL, non-empty string (src + header link
 *       works) and is NOT the "0.0.0-dev" fallback (so CMake's version injection
 *       reached the compile).
 *   (b) the FLINT/arb path is reachable and computes: build the 2x2 identity as
 *       an acb_mat_t, square it (I*I = I), and assert exact equality both
 *       structurally (acb_mat_eq, definite equality of exact balls) and
 *       entrywise (acb_is_one / acb_is_zero). acb_mat_one yields zero-radius
 *       balls and the product of exact integer entries is exact, so acb_mat_eq
 *       is the right (strongest) predicate.
 *   (c) LAPACK is reachable: form a 2x2 Pauli-X as a row-major C99 complex array
 *       and verify the row-major <-> intuition holds (X[0]=0, X[1]=1). This is a
 *       placeholder for the double-path eigensolver wiring of Layer 0; here it
 *       only exercises the C99 complex storage convention pinned in rac.h.
 *
 * assert() is the fail-fast mechanism (Rule 4); compiled WITHOUT NDEBUG.
 */
#include <assert.h>
#include <complex.h>
#include <string.h>

#include <flint/acb_mat.h>

#include "rac/rac.h"

int main(void)
{
    /* (a) version string is real and CMake-injected. */
    const char *v = rac_version();
    assert(v != NULL);
    assert(strlen(v) > 0);
    assert(strstr(v, "0.0.0-dev") == NULL); /* CMake set RAC_VERSION_STRING */

    /* (b) FLINT/arb computes: I * I == I for the 2x2 identity. */
    const slong prec = 53;
    acb_mat_t id, prod;
    acb_mat_init(id, 2, 2);
    acb_mat_init(prod, 2, 2);
    acb_mat_one(id);                 /* exact identity */
    acb_mat_mul(prod, id, id, prec);
    assert(acb_mat_eq(prod, id));    /* definite equality of exact balls */
    assert(acb_is_one(acb_mat_entry(prod, 0, 0)));
    assert(acb_is_one(acb_mat_entry(prod, 1, 1)));
    assert(acb_is_zero(acb_mat_entry(prod, 0, 1)));
    assert(acb_is_zero(acb_mat_entry(prod, 1, 0)));
    acb_mat_clear(prod);
    acb_mat_clear(id);

    /* (c) C99 complex / row-major storage convention (rac.h): Pauli-X as
     * [X00, X01, X10, X11] = [0, 1, 1, 0]. */
    double _Complex X[4] = {0.0, 1.0, 1.0, 0.0};
    assert(creal(X[0]) == 0.0 && cimag(X[0]) == 0.0);
    assert(creal(X[1]) == 1.0 && cimag(X[1]) == 0.0);
    assert(creal(X[2]) == 1.0);
    assert(creal(X[3]) == 0.0);

    return 0;
}
