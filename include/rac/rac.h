/* rac.h — public surface of librac, the C core for the rounding algorithm of
 * arXiv:2605.26096 ("Rounding Almost Commuting Hamiltonians", Faisal, Natarajan,
 * Poremba). This is the FIRST increment: it carries only the version entry point
 * and the storage-layout contract that every later routine obeys. No algorithm
 * lives here yet (the tracer-bullet skeleton proves the toolchain — C + FLINT +
 * LAPACK + Julia ccall — before the math, mirroring the sibling
 * ../almost-idempotent-channels' test_smoke increment).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack"). Every nontrivial routine
 * will exist in both:
 *   - double path:  C99 `double _Complex`, LAPACK / closed-form 2x2 — the fast
 *                   prec=53 anchor. Suffix `_d`.
 *   - arb path:     FLINT acb/arb (`acb_mat_t`) — certified error balls. Suffix
 *                   `_arb` (or an explicit `prec` argument).
 * The primary cross-check is double vs arb@prec=53.
 *
 * STORAGE CONVENTION (load-bearing — pinned here, obeyed everywhere).
 * Complex matrices crossing the C ABI are ROW-MAJOR flat `double _Complex`
 * arrays: an r x c matrix A is a length-(r*c) buffer with
 *     A[i*c + j] = entry (i, j).
 * This matches C-natural row-major layout and FLINT acb_mat's (i,j) indexing, so
 * the array <-> acb_mat conversions are a straight transcription with no
 * transpose. A single 2x2 qubit operator is thus 4 contiguous entries
 *     [ A00, A01, A10, A11 ].
 * The Julia bindings marshal ComplexF64 matrices into exactly this layout
 * (julia/RoundingAlmostCommuting.jl), so any layout change here is an ABI break.
 *
 * FAIL-LOUD (CLAUDE.md Rule 4). Routines assert their preconditions (Hermiticity,
 * unit norm ||h||<=1, 0<eps<=1, the gapped precondition Delta(A)>0 before a
 * pinch) and abort with a clear message rather than returning corrupted output.
 * The library is compiled WITHOUT -DNDEBUG so these asserts stay live.
 */
#ifndef RAC_H
#define RAC_H

#ifdef __cplusplus
extern "C" {
#endif

/* Library version string, "rac <major>.<minor>.<patch>". Single-sourced from
 * CMake (project(RAC VERSION ...) -> -DRAC_VERSION_STRING); a non-CMake build
 * gets a loud "rac 0.0.0-dev" fallback. Never NULL, never empty. */
const char *rac_version(void);

#ifdef __cplusplus
}
#endif

#endif /* RAC_H */
