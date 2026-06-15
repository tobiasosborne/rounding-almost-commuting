# Building

The C core builds with **CMake** (canonical); the hand-written `Makefile` is a
thin forwarder. The Julia package `ccall`s the resulting `build/librac.so`.

## Dependencies

- C11 compiler (gcc or clang), CMake >= 3.24.
- **FLINT >= 3.0** (`libflint-dev`) — brings `arb`/`acb` (the certified path).
- **LAPACK / BLAS / LAPACKE** (`liblapacke-dev`, `liblapack-dev`, `libblas-dev`)
  — the double-path eigensolver (`LAPACKE_zheev`) and its deps.
- Julia >= 1.10 for the bindings.

Verified on this box: gcc 13.3, clang 18, CMake 3.28, FLINT 3.0.1, Julia 1.12.5.

## C core

```bash
cmake -S . -B build && cmake --build build   # or: make
ctest --test-dir build -L fast               # sub-second laptop gate (or: make test-fast)
ctest --test-dir build                        # full suite, parallel (or: make test)
ctest --test-dir build -R test_smoke          # one test
```

A single-compile OBJECT library yields `librac.so` + `librac.a` from ONE compile
of each `src/*.c`. Every test carries a CTest `TIMEOUT` (fail-loud, no hangs);
the `fast`/`slow` labels split a sub-second iteration gate from the arb-heavy
certification drivers. Strict per-target flags: `-Wall -Wextra -Wpedantic
-Wshadow -Wstrict-prototypes` on `-O2 -g -std=c11`. NO `-Werror`. The build
strips `-DNDEBUG` from every config so `assert()` invariants stay live (Rule 4).

This increment builds the library + tests only; `install()` / `find_package(RAC)`
/ pkg-config are deferred to a later increment (the sibling staged them the same
way).

## Julia package

```bash
julia --project=julia/RoundingAlmostCommuting.jl -e 'using Pkg; Pkg.test()'
```

The package discovers `build/librac.so` relative to the repo root (override with
`RoundingAlmostCommuting.set_librac_path!(p)`). If `librac.so` is missing,
`using` errors with the build command.

## Gotchas (carried from the sibling)

1. **The LAPACKE link.** `pkg-config --libs lapacke` yields only `-llapacke`; it
   does not pull in `-llapack`/`-lblas`, and `find_package(LAPACK)` gives Fortran
   LAPACK but not the C-interface LAPACKE. The link needs all of
   `flint + lapacke + lapack + blas + m` (`RAC_DEP_LIBS` in `CMakeLists.txt`).
2. **The missing `-lflint`.** Debian/Ubuntu's `flint.pc` lists `Libs: -lgmp
   -lmpfr` and OMITS `-lflint`. CMake resolves the actual `libflint.so` by hand
   (`find_library(FLINT_LIBRARY ...)`) and links it explicitly.
3. **libgmp ABI under Julia.** `__init__` pre-loads the system
   `/lib/x86_64-linux-gnu/libgmp.so.10` with `RTLD_GLOBAL` and opens `librac.so`
   with `RTLD_DEEPBIND` to avoid the Julia-bundled-libgmp ABI mismatch (libflint
   resolving `__gmpn_*` against the wrong libgmp). Load-bearing on this machine;
   keep it.
4. **Make generator, not Ninja** (Ninja clock-skew "manifest dirty" on this box).
