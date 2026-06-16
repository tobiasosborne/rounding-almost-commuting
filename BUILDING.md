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

## Install

```bash
cmake -S . -B build -DCMAKE_INSTALL_PREFIX=<prefix>
cmake --build build
cmake --install build
```

or, via the wrapper:

```bash
make install PREFIX=<prefix>
```

**`CMAKE_INSTALL_PREFIX` must be set at CONFIGURE time**, not only at install
time: the generated `rac.pc` and `RACConfig.cmake` bake the prefix at configure,
so a late `--install --prefix` can leave the `.pc`/config pointing at the wrong
location. Set it on the `cmake -S . -B build` line as above. The install lays
down: `lib/librac.so*` + `lib/librac.a`, `include/rac/*.h` (internal
`*_internal.h` headers excluded) plus the generated `include/rac/rac_export.h`,
`lib/cmake/RAC/` (CMake package config + exported targets), and
`lib/pkgconfig/rac.pc`.

## Consuming the installed library

### (a) CMake — `find_package(RAC CONFIG)`

```cmake
find_package(RAC CONFIG REQUIRED)
add_executable(app main.c)
target_link_libraries(app PRIVATE RAC::rac)          # or RAC::rac_static
```

```c
#include <rac/rac.h>
```

`RAC::rac` carries the include dirs and the full dependency link line
(flint + lapacke + lapack + blas + m) as usage requirements, including the
absolute path to `libflint.so` — so the consumer needs no manual `-lflint`.
Point CMake at your install prefix with `-DCMAKE_PREFIX_PATH=<prefix>` if it is
not a system default.

### (b) pkg-config

```bash
cc app.c $(pkg-config --cflags --libs rac) -o app          # shared link
cc app.c $(pkg-config --cflags --libs --static rac) -o app # static link
```

For a **static** link you must pass `--static`: that pulls in `Libs.private`,
which spells out `-lflint -llapacke -llapack -lblas -lm` explicitly. `rac.pc`
carries `-lflint` itself because Debian's `flint.pc` omits it (see Gotchas) — so
a plain `Requires: flint` would not put `libflint` on a static link line.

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
