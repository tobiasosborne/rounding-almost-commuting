# Installation

After this page you will have a built `librac.so`, the Julia package pointed at
it, and the test suite green. The canonical reference is
[`BUILDING.md`](https://github.com/tobiasosborne/rounding-almost-commuting/blob/main/BUILDING.md)
at the repository root.

## Step 1 — C-core dependencies

The C/arb core requires a C11 compiler (gcc or clang), CMake >= 3.24, FLINT >=
3.0 (which brings `arb`/`acb`, the certified path), and LAPACK/LAPACKE (the
double-path eigensolver `LAPACKE_zheev` and its deps). Tested on Debian/Ubuntu
Linux with Julia 1.10+.

```sh
sudo apt install build-essential cmake libflint-dev liblapacke-dev liblapack-dev libblas-dev
```

On other distributions, install the equivalent packages that provide `cmake`,
`libflint` (FLINT >= 3.0 / arb), and a LAPACK implementation with its LAPACKE C
interface.

Verified on this box: gcc 13.3, clang 18, CMake 3.28, FLINT 3.0.1, Julia 1.12.5.

## Step 2 — Build the C/arb core

From the root of the repository:

```sh
cmake -S . -B build && cmake --build build      # or: make
```

This produces `build/librac.so` (and `build/librac.a`) from a single compile of
each `src/*.c`. The build strips `-DNDEBUG` from every config so the `assert()`
invariants stay live (Rule 4: fail fast, fail loud).

Run the fast test gate (sub-second on a laptop) and then the full parallel suite:

```sh
ctest --test-dir build -L fast                  # or: make test-fast
ctest --test-dir build                          # full suite (or: make test)
```

## Step 3 — Point the package at the library

Library discovery uses `Preferences` — there is no `deps/build.jl` and no
`Pkg.build()` step. The default looks for `build/librac.so` relative to the
repository root, which is where Step 2 put it. If you work from that directory,
no extra configuration is needed.

If you built to a different location, tell the package where to find it (writes
`LocalPreferences.toml`; restart Julia to apply):

```julia
using RoundingAlmostCommuting
RoundingAlmostCommuting.set_librac_path!("/abs/path/to/librac.so")
```

Verify the path the package will load and that the native bridge works:

```julia
using RoundingAlmostCommuting
librac_path()     # the absolute path being dlopen'd
rac_version()     # e.g. "rac 0.1.0" — proves Julia -> librac.so -> FLINT/LAPACK
```

If `librac.so` is missing, `using RoundingAlmostCommuting` errors with the build
command — the load is fail-loud by design.

## Step 4 — Run the Julia test suite

```sh
julia --project=julia/RoundingAlmostCommuting.jl -e 'using Pkg; Pkg.test()'
```

The suite asserts the native bridge (`rac_version` returns a real, CMake-injected
version string), the libpath discovery, the value-type invariants, and the full
math surface: the `thm:pinch`/snapping exact-equality oracles, the local Pauli
bijection, the worked-triangle end-to-end oracle, the headline rounding, the
arb-path bound certification, and the Section-6 application verbs.

## Three linkage gotchas (carried from the sibling)

1. **The LAPACKE link.** `pkg-config --libs lapacke` yields only `-llapacke`; the
   link needs all of `flint + lapacke + lapack + blas + m`. `CMakeLists.txt`
   handles this.
2. **The missing `-lflint`.** Debian/Ubuntu's `flint.pc` omits `-lflint`; CMake
   resolves `libflint.so` by hand and links it explicitly.
3. **libgmp ABI under Julia.** `__init__` pre-loads the system
   `/lib/x86_64-linux-gnu/libgmp.so.10` with `RTLD_GLOBAL` and opens `librac.so`
   with `RTLD_DEEPBIND` to avoid the Julia-bundled-libgmp ABI mismatch. Kept
   verbatim from the sibling; load-bearing on this machine.

Next: the [Quick start](quickstart.md).
