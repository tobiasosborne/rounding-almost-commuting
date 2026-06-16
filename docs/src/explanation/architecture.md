# Architecture: C + FLINT + Julia

After this page you will understand the three-layer software stack, why it is C +
FLINT + Julia rather than pure Julia, and what you depend on when you load the
package. To install and run it see [Installation](../getting_started/install.md);
for the bracket mathematics see [Certified arithmetic](certified_arithmetic.md).

## The three layers

The package mirrors its sibling `almost-idempotent-channels`: three layers, each
cross-validated against the next (`CLAUDE.md`, "Implementation stack").

```
                 ┌──────────────────────────────────────────────────────┐
                 │  RoundingAlmostCommuting.jl                           │
                 │    ccall surface, value-types (RacTerm, RacHamiltonian,│
                 │    RacRounded, CertifiedBracket), high-level API,     │
                 │    runtests.jl cross-checks                           │
                 └───────────────────────┬──────────────────────────────┘
                                         │  ccall
                                         ▼
                 ┌──────────────────────────────────────────────────────┐
                 │  C cores  (src/*.c, include/rac/*.h)                  │
                 │    the algorithms; two number paths:                 │
                 │      double path  (LAPACK / closed-form 2x2 zheev)    │
                 │      arb path     (FLINT acb/arb certified balls)     │
                 └──────────────────────────────────────────────────────┘
```

Every nontrivial routine exists (eventually) in **both** number paths; the arb
path at `prec=53` must agree with the double path — the primary cross-check. The
arb path *certifies* the paper's bounds; the double path keeps the suite fast.

## Why not pure Julia

- **FLINT/arb is the certificate.** The project's mandate is to certify the
  paper's bounds, not just observe them in `double`. FLINT's `acb`/`arb` ball
  arithmetic gives rigorous outward-rounded enclosures (Law 2: reuse, do not
  reimplement). A pure-Julia interval library was not chosen because FLINT is the
  user-picked certified-precision engine and is shared with the sibling.
- **LAPACK is the fast path.** `LAPACKE_zheev` (and a closed-form ``2\times 2``
  Hermitian eigendecomposition validated against it) is the speed anchor.
- **Julia is the surface.** The high-level API, the value-types, and the
  cross-check test suite live in Julia; the heavy numerics stay in C.

## The build (single-compile OBJECT library)

`CMakeLists.txt` compiles each `src/*.c` exactly once into an OBJECT library, then
assembles both `librac.so` and `librac.a` from the same objects. The dependency
link line is the full `flint + lapacke + lapack + blas + m` (`RAC_DEP_LIBS`),
because of two Debian linkage gotchas:

1. `pkg-config --libs lapacke` yields only `-llapacke` — it does not pull in
   `-llapack`/`-lblas`, and `find_package(LAPACK)` gives Fortran LAPACK but not
   the C-interface LAPACKE.
2. Debian/Ubuntu's `flint.pc` lists `-lgmp -lmpfr` and **omits** `-lflint`; CMake
   resolves `libflint.so` by hand (`find_library`) and links it explicitly.

The build strips `-DNDEBUG` from every config so the `assert()` invariants stay
live (Rule 4: fail fast, fail loud).

## What you depend on when you load it

`using RoundingAlmostCommuting` runs `__init__`, which:

1. pre-loads the **system** `/lib/x86_64-linux-gnu/libgmp.so.10` with
   `RTLD_GLOBAL` before `librac`/`libflint` are mapped, to work around the
   Julia-bundled-libgmp ABI mismatch (libflint otherwise resolves `__gmpn_*`
   against the wrong libgmp);
2. `dlopen`s `build/librac.so` with `RTLD_DEEPBIND`;
3. `dlsym`s each C entry point into the symbol table.

Both the libgmp preload and `RTLD_DEEPBIND` are load-bearing on this machine and
are carried verbatim from the sibling (`BUILDING.md`, Gotchas).

## The storage-layout contract

A 2-local term crossing the C ABI is a **row-major** flat `double _Complex h[16]`
(`rac_round.h:97`): the ``4\times 4`` matrix ``A`` is stored with `A[i*4 + j]` =
entry ``(i, j)``, so a single ``2\times 2`` qubit operator is the 4 contiguous
entries `[A00, A01, A10, A11]` (`rac.h:23-24`); the basis is ``|i_s i_r\rangle``
with qubit ``s`` the high bit. On the Julia side a `RacTerm` holds the logical
``4\times 4`` `ComplexF64` matrix (column-major); the ccall layer transposes into
the C row-major buffer.

## See also

- [Certified arithmetic](certified_arithmetic.md) — the bracket math and the
  cross-check ladder.
- [Installation](../getting_started/install.md) — build the stack.
- [Design decisions and known limits](design_limits.md) — what is out of scope.
