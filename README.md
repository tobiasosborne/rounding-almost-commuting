# RoundingAlmostCommuting.jl

[![License](https://img.shields.io/badge/License-AGPL_3.0-7aa2f7.svg?style=flat-square)](LICENSE)
[![Julia](https://img.shields.io/badge/Julia-1.10%2B-9558B2.svg?style=flat-square)](https://julialang.org/)
[![arXiv](https://img.shields.io/badge/arXiv-2605.26096-b31b1b.svg?style=flat-square)](https://arxiv.org/abs/2605.26096)

**A faithful, tested realization of the deterministic, locality-preserving,
linear-time algorithm that rounds almost-commuting 2-local qubit Hamiltonians to
exactly commuting ones — with numerical certification of every error bound the
paper proves.**

Feed in a 2-local qubit Hamiltonian whose terms only *almost* commute and this
package returns a nearby Hamiltonian whose terms commute *exactly*, plus a
*certified* bound — a proof of an inequality, not a floating-point guess — on how
far each term moved. It is a Julia surface over the `librac` C/arb cores,
implementing
[Islam Faisal, Anand Natarajan, Alexander Poremba, *Rounding Almost Commuting
Hamiltonians*, arXiv:2605.26096](https://arxiv.org/abs/2605.26096) (2026) — the
headline rounding theorem, every supporting lemma, and the Section-6 applications.

## Why this exists

**The object.** A 2-local qubit Hamiltonian `H = Σ_I h_I`, where each term `h_I`
is a Hermitian operator with `‖h_I‖ ≤ 1` (operator norm) acting on at most two
qubits. The terms **`ε`-almost commute** when `‖[h_I, h_J]‖ ≤ ε` in **operator
norm** — *not* the cb-norm (contrast the sibling
`../almost-idempotent-channels`, which is all cb-norm). `ε` measures how far the
Hamiltonian is from being classical/diagonalizable in a single basis; at `ε = 0`
all terms commute and `H` is exactly a commuting local Hamiltonian (CLH).

**What the paper proves.** There is a **deterministic, locality-preserving,
linear-time** classical algorithm that takes such an `H` and outputs a nearby
*exactly* commuting 2-local qubit Hamiltonian `Ĥ = Σ_I ĥ_I` with

```
[ĥ_I, ĥ_J] = 0            (exact commutation),
‖ĥ_I − h_I‖ ≤ 216 ε^(1/6)  (per term),
‖Ĥ  − H ‖  ≤ 216 m ε^(1/6)  (total, m = number of terms)
```

(`thm:transforming-hamiltonian`, `main.tex:1601`). The headline rate is
**`ε^(1/6)`** with constant **216** — not `ε^(1/3)` (that is the simplified
technical-overview sketch; the real theorem needs a second snapping round for
terms that become 1-local). The consequence is that the `ε`-almost-commuting
2-local qubit local-Hamiltonian problem lies in **NP** when the relative promise
gap `γ ≫ ε^(1/6)` (`corollary:NP-Containment`, `main.tex:1896`), plus
applications to Gibbs sampling and Hamiltonian simulation.

**The gap-or-snap algorithm.** The whole edifice is built from elementary `2×2`
Hermitian linear algebra. A 2-local term is a `4×4` Hermitian; on each qubit
factor the algorithm extracts a `2×2` reduction `R` and makes a single decision —
**gap or snap** (`main.tex:528`):

| Verb | What it does | The exact identity (the spec) | Paper |
|---|---|---|---|
| **Pinch** `P_A(B) = Π B Π + (I−Π) B (I−Π)` | project `B` into the eigenbasis of a *gapped* pivot `A` | `[P_A(B), A] = 0` and `‖B − P_A(B)‖ = ‖[B,A]‖ / Δ(A)` (EXACT equality) | `thm:pinch`, `main.tex:1221` |
| **Snap** `S(X) = λ_max(X)·I` | collapse a *near-degenerate* term to a multiple of `I` | `‖X − S(X)‖ = Δ(X)` (EXACT equality) | `lemma:snapping…`, `main.tex:1326` |
| **Transit** | qubit-only transitivity of commutation through a gapped pivot | almost-commutation propagates | `lem:transitivity`@1373, `lem:transitivity-almost`@1406 |
| **Propagate** | a local commutator bound from the Pauli decomposition | `‖[h_I, h_J]‖` controls each Pauli component | `thm:comm-propagates-down`, `main.tex:1534` |

`thm:pinch` and the snapping lemma are **exact equalities**, the cleanest oracles
in the paper: if the code disagrees with the equality, the code is wrong. Both
arms of the gap-or-snap decision are *individually bounded*, so the headline
`216 ε^(1/6)` survives whichever branch fires — even when the spectral gap `Δ`
sits right at the threshold `η`.

**What this package contributes.** Unlike the sibling — whose paper is full of
non-explicit existence proofs that must be *constructivized* — **this paper's main
theorem is already a constructive, finite, terminating algorithm**. So the
value-add here is **not** constructivization but:

1. A clean, **literate, cited** implementation of the algorithm and every
   supporting lemma — every routine anchored to a `paper/src/main.tex` line.
2. **Numerical certification of every error bound the paper proves.** Each
   lemma's inequality becomes a test asserted on random and adversarial inputs;
   each certified scalar comes back as a `CertifiedBracket` `lo ≤ x ≤ hi` built
   from FLINT/arb error balls rounded *outward* so the bound survives the
   conversion to `double`.
3. **End-to-end verification** that the rounded Hamiltonian commutes exactly and
   meets the `216 m ε^(1/6)` bound, checked against the paper's two worked
   triangle examples as ground truth.

## The headline pipeline

```julia
using RoundingAlmostCommuting, LinearAlgebra

# A 2-local qubit Hamiltonian: terms on edges (s,r) of a graph, each a 4×4 Hermitian.
H = RacHamiltonian(3, [
    RacTerm(0, 1, h12),     # term on qubits 0,1
    RacTerm(0, 2, h13),     # term on qubits 0,2
    RacTerm(1, 2, h23),     # term on qubits 1,2
])

R  = round_hamiltonian(H, eps)      # thm:transforming-hamiltonian — the headline
Ĥ  = rounded(R)                     # the exactly-commuting Ĥ = Σ ĥ_{s,r}
e  = max_term_error(R)              # max_I ‖ĥ_I − h_I‖   ≤ 216 eps^(1/6) = bound(R)
c  = max_pair_commutator(R)         # max_{I,J} ‖[ĥ_I, ĥ_J]‖ ≈ 0 (exact commutation)

# The RIGOROUS arb-path certificates (FLINT/arb error balls, outward-rounded):
err, bnd = certify_term_error(R, H, 1; eps=eps)  # err.hi ≤ bnd.hi ≈ 216 eps^(1/6)
comm     = certify_commutation(R)                 # ball with hi ≈ 0
```

The single-qubit verbs `pinch(A, B)`, `snap(B)`, and the Pauli decomposition
`pauli_decompose(h)` / `pauli_recompose(comps)` are exposed directly for the
exact-equality oracles. The Section-6 application verbs (`aclh_to_clh`, `in_np`,
`gibbs_reduction`, `comham_factorize`, `hamsim_decompose`, …) build on the
rounding output.

## Features

Each row is a result of the paper made executable, with the inequality it
certifies. The verbs escalate from the exact `2×2` oracles to the full rounding.

| Result (arXiv:2605.26096) | Verb / type | Certified by |
|---|---|---|
| **Pinch** exact distance (`thm:pinch`@1221) | `pinch(A, B)` → `Matrix` | `‖B − P_A(B)‖ = ‖[B,A]‖/Δ(A)` exactly; `[P_A(B), A] = 0` |
| **Snap** exact distance (`lemma:snapping…`@1326) | `snap(B)` → `Matrix` | `‖B − S(B)‖ = Δ(B)` exactly |
| **Local Pauli decomposition** (`algebra-fact…`@1437) | `pauli_decompose`/`pauli_recompose` | round-trip identity; `A^α = ½ Tr_r[(I⊗σ^α)h]` |
| **The headline rounding** (`thm:transforming-hamiltonian`@1601) | `round_hamiltonian(H, ε)` → `RacRounded` | `[ĥ_I, ĥ_J] = 0`; `‖ĥ_I − h_I‖ ≤ 216 ε^(1/6)` |
| **Per-term error certificate** (`eq:overall-rounding-term-error`@1619) | `certify_term_error(R, H, i; eps)` → bracket pair | arb ball: `err.hi ≤ bound.hi ≈ 216 ε^(1/6)` |
| **Exact-commutation certificate** (`eq:exact-commutation`@1615) | `certify_commutation(R)` → `CertifiedBracket` | arb ball with `hi ≈ 0` |
| **ACLH → CLH reduction** (`thm:aclh-to-clh-reduction`@1881) | `aclh_to_clh(H, ε, a, b)` → `RacAclh` | the NP-containment reduction |
| **NP containment** (`corollary:NP-Containment`@1896) | `in_np(H, ε, a, b, thr)` → `RacNpc` | `γ ≫ ε^(1/6)` decision (constant doubles to 432) |
| **Gibbs-sampling reduction** (`prop:continuity`@1925, Capel) | `gibbs_reduction(H, ε, β, δ)` → `RacGibbs` | Gibbs-state trace-norm continuity |
| **Commuting-Hamiltonian simulation** (`lem:com-ham-fast`@1959) | `comham_factorize(H, t)` → `RacComham` | exact commuting-block factorization |
| **Hamiltonian-simulation sketch** (`main.tex:1975`, Low–Wiebe) | `hamsim_decompose(H, ε)` → `RacHamsim` | interaction-picture gate complexity |

## Install and quick start

Dependencies for the C core: a C11 compiler, CMake ≥ 3.24, **FLINT ≥ 3.0**
(`libflint-dev`, which brings arb), `liblapacke-dev`/`liblapack-dev`/`libblas-dev`
(the `double`-path `LAPACKE_zheev`). Julia ≥ 1.10 for the bindings. Tested on
Debian/Ubuntu Linux. See [`BUILDING.md`](BUILDING.md) for install/consume
details.

```sh
# 1. Build the C/arb core (produces build/librac.so + build/librac.a).
sudo apt install build-essential cmake libflint-dev liblapacke-dev liblapack-dev libblas-dev
cmake -S . -B build && cmake --build build

# 2. Run the C cross-check gate (every test carries a CTest TIMEOUT — fail loud).
ctest --test-dir build -L fast    # sub-second laptop gate
ctest --test-dir build             # full suite, parallel

# 3. Point the Julia package at the library (writes LocalPreferences.toml; no Pkg.build).
julia --project=julia/RoundingAlmostCommuting.jl -e '
    using RoundingAlmostCommuting
    set_librac_path!(joinpath(pwd(), "build", "librac.so"))'   # then restart Julia

# 4. Run the Julia test suite.
julia --project=julia/RoundingAlmostCommuting.jl -e 'using Pkg; Pkg.test()'
```

Library discovery is via `Preferences` — there is no `deps/build.jl` and no
`Pkg.build()` step. The default looks for `build/librac.so` next to the package;
`set_librac_path!(p)` points it anywhere else. If `librac.so` is missing, `using`
errors with the build command. The build strips `-DNDEBUG` from every config so
`assert()` invariants (Hermiticity, `‖h‖ ≤ 1`, `0 < ε ≤ 1`, the gap precondition
for a pinch) stay live (a pinch by a numerically degenerate pivot is a loud
error, not a divide-by-near-zero).

## Rigour and the cross-check ladder

The paper's whole subject is rigorous `O(ε^(1/6))` bounds, so this package
certifies them numerically rather than trusting `double`. Every certified scalar
is a `CertifiedBracket` `lo ≤ x ≤ hi` built from FLINT/arb error balls rounded
outward (FLOOR/CEIL) so the bound is still rigorous after the `double`
conversion. The cross-check ladder, weakest to strongest:

1. **double vs arb at prec = 53** — every nontrivial routine exists in both
   number paths; the arb path at `prec=53` must agree with the `double` path
   (the primary cross-check). The `double` path is the speed anchor; the arb
   path is the certificate.
2. **The exact-equality oracles** — `thm:pinch` and the snapping lemma are
   *equalities*, so the code must reproduce them to a tight ball, not merely
   bound them. The abstract triangle fixture (`main.tex:483–535`,
   `tests/oracle_abstract_triangle.inc.h`) asserts both:
   `‖B − P_A(B)‖ = ‖[B,A]‖/Δ(A) = 5.0e-5` on the gapped pivot and
   `‖A − S(A)‖ = Δ(A) = 6.67e-3` on the near-degenerate one, re-checked through
   `librac` in `tests/test_abstract_triangle.c`.
3. **The two worked triangle examples** — the explicit `3`-qubit triangle of
   `main.tex:748–910` (inputs `h_ij` at `main.tex:826–830`, rounded
   `ĥ_ij = (P_i ⊗ P_j)(h_ij)` at `main.tex:905–909`) is reproduced by an
   independent Julia re-implementation (`tools/oracle_triangle.jl` →
   `tests/oracle_triangle.inc.h`): the generator asserts the rounded terms match
   `main.tex:905–909` to `< 1e-10` and commute pairwise to `< 1e-12` *before
   writing*, so a bad recomputation cannot poison the substrate. End-to-end
   ground truth.
4. **The ε = 0 oracle** — when `ε = 0` the algorithm must leave already-commuting
   terms essentially unchanged and output exactly commuting terms: the
   commutator-residual bracket contains `0` with both endpoints at machine `ε`.
   Zero rounding, zero residual, the unambiguous ground truth.
5. **Exact-commutation post-check** — `max_pair_commutator(R)` and the arb
   `certify_commutation(R)` independently confirm `[ĥ_I, ĥ_J] = 0` on the output
   (terms sharing no qubit commute trivially; terms sharing one qubit are lifted
   to `8×8`; same-pair terms stay `4×4`).
6. **The `216 ε^(1/6)` bound certification** — for random and adversarial
   almost-commuting inputs at the hypothesis boundary, `certify_term_error`
   returns `err.hi ≤ bound.hi ≈ 216 ε^(1/6)` (a verified arb enclosure), and the
   empirical constant does not exceed the paper's. The adversarial corpus
   (`tests/rac_adversarial.h`) is a curated catalogue of boundary instances — the
   gapped/degenerate straddle `Δ ⋛ η`, the near-singular pinch denominator
   `1/Δ(A)`, the saturated commutator `‖[A,B]‖ = ε`, the zero-straddling norm,
   the `η₁` 1-local snapping boundary — each with self-tests asserting knob →
   property at two knob values (MILD vs LETHAL) so the corpus cannot go
   toothless.

## Documentation

The full documentation is a [Diátaxis](https://diataxis.fr)-structured
Documenter.jl site whose `@example`/`jldoctest` blocks execute against the real
`RoundingAlmostCommuting` verbs (there is no hosted site by design). Build it
locally:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate(); include("docs/make.jl")'
# -> open docs/build/index.html
```

- **Learn** — [the pinch/snap pipeline](docs/src/tutorials/pipeline.md) ·
  [the triangle example](docs/src/tutorials/triangle.md) ·
  [the ε = 0 oracle](docs/src/tutorials/eps0_oracle.md)
- **Do** — [pinch a term](docs/src/howto/pinch.md) ·
  [snap a term](docs/src/howto/snap.md) ·
  [round a Hamiltonian](docs/src/howto/round.md) ·
  [certify the bound](docs/src/howto/certify_bound.md)
- **Understand** — [the mathematics](docs/src/explanation/math_story.md) ·
  [the two small parameters ε vs η](docs/src/explanation/two_parameters.md) ·
  [certified arithmetic & the cross-check ladder](docs/src/explanation/certified_arithmetic.md) ·
  [architecture](docs/src/explanation/architecture.md) ·
  [design decisions & known limits](docs/src/explanation/design_limits.md)
- **Look up** — [API reference](docs/src/reference/api.md) ·
  [notation glossary](docs/src/reference/notation.md) ·
  [bibliography](docs/src/reference/bibliography.md)

[`ALGORITHM.md`](ALGORITHM.md) is the canonical math+code narrative: for each
module, which `main.tex` result it realizes, the proof technique vs the
algorithmic realization, the numeric primitive it reduces to, the precision
argument, and the cross-check ladder. Start there for the leaves-first build
order.

## Known limits

Stated plainly.

- **The algorithm is qubit-only by design.** The whole rounding rests on two
  `2×2` miracles that **fail for `d ≥ 3`** (`main.tex:951`, Discussion):
  transitivity (`lem:transitivity`, `main.tex:1373`) needs the pivot to have a
  nonzero spectral gap so its eigenbasis is unique, and a small-gap `2×2`
  Hermitian is close to a multiple of `I` (what makes snapping cheap). Neither
  survives to qutrits. The implementation does **not** generalize to qudits; the
  value-types store `4×4` (two-qubit) terms only.
- **The headline constant 216 is large for `ε` near 1.** The bound
  `‖ĥ_I − h_I‖ ≤ 216 ε^(1/6)` is only meaningful when `ε` is small: at
  `ε = 10^(−3)` it is `216·(10^(−3))^(1/6) ≈ 65`, far above the unit-norm scale
  of the terms, yet the *realized* per-term error is much smaller. The bound is
  the correctness spec, not the typical value. 216 is never rounded or softened
  to `O(1)` anywhere in this project; `ε^(1/6)` stays `ε^(1/6)` and the `ε` tails
  are not dropped. The NP-containment reduction *doubles* the constant to 432 in
  the relative promise gap `γ` (`corollary:NP-Containment`, `main.tex:1896`) — a
  real factor, not a typo.
- **The mechanical pivots differ from the paper's hand-chosen ones.** For the
  worked triangle, `round_hamiltonian` reproduces a *different, equally valid*
  rounding (exact commutation + `216 ε^(1/6)`), not the published `ĥ_ij`
  verbatim; the published terms are reproduced only by injecting the paper pivots
  (the C-level `rac_double_cheese_apply_d` path). See `paper/FINDINGS.md §A3`.
- **Relied upon but not reproved (external ingredients):** Weyl's inequality
  (`lem:spectral-stab`, `main.tex:1033`), Bravyi–Vyalyi CLH ∈ NP
  (`thm:clh-in-np`, `main.tex:1186`), the KKR QMA-completeness baseline, Capel's
  Gibbs continuity (`prop:continuity`, `main.tex:1925`), Solovay–Kitaev /
  Dawson–Nielsen, and Low–Wiebe interaction-picture simulation. These are cited
  and used, not reproved.

## Repository layout

```
src/                47 C cores (src/*.c), each ≤ ~200 LOC, two number paths:
                      *_arb.c  FLINT acb/arb certified path (the certificates)
                      *.c      LAPACK / closed-form 2×2 double path (prec=53 anchor)
include/rac/        24 public headers (rac.h + per-module *.h; storage-layout contract)
tests/              43 files — 33 test_*.c cross-checks + the triangle oracles
                      (oracle_triangle.inc.h @748-910, oracle_abstract_triangle.inc.h
                      @483-535), the adversarial corpus (rac_adversarial.{h,c}), and
                      the fail-loud watchdog (rac_watchdog.{h,c})
julia/RoundingAlmostCommuting.jl/   the Julia package: 20 src files (ccall surface,
                      idiomatic api*.jl verbs, value-types, FLINT/arb marshalling)
docs/               the Documenter.jl site (docs/src/*); make.jl executes examples
paper/
  src/main.tex      canonical ground truth (arXiv source, 1993 lines)
  shards/shard-A..F.md   per-region maps (statement + proof + realization + checks)
  DEPENDENCY_GRAPH.md    result DAG + leaves-first implementation build order
  FINDINGS.md            living log of paper typos / subtleties / open questions
CMakeLists.txt      CMake build (sibling pattern); Makefile forwards to it
ALGORITHM.md        canonical math+code narrative (per-module, cited)
BUILDING.md         build / test / install / consume instructions
CLAUDE.md AGENTS.md HANDOFF.md   working notes for the maintainer / coding agents
```

## Citation

This is an independent realization of the constructions in:

> Islam Faisal, Anand Natarajan, Alexander Poremba, *Rounding Almost Commuting
> Hamiltonians*, arXiv:2605.26096 (2026).

```bibtex
@misc{faisal2026rounding,
  author = {Faisal, Islam and Natarajan, Anand and Poremba, Alexander},
  title  = {Rounding Almost Commuting Hamiltonians},
  year   = {2026},
  eprint = {2605.26096},
  archivePrefix = {arXiv},
  primaryClass  = {quant-ph}
}
```

The paper's authors have no involvement in this package; any errors in the
algorithms or their bounds are ours alone. The certified arithmetic uses
[FLINT/arb](https://flintlib.org/); the fast double path uses LAPACK/LAPACKE.

## License

GNU Affero General Public License v3.0 — see [LICENSE](LICENSE).
