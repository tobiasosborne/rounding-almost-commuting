# HANDOFF — rounding-almost-commuting

Five-minute orientation. Read `CLAUDE.md` next, then `paper/src/main.tex`.

## What this project is

Implement and numerically certify the algorithm of arXiv:2605.26096, *Rounding
Almost Commuting Hamiltonians* (Faisal, Natarajan, Poremba): round a 2-local
qubit Hamiltonian with pairwise `eps`-almost-commuting terms to a nearby exactly
commuting one, per-term error `216 eps^(1/6)`. Methodology inherited from the
sibling `../almost-idempotent-channels` (ground-truth-before-code, cite
everything, cross-checks over unit tests, the bound is the spec). The paper's
algorithm is already constructive, so the work is faithful implementation +
bound certification, not constructivization.

## Current state (2026-06-15)

**Done — Task 1: paper decomposition.** The paper is decomposed into ground-truth
chunks with a verified logical dependency structure.

- `paper/src/main.tex` — arXiv e-print extracted (1993 lines, single file).
  `paper/source.tar.gz` is the verbatim tarball; do not edit.
- `paper/shards/shard-A..F.md` — six per-region maps (intro/technical-overview,
  preliminaries, pinching/snapping/transitivity, local-to-global, main theorem,
  applications). 44 result blocks total. Each result: faithful statement (exact
  constants), proof method, the numeric primitive that realizes it, the
  inequality to certify, a cross-check oracle, precision notes, dependencies,
  and risks/typos.
- `paper/DEPENDENCY_GRAPH.md` — registry table of all results, the dependency
  adjacency (every edge cited to the `.tex` line where the dependency is
  invoked), a 6-layer topological implementation build order, and an external-
  dependencies table.
- `paper/results-dag.mmd` — standalone mermaid DAG (34 nodes, 47 edges, verified
  ACYCLIC by topological sort; colored by role). Also embedded in
  `DEPENDENCY_GRAPH.md`.
- `paper/FINDINGS.md` — living log of `.tex` issues found during decomposition.
  One load-bearing typo (§B1: missing `1/2` in the printed Pauli expansion at
  L1092 — implementation MUST use `A^a = (1/2) Tr[sigma^a A]`); the rest are
  cosmetic typos or notation slips, none affecting the main theorem.

How it was produced: maintainer read the full paper, then a Workflow fanned out 6
shard-writer subagents (one per chunk) → a graph synthesizer → an adversarial
completeness/faithfulness critic. Critic result: mermaid valid & acyclic, 0 bad
dependency edges (all sampled edges verified in the `.tex`), no missing results.
(The critic's single "coverage gap" was a false positive — `lem:spectral-stab`
*is* in the registry table.)

## The dependency structure in one breath

Leaves: Pauli orthogonality, simultaneous diagonalization, the commutator
triangle inequality, the partial-trace norm bound, Weyl's corollary, the problem
definitions. → Qubit toolbox: `thm:pinch` (exact equality) and the snapping
lemma (exact equality), plus the qubit-only transitivity lemmas. → Local-to-
global: local Pauli decomposition → `thm:comm-propagates-down` and snap-2-to-1.
→ `lemma:double-extra-cheese` (multi-qubit pinching) → **`thm:transforming-
hamiltonian`** (headline). → Applications: NP containment, Gibbs reduction,
Hamiltonian-simulation sketch. External (relied on, not proved): Weyl,
Bravyi–Vyalyi CLH∈NP, KKR baseline, Capel continuity, Solovay–Kitaev, Low–Wiebe,
Watrous contractivity.

## Done — Task 2: build skeleton (tracer bullet, green)

**Stack: C + FLINT/arb + Julia** (confirmed 2026-06-15), full mirror of the
sibling. The toolchain is proven end-to-end before any algorithm (the sibling's
`test_smoke` discipline):
- `CMakeLists.txt` + `tests/CMakeLists.txt` + `Makefile` + `BUILDING.md` —
  single-compile OBJECT lib → `librac.so` + `librac.a`; FLINT + LAPACKE + LAPACK
  + BLAS + m link (both Debian gotchas handled); `-DNDEBUG` stripped so asserts
  stay live; CTest fast/slow split + per-test TIMEOUT. Library + tests only;
  install/export/pkg-config deferred (later increment).
- `include/rac/rac.h` — public surface + the row-major storage-layout contract;
  `src/rac.c` — `rac_version()`, version single-sourced from CMake.
- `tests/test_smoke.c` — version + `I·I=I` in `acb_mat` (FLINT reachable) +
  C99-complex storage check. **Passes.**
- `julia/RoundingAlmostCommuting.jl/` — Project.toml (uuid
  4e4073d6-…), the module, `src/librac.jl` (Preferences libpath, dlopen, dlsym;
  libgmp preload + RTLD_DEEPBIND kept verbatim — load-bearing), `rac_version`
  wrapper, `test/runtests.jl`. **5/5 pass**; `ccall` returns "rac 0.1.0".

Verified green: `cmake -S . -B build && cmake --build build`, `ctest` 1/1;
`julia --project=julia/RoundingAlmostCommuting.jl -e 'using Pkg; Pkg.test()'`
5/5.

## Done — Task 3: Layer 0→1 qubit toolbox cores (beads epic rac-bsi)

Four C cores, each double + arb path, double-vs-arb@prec=53, all hostile-reviewed
(combined sweep verdict: all SHIP), every cross-check mutation-proven non-vacuous.
`ctest` 5/5 green, zero warnings.

| bead | core | files | key cross-check |
|---|---|---|---|
| rac-bsi.1 ✓ | `rac_qubit2x2` 2×2 Hermitian spectral (eig, gap, projector, op-norm, commutator) | `rac_qubit2x2.{c,h}`, `rac_qubit2x2_arb.c`, `test_qubit2x2.c` | closed-form vs `zheev`; double vs arb (certified containment + tight radius) |
| rac-bsi.3 ✓ | `rac_pinch` `def:pinching-operator` + `thm:pinch` | `rac_pinch.{c,h}`, `rac_pinch_arb.c`, `test_pinch.c` | **exact eq** `‖B−𝒫_A(B)‖=‖[B,A]‖/Δ(A)` (vs independent `zgesvd`) |
| rac-bsi.4 ✓ | `rac_snap` `def:snapping-operator` + snapping lemma | `rac_snap.{c,h}`, `test_snap.c` | **exact eq** `‖B−𝒮(B)‖=Δ(B)`; λmax pinned structurally (§C2) |
| rac-bsi.2 ✓ | `rac_pauli` Paulis + extraction (§B1 `1/2`) + 2-qubit local decomposition | `rac_pauli.{c,h}`, `rac_pauli_arb.c`, `test_pauli.c` | round-trip + transpose-discriminating fixture vs external Kronecker/`Tr_r` ref |

Hostile review caught and we fixed three vacuous cross-checks in `rac_qubit2x2`
(midpoint-slack arb compares, uncovered conjugation, uncovered arb projector) —
the hardened `assert_certified` pattern (widened-ball containment +
`radius < 1e-10`) is now the house standard, reused by every later core.

Open follow-up: **rac-bsi.5** (P3) — document a `Δ ≫ √ε_mach` precondition for
pinch + a near-degenerate test (pinch divides by −Δ; residual ~1e-16/Δ). Outside
the real operating envelope (pivots are η-gapped, η macroscopic); the epic stays
`in_progress` until it lands.

## Next step — Task 4: Layer 2 (toward the main theorem)

Continue bottom-up per `paper/DEPENDENCY_GRAPH.md`:
`lem:transitivity` (gapped transitivity, uses `fact:sim-diag`),
`lem:transitivity-almost` (robust, uses pinch + transitivity + the commutator
triangle ineq — certify `‖[A,C]‖ ≤ 6ε/ξ` at the hypothesis boundary),
`def:gapped-pauli-decomp`, `thm:comm-propagates-down` (uses `rac_pauli` +
`lem:opnorm-orthog-components` + `fact:op-norm-ptrace` — note these two prelim
helpers are not yet implemented), and `thm:snapping-2-local-hamiltonian-term`.
Then `lemma:double-extra-cheese` and the headline `thm:transforming-hamiltonian`,
with the concrete-triangle end-to-end oracle (§A3, `main.tex:748–910`) as the
Rule-6 headline check. New C cores in `src/rac_*.c` (≤200 LOC), cross-check first,
hostile-review the math, track in beads under a new epic.

## Housekeeping

Repo is under **git** (local, no remote) + **beads** (prefix `rac`, init
2026-06-15). The C/Julia source files are present but **untracked** (only the
`bd init` commit exists) — not committed because the user has not asked; offer
to commit at a natural boundary. No remote, so the bd-added "git push" session
protocol does not apply. No CI.
