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

Follow-up **rac-bsi.5** (P3) — DONE; see the next section. The `rac-bsi` epic is
CLOSED (auto-closed when rac-bsi.5 closed).

## Done — rac-bsi.5 + git tracking established (2026-06-15)

**rac-bsi.5** (closed): pinch near-threshold operating envelope. `rac_pinch.h`
documents `Δ(A) ≫ √DBL_EPSILON ≈ 1.5e-8`; the residual `| ‖B−P_A(B)‖ −
‖[B,A]‖/Δ | ~ DBL_EPSILON/Δ` (NOT 1/Δ²) via TWO channels — projector/rotation +
commutator/**shift**; the O(1) **shift** is the load-bearing anti-vacuity element,
NOT the rotation. `test_pinch.c` gained near-threshold double/arb +
channel-isolating `mechanism` tests. Adversarial review caught a major
faithfulness bug (the first cut's "blow-up entirely on the LHS / diagonal pivot
vacuous" claim was numerically false) — fixed. Recorded as **FINDINGS §C7**.

**git:** the repo now tracks the full source (local only, no remote, no CI).
Commits: `13c432f` baseline (Tasks 1-3), `ff0745a` rac-bsi.5, then Layer-2
per-leaf commits (below).

## Task 4 — Layer 2 (epic rac-iu1): COMPLETE

All Layer 2 results built + double/arb-certified + adversarially reviewed +
committed. Full suite **16/16**. Each = one C core (double + arb, ≤200 LOC/file),
cross-check-before-code, double-vs-arb@prec=53. Done across 5 race-free batches.

| bead | result | @ | commit |
|---|---|---|---|
| rac-iu1.1 | fact:sim-diag | 1022 | `e285c8e` (larger-gap pivot, §C7 guards) |
| rac-iu1.2 | lem:transitivity-of-almost (commutator triangle) | 999 | `5f291c3` |
| rac-iu1.7 | def:gapped-pauli-decomp | 1470 | `e1d0ae3` (tri-state arb) |
| rac-iu1.4 | lem:transitivity (gapped) | 1373 | non-vacuous conclusion oracle; §C8 fix |
| rac-iu1.9 | thm:snapping-2-local-hamiltonian-term | 1570 | snap-to-λmax, ≤4η |
| rac-iu1.3 | fact:op-norm-ptrace | 1055 | general-PSD (§B2); arb_ge rigorous |
| rac-iu1.5 | lem:opnorm-orthog-components | 1483 | per-component + proof-core identity |
| rac-iu1.6 | lem:transitivity-almost (‖[A,C]‖≤6ε/ξ) | 1406 | §C9 self-term slack |
| rac-iu1.8 | thm:comm-propagates-down | 1534 | 8×8 lift; proof-identity validates ordering |
| rac-iu1.10 | rac_op4x4 (infra: 4×4 Herm op-norm) | — | LAPACKE + eig_global_enclosure |
| rac-iu1.12 | rac_opnxn (infra: general n×n op-norm) | — | anchors on rac_op4x4 |

Open in `rac-iu1`: only **rac-iu1.11** (P3, §C8 NaN hardening of `rac_commutator_tri_arb.c`
+ `rac_simdiag_arb.c`) — in flight (background agent). Epic closes when it lands.

## Task 5 — Layer 3-5 (epic rac-h2h): the headline + applications

**Layers 0–4 COMPLETE.** The headline algorithm and everything it rests on is
built, double/arb-certified, adversarially reviewed, committed. Suite **18/18**.

| bead | result | @ | status |
|---|---|---|---|
| rac-h2h.1 | lemma:double-extra-cheese (multi-qubit pinching) | 1803 | ✓ §A3 triangle ĥ_ij to ~2e-16 |
| rac-h2h.2 | **thm:transforming-hamiltonian** (HEADLINE, 216 ε^1/6) | 1601 | ✓ exact-comm 3.66e-16/480; ratio 0.0185 |
| rac-h2h.3 | thm:aclh-to-clh-reduction | 1881 | ○ needs fact:weyl-corollary (unbuilt leaf) |
| rac-h2h.4 | corollary:NP-Containment | 1896 | ● blocked on .3 (+ ext Bravyi–Vyalyi) |
| rac-h2h.5 | thm:gibbs-reduction | 1935 | ○ ready (+ ext Capel) |
| rac-h2h.6 | lem:com-ham-fast | 1959 | ○ ready (mostly external SK) |
| rac-h2h.7 | sketch:ham-sim | 1975 | ● blocked on .2,.6 (sketch only) |

**The headline (rac-h2h.2):** `rac_round.h` + `src/rac_round{,_snap,_pivot,_verify,_arb}.c`.
Two snapping rounds (η₂=ε^1/3, η₁=√(ε+16η₂)≤5ε^1/6) → per-qubit pivot selection
(Cases 1/2a/2b) → global pinch (double-extra-cheese). Verified: exact commutation
`max‖[ĥ_I,ĥ_J]‖=3.66e-16` over 480 random almost-commuting H (inputs checked
`‖[h_I,h_J]‖≤ε`); per-term ratio `err/(216 ε^1/6)=0.0185`; §A3 triangle — paper
pivots reproduce `ĥ_ij` to 0, deterministic Case-2b argmax gives a different-but-valid
exactly-commuting rounding (documented). All 3 review lenses SHIP.

**Next step (Layer 5 applications — wind-down; several lean on EXTERNAL results):**
First build the deferred leaf **fact:weyl-corollary** (`‖A−B‖≤ε ⇒ |λmin(A)−λmin(B)|≤ε`,
direct from external Weyl), then **rac-h2h.3 thm:aclh-to-clh-reduction** (the ground-
energy shift `≤216 m ε^1/6`; FINDINGS §A6: relative gap γ=δ/m, constant DOUBLES
216→432) → **.4 NP-containment** (threshold γ−432 ε^1/6 ≥ 1/poly(n); + external
Bravyi–Vyalyi). The remaining apps lean on external results we do NOT reprove
(CLAUDE.md): **.5 Gibbs** (Capel continuity), **.6 com-ham-fast** (Solovay–Kitaev),
**.7 ham-sim** (Low–Wiebe, sketch) — implement as light numeric oracles / documented
sketches, clearly marking the external boundary.

## Methodology notes (carry forward)

- Orchestration = background Workflows: **serial implement** (one writer/builder —
  no build-dir race; `CONFIGURE_DEPENDS` auto-globs new `src/`+`tests/` files),
  **parallel read-only review** (reviewers run `ctest` only, never `cmake --build`),
  **serial remediate**. The adversarial gate (2 lenses: faithfulness, rigor)
  caught a real defect in nearly every batch (vacuous oracle, seed-masked
  flakiness, false/inaccurate docstring, §C8 NaN) — keep it.
- The **§C7** small-gap conditioning (~ε_mach/Δ, two channels) recurs wherever a
  near-degenerate pivot appears; floor picked-pivot gaps in tests or they go
  seed-masked-flaky. **§C8**: no zero-straddling `arb_sqrt` — use `arb_sqrtpos`.
- New infra primitives beyond the paper: `rac_op4x4`, `rac_opnxn` (Hermitian
  op-norm via LAPACKE_zheev + `acb_mat_eig_global_enclosure`).
- Beads: prefix `rac`; epics `rac-iu1` (Layer 0-2), `rac-h2h` (Layer 3-5). No
  remote, so the bd "git push" session protocol does not apply.
