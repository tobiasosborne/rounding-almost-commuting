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

## Current state (2026-06-16)

**LATEST: sibling-parity build-out complete — see "Task 6" at the bottom of this
file.** The algorithm core was done 2026-06-15 (Tasks 1-5); Task 6 brings the
*surrounding* package up to the sibling `../almost-idempotent-channels` standard:
full Julia bindings (4728 tests), a Documenter.jl docs site, a benchmark suite,
an adversarial/stress/watchdog test layer, independent oracles, and
install/export/pkg-config + LICENSE. Everything below (Tasks 1-5) still holds.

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

## Task 5 — Layer 3-5 (epic rac-h2h): COMPLETE

**PROJECT COMPLETE.** Every labelled result of arXiv:2605.26096 — Layers 0–5 — is
a faithful, double/arb-certified, adversarially-reviewed C implementation. **29/29
beads closed, 25 commits since baseline, clean tree, suite 24/24.**

| bead | result | @ | status |
|---|---|---|---|
| rac-h2h.1 | lemma:double-extra-cheese (multi-qubit pinching) | 1803 | ✓ §A3 triangle ĥ_ij to ~2e-16 |
| rac-h2h.2 | **thm:transforming-hamiltonian** (HEADLINE, 216 ε^1/6) | 1601 | ✓ exact-comm 3.66e-16/480; ratio 0.0185 |
| rac-h2h.8 | fact:weyl-corollary (λmin stability) | 1042 | ✓ |dΔλmin|≤‖A−B‖, λmin extractor |
| rac-h2h.3 | thm:aclh-to-clh-reduction | 1881 | ✓ γ'=γ−432 ε^1/6; shift ≤216m ε^1/6 |
| rac-h2h.4 | corollary:NP-Containment | 1896 | ✓ threshold + NP-witness (ext Bravyi–Vyalyi) |
| rac-h2h.5 | thm:gibbs-reduction | 1935 | ✓ Gibbs state + Capel continuity (ext) |
| rac-h2h.6 | lem:com-ham-fast | 1959 | ✓ e^{iHt}=∏e^{ih_i t}; non-vacuity (ext SK) |
| rac-h2h.7 | sketch:ham-sim | 1975 | ✓ H=Ĥ+Δ, ‖Δ‖≤216m ε^1/6 (ext Low–Wiebe) |

**The headline (rac-h2h.2):** `rac_round.h` + `src/rac_round{,_snap,_pivot,_verify,_arb}.c`.
Two snapping rounds (η₂=ε^1/3, η₁=√(ε+16η₂)≤5ε^1/6) → per-qubit pivot selection
(Cases 1/2a/2b) → global pinch (double-extra-cheese). Verified: exact commutation
`max‖[ĥ_I,ĥ_J]‖=3.66e-16` over 480 random almost-commuting H; per-term ratio
`err/(216 ε^1/6)=0.0185`; §A3 triangle — paper pivots reproduce `ĥ_ij` to 0.

**External boundary (relied on, NOT reproved; marked in docstrings):** Weyl
(`fact:weyl-corollary`/`.3`), Bravyi–Vyalyi CLH∈NP (`.4`), Capel continuity (`.5`),
Solovay–Kitaev (`.6`), Low–Wiebe interaction-picture sim (`.7`).

**No open work.** Possible future polish (all optional, untracked): simplify the
now-redundant §C8 consumer workarounds back to the root-fixed frontier primitive
(`rac_transitivity_arb`, `rac_transitivity_almost_arb`, `rac_commutator_tri_arb`,
`rac_simdiag_arb`); install/export/pkg-config (deferred from the build skeleton).

**Done (bead rac-4ak.3): abstract-triangle second oracle.** The abstract triangle
(`main.tex:483-535`, the gap-or-snap walk-through) is now an oracle, complementing
the concrete triangle (`main.tex:748-910`, `tools/oracle_triangle.jl`).
`tools/oracle_abstract_triangle.jl` independently realizes (in Julia, no ccall)
the eq:almost-commuting-A-B propagation (`main.tex:507-510`), the exact pinch
equality `||B-P_A(B)||=||[B,A]||/Delta(A)` (thm:pinch@1232), and the snap equality
`||A-S(A)||=Delta(A)` (snapping lemma@1334) under the eta=sqrt(eps) gap-or-snap
decision (`main.tex:528-535`); it asserts both exact equalities to residual 0.0
(gate 1e-12) before emitting `tests/oracle_abstract_triangle.inc.h`. The C
consumer `tests/test_abstract_triangle.c` re-checks the SAME equalities through
librac (`rac_2x2_pinch_d`/`rac_2x2_snap_d`/`rac_2x2_gap_d`), 13 checks green;
mutation-proven (corrupt the fixture gap -> SIGABRT). FINDINGS §A3 item closed.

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

## Task 6 — sibling-parity build-out (epics rac-3d1/3md/a6m/4ak/8f7/d3a): COMPLETE

Brought the package surrounding the (already complete) algorithm core up to the
sibling `../almost-idempotent-channels` standard. A gap analysis registered **44
beads across 6 epics**, all closed. Orchestrated as background Workflows: three
file-disjoint wave-1 streams (Julia on `build/`; C build-out on an isolated
`build-parity/`; docs-prose), a wave-2 docs stream, then an adversarial review +
verify pass. All wave artifacts verified on disk + green; review found **7
findings, all minor, 0 critical/major**, all fixed (below).

Final verified state (2026-06-16):
- **C suite:** `build/` (default, bench OFF) `ctest` **33/33**; with
  `-DRAC_BUILD_BENCH=ON` **39/39** (24 original + 8 adversarial/oracle fast + 1
  slow stress + 6 bench). Zero warnings.
- **Julia:** `Pkg.test()` **4728/4728** (was a 21-LOC smoke test binding only
  `rac_version`).
- **Docs:** `julia --project=docs include("docs/make.jl")` builds clean, doctests
  EXECUTE against `librac`; only the intentional no-remote navbar warning (Rule 13).

What landed, by epic:
- **rac-8f7 julia-api:** `julia/.../src` 4 -> 34 files (~5000 LOC): value-types
  mirroring the C structs (ABI offsets asserted via `offsetof` probe), marshalling
  for the row-major 4x4/16-entry complex ABI, `librac.jl` symbol table, 7 ccall
  layers (63 ccall sites: qubit toolbox, Pauli, the `rac_round` headline, arb
  certified checkers, the Section-6 apps), idiomatic `api.jl` + `show.jl`, and a
  13-file test suite + Aqua. Tests are non-vacuous: triangle rounds to bound 21.6
  with exact commutation + locality; mutation-non-vacuous bound sweep.
- **rac-d3a docs:** `ALGORITHM.md` (1093 L, 22 module sections, every claim cited
  to `main.tex`), `MODULE_PLAN.md` (351 L), a 24-page Diataxis Documenter.jl site
  (`docs/`) with executed `@example`/`jldoctest` against the real verbs, `README.md`
  57 -> 325 L (badges; the stale "stack is an open decision" line removed),
  `docs/plots/` (4 figure generators + PNGs), `docs/adversarial/` catalog.
- **rac-3md bench:** `bench/rac_bench.h` (BENCH-line harness mirroring
  `aic_bench.h`), 6 benches (smoke, qubit2x2, opnorm, pauli, round, threshold),
  CMake `RAC_BUILD_BENCH` (OFF default) + `make bench`, `PROFILING.md` (23 KB,
  measured: double-vs-arb ratios, O(m) pipeline scaling, near-threshold 1/Delta
  ball blow-up with the precision lever).
- **rac-a6m adversarial:** `tests/rac_adversarial.{h,c}` evil-input corpus,
  `rac_watchdog.{c,h}` (fork+SIGALRM, self-tested), `rac_test.h` shared harness +
  certified ball-close predicates, stress drivers for FINDINGS C7 (small-gap
  conditioning), C8 (arb_sqrt zero-straddle), the Delta><eta branch flip, and
  large-m `rac_round` scaling. The 2 ad-hoc death-oracles migrated to the watchdog.
- **rac-4ak tooling:** `tools/` independent Julia oracles (explicit triangle
  `main.tex:748-910` matching `hat_h_ij` to ~4e-16; abstract triangle; adversarial
  fixtures), committed `tests/fixtures_triangle.inc.h` + `fixtures_adversarial.inc.h`
  golden masters wired into the C tests (replacing hand-typed constants), `make
  fixtures` (deterministic, stable sha256).
- **rac-3d1 packaging:** `LICENSE` (AGPL-3.0, byte-identical to the sibling),
  install/export rules, `cmake/RACConfig.cmake.in` + `cmake/rac.pc.in` (verified
  installing to `/tmp/racinst`), `make install`.

Review findings fixed (all minor): (1-3) ALGORITHM.md citation slips — A_1/A_2
pivot lines transposed (now A_1@879, A_2@861), four invented label *names*
(`thm:kkr`, `sketch:ham-sim`, `roadmap:abstract-triangle`,
`example:concrete-triangle` — line numbers were correct, labels don't exist in the
`.tex`) replaced with descriptive refs, the 2x2 radicand annotated as a derived
form (not verbatim `main.tex:984`); (4) Julia `Ref{_CRounded}()`/`Ref{_CHamsim}()`
were uninitialized — now zero-initialized so `rac_*_clear`'s "safe on a zeroed out"
contract holds on any C return path (`_zero_crounded`/`_zero_chamsim`); (5)
`flint_arb.jl` hardcodes FLINT 3.0.x struct sizes/offsets — added a load-time
`flint_version` guard that errors on non-3.x and warns on 3.x != 3.0; (6)
`test_gap_decision_branch_flip.c` read the arb ball MIDPOINT — now bounds the
UPPER edge (genuine certified enclosure); (7) `test_round_large_m_scaling.c` +
`test_adversarial_fixtures.c` rest on live `assert()` — added a local
`#ifdef NDEBUG #error` guard so a `-DNDEBUG` build fails loud, not silently vacuous.

Notes for next session:
- Canonical build dir is `build/` (default config, bench OFF). Benches:
  `make bench` (or configure `-DRAC_BUILD_BENCH=ON`). `build-parity/` was a
  scratch dir during the build-out and has been removed.
- The docs navbar warning ("repository root URL") is expected and intended: no git
  remote (Rule 13). `make.jl` documents this with `remotes = nothing`.
- Optional future polish (untracked, none open): wire `docs/plots` PNGs into the
  CI-free figure refresh; add the abstract-triangle `main.tex:483` walk-through as a
  third C oracle; a Mathematica `.wls` third-rung triangle cross-check (the
  `make fixtures` hook for it exists).

## Task 7 — condensed-matter comparison study (epic rac-gf8): COMPLETE

Compared the rounding algorithm against perturbation theory + EXACT results for
condensed-matter models, per a verified scoping pass. 13 beads (12 planned + 1
self-filed followup). New reusable library capability + a docs/research memo.

Verified final state (2026-06-16):
- **C suite** `build/` 36/36 (adds rac_partition tests); with bench 39/39+.
- **Julia** `Pkg.test()` 5094/5094 (was 5015; +partition bindings + study modules).
- **Docs** build EXIT 0 (memo + figures wired in; only the no-remote navbar warning).

New code:
- C: `src/rac_partition.c` (dense Z + free energy), `rac_partition_commuting.c`
  (classical exact-Z for a commuting Hhat), `rac_partition_transfer.c` (O(n) chain
  transfer matrix); `rac_partition_internal.h` shares the lambda_min-shifted
  logsumexp refactored out of `rac_gibbs.c`. `include/rac/rac_partition.h`.
- Julia: `src/{models,freefermion,ed,perturbation}.jl` (lattice builders measuring
  realized eps; free-fermion exact TFIM; uncapped ED; PT + high-T), `ccall_partition.jl`
  + `api_partition.jl` (verbs partition_function_c/free_energy_c/free_energy_commuting/
  partition_function_transfer/lambda_min), + test files.
- `docs/plots/`: tfim_energy.jl, grid_scaling*.jl, free_energy_envelopes.jl,
  free_energy_pt_vs_round.jl, transfer_matrix_scaling.jl (+ PNGs in docs/src/assets).
- `docs/research/cm_comparison.md` (+ rendered docs/src/explanation copy) and
  `docs/research/data/obj{1,2,3}*.md` (committed result tables).

The findings (honest, empirical-foregrounded):
- **Obj1 (1D TFIM near ferro):** eps=2g/(1+g^2) exactly (weak-field log-log slope
  0.9998, computed+asserted); rounding DISCARDS the field -> classical Ising
  (max_pair_comm ~1e-16); per-term error ~h (LINEAR) but ground-ENERGY error
  = g^2/4 (QUADRATIC, measured slope 2.0018). Exact e(g)=-(2/pi)(1+g)E(4g/(1+g)^2)
  (Pfeuty 1970); PT -1-g^2/4-g^4/64-g^6/256. Certified 216 eps^{1/6} envelope
  (147-216) VACUOUS for all physical h. Fails near/above the QCP g>=1.
- **Obj2 (2D near-CLH, 2-local):** SCOPE CORRECTION — Schuch (arXiv:1105.2843) is
  4-LOCAL and does NOT apply; the operative result is Bravyi-Vyalyi (2-local CLH in
  NP, thm:clh-in-np main.tex:1186) -> corollary:NP-Containment. 2D Ising+transverse
  gap vs independent Lanczos ED (|gap|/bound ~3e-5); grid scaling to n=144/m=264
  (empirical C << 216, comm 5e-16); NP boundary.
- **Obj3 (partition functions):** commuting Z_round is classical/exact, computed 3
  ways agreeing to machine precision; O(n) transfer-matrix vs exponential dense
  (240,680x faster at n=12, reaching n=40). Capel continuity (prop:continuity
  main.tex:1925) bounds the GIBBS-STATE TRACE DISTANCE (reference curve, vacuous at
  beta=0.17 -> 2.9e208); the actual free-energy error obeys the tight 1-Lipschitz
  (Weyl) per-site bound ||H-Hhat||/n at every beta.

Process: scoping workflow (4 tracks, web-cited) -> wave-1 (C cores + Julia modules,
disjoint streams) -> wave-2 (rebuild build/ + bindings) -> wave-3 (experiments +
figures) -> capstone memo -> adversarial PHYSICS-correctness review (3 lenses). The
review caught a fabricated "measured" eps-slope (hardcoded 0.997, never computed;
replaced with a genuinely computed+asserted 0.9998) plus Capel-as-free-energy-bound
overstatement and a 1-Lipschitz-vs-Peierls mislabel — all remediated. rac-gf8.13
(return-path norm tolerance for ||hat_h||>1 outputs) filed + resolved.
