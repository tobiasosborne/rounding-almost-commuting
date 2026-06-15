# DEPENDENCY_GRAPH.md — Rounding Almost Commuting Hamiltonians

> Logical dependency structure of *Rounding Almost Commuting Hamiltonians*
> (Faisal, Natarajan, Poremba; arXiv:2605.26096). Canonical source:
> `paper/src/main.tex` (single file, 1993 lines). Every edge below was checked
> against the cited `\Cref`/`\ref`/`\cite` in the actual proof text; corrections
> versus the shard extraction are listed in the closing notes. The standalone
> mermaid byproduct is `paper/results-dag.mmd`.

## Orientation

The paper proves one headline result — `thm:transforming-hamiltonian` (`main.tex:1601`):
a deterministic O(m)-time classical algorithm that rounds a pairwise eps-almost
commuting 2-local qubit Hamiltonian to a nearby *exactly* commuting 2-local qubit
Hamiltonian with per-term error `<= 216 eps^(1/6)`. The whole edifice is built
from elementary 2x2 Hermitian linear algebra, organized in four layers that feed
the main theorem: (1) **Preliminaries** — a commutator triangle inequality
(`lem:transitivity-of-almost-commutatitivty`), simultaneous diagonalization
(`fact:sim-diag`), a partial-trace operator-norm bound (`fact:op-norm-ptrace`),
Pauli orthogonality (`fact:pauli-properties`), Weyl's-inequality corollary
(`fact:weyl-corollary`), and the problem definitions (2-LH/CLH/ACLH); (2) the
**qubit toolbox** — pinching (`thm:pinch`, an exact equality), snapping
(`lemma:snapping...`, an exact equality), and the qubit-only transitivity
miracle (`lem:transitivity`, `lem:transitivity-almost`); (3) the
**local-to-global** bridge — local Pauli decomposition
(`algebra-fact-pauli-decomposition`), an orthogonal-component norm bound
(`lem:opnorm-orthog-components`), commutation propagating down to local components
(`thm:comm-propagates-down`), and snapping a 2-local term to 1-local
(`thm:snapping-2-local-hamiltonian-term`); (4) the **main theorem** plus its
multi-qubit pinching helper (`lemma:double-extra-cheese`). Section 6 consumes the
main theorem in three **applications** (NP containment, Gibbs-sampling reduction,
faster Hamiltonian simulation), each gated by a small set of clearly-marked
**external** results we rely on but do not prove. The leaves are the standard
facts and definitions; the unique sink (within the body) is the main theorem,
after which the three applications fan out.

## Registry table

| label | kind | line | proof status | role |
|---|---|---|---|---|
| InformalTheoremOne | informaltheorem | 267 | informal (formal: thm:transforming-hamiltonian) | roadmap |
| InformalContainment | informaltheorem | 281 | informal (formal: corollary:NP-Containment) | roadmap |
| roadmap:abstract-triangle | example | 483 | informal | roadmap |
| roadmap:gap-or-snap | roadmap | 528 | informal | roadmap |
| roadmap:rounding-algorithm | roadmap | 539 | informal | roadmap |
| example:concrete-triangle | example | 748 | informal (worked oracle) | roadmap |
| roadmap:role-of-transitivity | roadmap | 912 | informal | roadmap |
| roadmap:generalizing-m-terms | roadmap | 932 | informal | roadmap |
| roadmap:discussion-future-work | discussion | 950 | informal | roadmap |
| lem:transitivity-of-almost-commutatitivty | fact | 999 | proved-inline | supporting-lemma |
| fact:sim-diag | fact | 1022 | standard | supporting-lemma |
| lem:spectral-stab (Weyl) | lemma | 1033 | cited (Weyl, tao2010eigenvalues) | external-cited |
| fact:weyl-corollary | fact | 1042 | proved (from Weyl) | supporting-lemma |
| fact:op-norm-ptrace | fact | 1055 | proved-inline | supporting-lemma |
| Pauli matrices | definition | 1078 | def | definition |
| fact:pauli-properties | fact | 1084 | standard | supporting-lemma |
| Binary Promise Problem | definition | 1100 | def | definition |
| defn:k-LH | definition | 1106 | def | definition |
| gamma-2-CLH | definition | 1120 | def | definition |
| (gamma,eps)-2-ACLH | definition | 1129 | def | definition |
| NP | definition | 1140 | def | definition |
| QMA | definition | 1150 | def | definition |
| Completeness | definition | 1166 | def | definition |
| thm:kkr (unlabeled) | theorem | 1180 | cited (KKR) + inline gap-amp | external-cited (baseline) |
| thm:clh-in-np | theorem | 1186 | cited (Bravyi-Vyalyi) | external-cited |
| def:pinching-operator | definition | 1207 | def | definition |
| thm:pinch | lemma | 1221 | proved-inline (EXACT eq) | core-algorithm (KEY) |
| def:snapping-operator | definition | 1319 | def | definition |
| lemma:snapping-hermitian-qubit-hermitian-operator | lemma | 1326 | proved-inline (EXACT eq) | core-algorithm (KEY) |
| lem:transitivity | lemma | 1373 | proved-inline | supporting-lemma |
| lem:transitivity-almost | lemma | 1406 | proved-inline | core-algorithm (KEY) |
| algebra-fact-pauli-decomposition | lemma | 1437 | proved-inline | core-algorithm (KEY) |
| def:gapped-pauli-decomp | definition | 1470 | def | definition |
| lem:opnorm-orthog-components | lemma | 1483 | proved-inline | supporting-lemma |
| thm:comm-propagates-down | theorem | 1534 | proved-inline | core-algorithm (KEY) |
| thm:snapping-2-local-hamiltonian-term | theorem | 1570 | proved-inline | core-algorithm |
| thm:transforming-hamiltonian | theorem | 1601 | proved-inline | core-algorithm (HEADLINE) |
| lemma:double-extra-cheese | lemma | 1803 | proved-inline | core-algorithm (KEY) |
| thm:aclh-to-clh-reduction | theorem | 1881 | proved-inline | application |
| corollary:NP-Containment | corollary | 1896 | proved-inline | application |
| prop:continuity | proposition | 1925 | cited (Capel_2025) | external-cited |
| thm:gibbs-reduction (unlabeled) | theorem | 1935 | proved-inline | application |
| lem:com-ham-fast | lemma | 1959 | proved-inline (folklore) | application |
| sketch:ham-sim | sketch | 1975 | sketch | application |

## Dependency adjacency

Format: `<label>  <-  dep (line where invoked), ...`. `[ext]` marks an external
result. Roadmap blocks (Section 1) are forward-references to the formal results
and are listed separately at the end; they are not part of the build order.

### Preliminaries (Section 2)
- `lem:transitivity-of-almost-commutatitivty`  <-  operator-norm triangle ineq + sub-multiplicativity (L974, unlabeled)
- `fact:sim-diag`  <-  (leaf; standard linear algebra)
- `lem:spectral-stab` (Weyl)  <-  Weyl's inequality (tao2010eigenvalues, L1031) [ext]
- `fact:weyl-corollary`  <-  `lem:spectral-stab` (L1041)
- `fact:op-norm-ptrace`  <-  variational op-norm characterization + partial-trace adjoint identity (L1072, standard)
- `fact:pauli-properties`  <-  Pauli matrices def (L1078)
- `defn:k-LH`  <-  Binary Promise Problem (L1100); operator norm (L970)
- `gamma-2-CLH`  <-  `defn:k-LH` (L1121)
- `(gamma,eps)-2-ACLH`  <-  `defn:k-LH` (L1130); eps-almost-commute def (L993)
- `NP`, `QMA`, `Completeness`  <-  Binary Promise Problem (L1100); Completeness also <- NP, QMA
- `thm:kkr` (baseline)  <-  `defn:k-LH` (L1180); KKR (L1180) [ext]
- `thm:clh-in-np`  <-  `gamma-2-CLH` (L1188); Bravyi-Vyalyi (L1191) [ext]

### Qubit toolbox (Section 3)
- `thm:pinch`  <-  `def:pinching-operator` (L1226)
- `lemma:snapping-hermitian-qubit-hermitian-operator`  <-  `def:snapping-operator` (L1331)
- `lem:transitivity`  <-  `fact:sim-diag` (L1381)
- `lem:transitivity-almost`  <-  `thm:pinch` (L1414); `lem:transitivity` (L1414); `lem:transitivity-of-almost-commutatitivty` (L1416, L1418)

### Local-to-global (Section 4)
- `algebra-fact-pauli-decomposition`  <-  `fact:pauli-properties` (L1445, L1452)
- `def:gapped-pauli-decomp`  <-  `algebra-fact-pauli-decomposition` (L1471)
- `lem:opnorm-orthog-components`  <-  `fact:op-norm-ptrace` (L1514)
- `thm:comm-propagates-down`  <-  `algebra-fact-pauli-decomposition` (L1536); `fact:pauli-properties` (L1561); `lem:opnorm-orthog-components` (L1561)
- `thm:snapping-2-local-hamiltonian-term`  <-  `algebra-fact-pauli-decomposition` (L1579); `def:gapped-pauli-decomp` (L1572); `def:snapping-operator` (L1584); `lemma:snapping...` (L1584, L1594)

### Main theorem (Section 5)
- `lemma:double-extra-cheese`  <-  `algebra-fact-pauli-decomposition` (L1822); `thm:pinch` (L1835, L1856); `lem:transitivity` (L1835); `thm:comm-propagates-down` (L1841); Watrous Thm 6.12 (L1867) [ext]
- `thm:transforming-hamiltonian`  <-  `thm:snapping-2-local-hamiltonian-term` (L1641); `lem:transitivity-of-almost-commutatitivty` (L1684, L1686, L1694); `thm:comm-propagates-down` (L1747, L1761); `lem:transitivity-almost` (L1768); `lemma:double-extra-cheese` (L1776); `def:gapped-pauli-decomp` (L1640, L1663-1664); `def:snapping-operator` (snapping rounds); `def:pinching-operator` (final pinch)

### Applications (Section 6)
- `thm:aclh-to-clh-reduction`  <-  `thm:transforming-hamiltonian` (L1885); `fact:weyl-corollary` (L1885); input/output classes `(gamma,eps)-2-ACLH`, `gamma-2-CLH`
- `corollary:NP-Containment`  <-  `thm:aclh-to-clh-reduction` (L1901); `thm:clh-in-np` (L1901) [ext]
- `prop:continuity`  <-  Capel_2025 Prop 15 (L1924) [ext]
- `thm:gibbs-reduction`  <-  `thm:transforming-hamiltonian` (L1943); `prop:continuity` (L1948)
- `lem:com-ham-fast`  <-  Solovay-Kitaev / Dawson-Nielsen (dawson2006solovay) [ext]
- `sketch:ham-sim`  <-  `thm:transforming-hamiltonian` (L1977-1979); `lem:com-ham-fast` (L1985); Low-Wiebe Thm 7 (low2018hamiltonian) [ext]

### Roadmap forward-references (Section 1, informal — not build dependencies)
- `InformalTheoremOne`  <-(formalized by)-  `thm:transforming-hamiltonian` (L267)
- `InformalContainment`  <-(formalized by)-  `corollary:NP-Containment` (L281)
- `roadmap:abstract-triangle`  <-(previews)-  `thm:comm-propagates-down`, `thm:pinch`, `algebra-fact-pauli-decomposition`
- `roadmap:gap-or-snap`  <-(previews)-  `thm:pinch`, `lemma:snapping...`
- `roadmap:rounding-algorithm`  <-(previews)-  the whole toolbox + `lemma:double-extra-cheese`
- `example:concrete-triangle`  <-(end-to-end oracle for)-  `thm:transforming-hamiltonian`
- `roadmap:role-of-transitivity`  <-(previews)-  `lem:transitivity`, `lem:transitivity-almost`
- `roadmap:generalizing-m-terms`  <-(previews)-  `thm:transforming-hamiltonian`
- `roadmap:discussion-future-work`  <-(restates)-  `InformalContainment` (qPCP remark)

## Implementation build order (leaves first)

Implement and test layer by layer; within a layer the items are independent.
This is the topological order ending at the headline theorem, then the
applications. Definitions are implemented alongside the first result that needs
them.

**Layer 0 — primitives / leaves (no internal deps):**
1. Pauli matrices (def) and `fact:pauli-properties` (L1078, L1084)
2. `fact:sim-diag` (L1022)
3. `lem:transitivity-of-almost-commutatitivty` (L999)
4. `fact:op-norm-ptrace` (L1055)
5. `fact:weyl-corollary` (L1042; needs external Weyl)
6. Problem defs: Binary Promise Problem, `defn:k-LH`, `gamma-2-CLH`, `(gamma,eps)-2-ACLH`, NP, QMA, Completeness (L1100-1176)
7. `def:pinching-operator` (L1207), `def:snapping-operator` (L1319)

**Layer 1 — qubit toolbox equalities + decomposition:**
8. `thm:pinch` (L1221) — exact equality oracle, depends on `def:pinching-operator`
9. `lemma:snapping-hermitian-qubit-hermitian-operator` (L1326) — exact equality oracle, depends on `def:snapping-operator`
10. `lem:transitivity` (L1373) — depends on `fact:sim-diag`
11. `algebra-fact-pauli-decomposition` (L1437) — depends on `fact:pauli-properties`
12. `lem:opnorm-orthog-components` (L1483) — depends on `fact:op-norm-ptrace`

**Layer 2 — composite toolbox + local-to-global:**
13. `lem:transitivity-almost` (L1406) — depends on `thm:pinch`, `lem:transitivity`, `lem:transitivity-of-almost-commutatitivty`
14. `def:gapped-pauli-decomp` (L1470) — depends on `algebra-fact-pauli-decomposition`
15. `thm:comm-propagates-down` (L1534) — depends on `algebra-fact-pauli-decomposition`, `fact:pauli-properties`, `lem:opnorm-orthog-components`
16. `thm:snapping-2-local-hamiltonian-term` (L1570) — depends on `algebra-fact-pauli-decomposition`, `def:gapped-pauli-decomp`, `def:snapping-operator`, `lemma:snapping...`

**Layer 3 — main-theorem helper:**
17. `lemma:double-extra-cheese` (L1803) — depends on `algebra-fact-pauli-decomposition`, `thm:pinch`, `lem:transitivity`, `thm:comm-propagates-down` (+ external Watrous)

**Layer 4 — headline:**
18. `thm:transforming-hamiltonian` (L1601) — depends on `thm:snapping-2-local-hamiltonian-term`, `lem:transitivity-of-almost-commutatitivty`, `thm:comm-propagates-down`, `lem:transitivity-almost`, `lemma:double-extra-cheese`, `def:gapped-pauli-decomp`, `def:snapping-operator`, `def:pinching-operator`

**Layer 5 — applications (fan-out, mutually independent):**
19. `thm:aclh-to-clh-reduction` (L1881) — depends on `thm:transforming-hamiltonian`, `fact:weyl-corollary`
20. `prop:continuity` (L1925) — external (Capel); implement as numerical oracle only
21. `lem:com-ham-fast` (L1959) — external Solovay-Kitaev; folklore factorization
22. `corollary:NP-Containment` (L1896) — depends on `thm:aclh-to-clh-reduction`, `thm:clh-in-np` (external)
23. `thm:gibbs-reduction` (L1935) — depends on `thm:transforming-hamiltonian`, `prop:continuity`
24. `sketch:ham-sim` (L1975) — depends on `thm:transforming-hamiltonian`, `lem:com-ham-fast`, Low-Wiebe (external)

## External dependencies (relied on, not proved)

| external result | cite | gates |
|---|---|---|
| Weyl's inequality | tao2010eigenvalues (`lem:spectral-stab`, L1033) | `fact:weyl-corollary` -> `thm:aclh-to-clh-reduction` (eigenvalue shift turning the operator-norm bound into a ground-energy promise-gap shift) |
| Bravyi-Vyalyi CLH in NP | `thm:clh-in-np` (bravyi2004..., L1186) | `corollary:NP-Containment` (the NP endpoint once rounding yields an exactly commuting CLH instance) |
| KKR QMA-completeness | `thm:kkr` (kkr, L1180) | baseline / contrast only: it is NOT a build dependency. Motivates the corollary (2-LH is QMA-hard even at gamma=O(m^-c), whereas ACLH collapses to NP once gamma >> eps^(1/6)) |
| Capel Gibbs continuity | `prop:continuity` (Capel_2025 Prop 15, L1925) | `thm:gibbs-reduction` (trace-norm continuity of the Gibbs state under the rounding perturbation) |
| Solovay-Kitaev / Dawson-Nielsen | dawson2006solovay (L1969) | `lem:com-ham-fast` (gate synthesis of each local commuting exponential) |
| Low-Wiebe interaction-picture sim | low2018hamiltonian Thm 7 (L1975) | `sketch:ham-sim` (the interaction-picture composition with the commuting fast part) |
| Watrous contractivity of positive unital maps | Watrous_2018 Thm 6.12 (L1867) | `lemma:double-extra-cheese` (pinching is operator-norm contractive: \|P_i(sigma)\| <= \|sigma\| = 1) |

## Mermaid graph

```mermaid
graph TD

  %% Rounding Almost Commuting Hamiltonians (Faisal, Natarajan, Poremba; arXiv:2605.26096)
  %% Dependency DAG of labelled results. Edges point dependency -> dependent.
  %% Arrows flow toward thm:transforming-hamiltonian (the headline) and then the applications.
  %% Node ids are mermaid-safe (':' and '-' replaced by '_').

  subgraph Preliminaries["Section 2 - Preliminaries"]
    fact_pauli_properties["fact:pauli-properties / Pauli orthogonality"]
    lem_transitivity_of_almost["lem:transitivity-of-almost-commutatitivty / commutator triangle"]
    fact_sim_diag["fact:sim-diag / simultaneous diag"]
    fact_op_norm_ptrace["fact:op-norm-ptrace / ptrace norm bound"]
    fact_weyl_corollary["fact:weyl-corollary / min-eig stability"]
    defn_k_LH["defn:k-LH / 2-LH problem"]
    def_CLH["gamma-2-CLH / commuting LH"]
    def_ACLH["(gamma,eps)-2-ACLH / almost-commuting LH"]
  end

  subgraph Qubit["Section 3 - Qubit toolbox"]
    def_pinching_operator["def:pinching-operator / pinch P_A"]
    thm_pinch["thm:pinch / pinching bound (exact)"]
    def_snapping_operator["def:snapping-operator / snap to lambda_max I"]
    lemma_snapping["lemma:snapping... / snapping bound (exact)"]
    lem_transitivity["lem:transitivity / gapped transitivity"]
    lem_transitivity_almost["lem:transitivity-almost / robust transitivity"]
  end

  subgraph LocalGlobal["Section 4 - Local-to-global"]
    algebra_fact_pauli_decomp["algebra-fact-pauli-decomposition / local Pauli decomp"]
    def_gapped_pauli_decomp["def:gapped-pauli-decomp / (s,eta)-gapped"]
    lem_opnorm_orthog["lem:opnorm-orthog-components / orthog norm lower bound"]
    thm_comm_propagates_down["thm:comm-propagates-down / commutation propagates"]
    thm_snapping_2local["thm:snapping-2-local-hamiltonian-term / 2-local -> 1-local"]
  end

  subgraph MainThm["Section 5 - Main theorem"]
    lemma_double_extra_cheese["lemma:double-extra-cheese / multi-qubit pinching"]
    thm_transforming_hamiltonian["thm:transforming-hamiltonian / MAIN rounding 216 eps^1/6"]
  end

  subgraph Applications["Section 6 - Applications"]
    thm_aclh_to_clh["thm:aclh-to-clh-reduction / ACLH -> CLH"]
    corollary_NP_Containment["corollary:NP-Containment / ACLH in NP"]
    prop_continuity["prop:continuity / Gibbs continuity"]
    thm_gibbs_reduction["thm:gibbs-reduction / Gibbs reduction"]
    lem_com_ham_fast["lem:com-ham-fast / fast commuting sim"]
    sketch_ham_sim["sketch:ham-sim / interaction-picture sim"]
  end

  subgraph External["External / cited (not proved here)"]
    ext_weyl["Weyl ineq (lem:spectral-stab) [ext]"]
    ext_bravyi["thm:clh-in-np / Bravyi-Vyalyi [ext]"]
    ext_kkr["thm:kkr / 2-LH QMA-complete [ext baseline]"]
    ext_capel["Capel 2025 Prop 15 [ext]"]
    ext_sk["Solovay-Kitaev / Dawson-Nielsen [ext]"]
    ext_lowwiebe["Low-Wiebe Thm 7 [ext]"]
    ext_watrous["Watrous Thm 6.12 (pinch contractive) [ext]"]
  end

  %% --- Preliminaries internal / definitions ---
  fact_pauli_properties --> algebra_fact_pauli_decomp
  fact_pauli_properties --> thm_comm_propagates_down
  fact_op_norm_ptrace --> lem_opnorm_orthog
  ext_weyl --> fact_weyl_corollary
  defn_k_LH --> def_CLH
  defn_k_LH --> def_ACLH

  %% --- Qubit toolbox ---
  def_pinching_operator --> thm_pinch
  thm_pinch --> lem_transitivity_almost
  thm_pinch --> lemma_double_extra_cheese
  def_snapping_operator --> lemma_snapping
  fact_sim_diag --> lem_transitivity
  lem_transitivity --> lem_transitivity_almost
  lem_transitivity --> lemma_double_extra_cheese
  lem_transitivity_of_almost --> lem_transitivity_almost
  lem_transitivity_almost --> thm_transforming_hamiltonian

  %% --- Local-to-global ---
  algebra_fact_pauli_decomp --> def_gapped_pauli_decomp
  algebra_fact_pauli_decomp --> thm_comm_propagates_down
  algebra_fact_pauli_decomp --> thm_snapping_2local
  algebra_fact_pauli_decomp --> lemma_double_extra_cheese
  lem_opnorm_orthog --> thm_comm_propagates_down
  def_gapped_pauli_decomp --> thm_snapping_2local
  def_gapped_pauli_decomp --> thm_transforming_hamiltonian
  def_snapping_operator --> thm_snapping_2local
  lemma_snapping --> thm_snapping_2local
  thm_comm_propagates_down --> lemma_double_extra_cheese
  thm_comm_propagates_down --> thm_transforming_hamiltonian
  thm_snapping_2local --> thm_transforming_hamiltonian

  %% --- Main theorem ---
  def_snapping_operator --> thm_transforming_hamiltonian
  def_pinching_operator --> thm_transforming_hamiltonian
  lem_transitivity_of_almost --> thm_transforming_hamiltonian
  lemma_double_extra_cheese --> thm_transforming_hamiltonian
  ext_watrous --> lemma_double_extra_cheese

  %% --- Applications ---
  thm_transforming_hamiltonian --> thm_aclh_to_clh
  fact_weyl_corollary --> thm_aclh_to_clh
  def_ACLH --> thm_aclh_to_clh
  def_CLH --> thm_aclh_to_clh
  thm_aclh_to_clh --> corollary_NP_Containment
  ext_bravyi --> corollary_NP_Containment
  thm_transforming_hamiltonian --> thm_gibbs_reduction
  prop_continuity --> thm_gibbs_reduction
  ext_capel --> prop_continuity
  ext_sk --> lem_com_ham_fast
  thm_transforming_hamiltonian --> sketch_ham_sim
  lem_com_ham_fast --> sketch_ham_sim
  ext_lowwiebe --> sketch_ham_sim

  %% --- Context (baseline, not a build dependency) ---
  defn_k_LH -.context.-> ext_kkr
  ext_kkr -.contrast.-> corollary_NP_Containment

  %% --- Styling ---
  classDef external fill:#eee,stroke:#999,stroke-dasharray:5 3,color:#333;
  classDef headline fill:#ffd54f,stroke:#c79100,stroke-width:3px,color:#000;
  classDef definition fill:#e1f5fe,stroke:#0288d1,color:#000;
  classDef keylemma fill:#c8e6c9,stroke:#2e7d32,stroke-width:2px,color:#000;

  class ext_weyl,ext_bravyi,ext_kkr,ext_capel,ext_sk,ext_lowwiebe,ext_watrous external;
  class thm_transforming_hamiltonian headline;
  class def_pinching_operator,def_snapping_operator,def_gapped_pauli_decomp,defn_k_LH,def_CLH,def_ACLH definition;
  class thm_pinch,lemma_snapping,lem_transitivity_almost,algebra_fact_pauli_decomp,thm_comm_propagates_down,lemma_double_extra_cheese keylemma;
```

## Edge corrections versus shard extraction

See the closing notes in the synthesis output; the substantive corrections are:
dropping the spurious `def:pinching-operator <- fact:pauli-properties` edge (the
definition uses only the standard 2x2 spectral theorem, verified at L1207-1217),
and demoting `thm:kkr -> corollary:NP-Containment` and the `InformalContainment`
forward-references from build edges to context/formalization annotations.
