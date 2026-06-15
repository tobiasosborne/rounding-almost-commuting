# CLAUDE.md — rounding-almost-commuting

> This file is the authoritative instruction set for this repository. Read it
> top to bottom at the start of every session and after any context
> compression. The rules drift out of working memory faster than you think;
> that is why they are numbered. Its methodology is inherited from the sibling
> project `../almost-idempotent-channels` (the "ground-truth-before-code,
> cite-everything, cross-checks-over-unit-tests" house style); read that repo's
> `CLAUDE.md` once for the fuller rationale.

## What this is

A faithful, tested realization of the results in:

> Islam Faisal, Anand Natarajan, Alexander Poremba, *Rounding Almost Commuting
> Hamiltonians*, [`arXiv:2605.26096`](https://arxiv.org/abs/2605.26096)
> (e-print dated May 2026).

The paper gives a **deterministic, locality-preserving, linear-time classical
algorithm** that takes a 2-local qubit Hamiltonian $H=\sum_{I}h_I$ whose terms
pairwise $\eps$-almost commute ($\|[h_I,h_J]\|\le\eps$) and outputs a nearby
**exactly commuting** 2-local qubit Hamiltonian $\hat H=\sum_I\hat h_I$ with
per-term error $\|\hat h_I-h_I\|\le 216\,\eps^{1/6}$ and total error
$\|\hat H-H\|\le 216\,m\,\eps^{1/6}$ (`main.tex:1601`,
`thm:transforming-hamiltonian`). Consequences: the $\eps$-almost commuting
2-local qubit LH problem is in $\NP$ when the relative gap
$\gamma\gg\eps^{1/6}$ (`corollary:NP-Containment`); plus applications to Gibbs
sampling and Hamiltonian simulation.

Unlike the sibling (whose paper is full of non-explicit existence proofs that we
must *constructivize*), **this paper's main theorem is already a constructive,
finite, terminating algorithm built from elementary $2\times2$ Hermitian linear
algebra** (eigendecomposition, spectral gaps, projector pinching, snapping to
$\lambda_{\max}I$, Pauli-coefficient extraction). Our value-add is therefore
**not** constructivization but: (i) a clean, literate implementation of the
algorithm and every supporting lemma; (ii) **numerical certification of every
error bound the paper proves** — each lemma's inequality becomes a test
asserted on random and adversarial inputs; (iii) end-to-end verification that
the rounded Hamiltonian commutes exactly and meets the $O(m\eps^{1/6})$ bound,
checked against the paper's two worked triangle examples as ground truth.

## THE MANDATE — one tested, bound-certified routine per result

For **every** labelled result in the paper, produce:

1. **A faithful statement** anchored to the `paper/src/main.tex` line, with the
   exact hypotheses and the exact inequality/constant (no rounding "216" to
   "O(1)", no dropping the $\eps/\xi$ tail).
2. **The algorithmic realization** — the explicit finite procedure and the
   numerical primitive it reduces to (`zheev`-style $2\times2$ Hermitian
   eigendecomposition, spectral gap $\Delta=|\lambda_1-\lambda_2|$, pinch
   $=\Pi X\Pi+(I-\Pi)X(I-\Pi)$, snap $=\lambda_{\max}I$, Pauli coefficient
   $A^{(\alpha)}=\tfrac12\Tr_r[(I\otimes\sigma^{(\alpha)})h]$).
3. **The bound as the correctness spec** — the inequality the test asserts.
   `thm:pinch` and the snapping lemma are *equalities*, the cleanest oracles in
   the paper; the transitivity and propagation lemmas are inequalities to
   certify at the hypothesis boundary.
4. **Cross-checks / oracles** — the $\eps=0$ reduction (exact commutation, zero
   rounding), the two worked triangle examples (`main.tex:748`, `main.tex:483`),
   round-trip / idempotency of pinching, and the post-rounding
   $[\hat h_I,\hat h_J]=0$ check.

A handful of cited ingredients are **external** (we rely on them, we do not
reprove them): Weyl's inequality (`lem:spectral-stab`), Bravyi–Vyalyi
CLH$\in\NP$ (`thm:clh-in-np`), the KKR QMA-completeness baseline, Capel's Gibbs
continuity (`prop:continuity`), Solovay–Kitaev/Dawson–Nielsen, and Low–Wiebe
interaction-picture simulation. Mark these clearly; they bound what is in scope.

## Read order

For any task, in order. Refuse to add code or math content before steps 1–2.

0. `HANDOFF.md` — current state, what's built, what's next. Read first when resuming.
1. This file (`CLAUDE.md`).
2. `paper/src/main.tex` — the verbatim arXiv source. **Canonical ground truth.**
   When notes, memory, or a shard disagree with it, the `.tex` wins.
3. The relevant shard under `paper/shards/` — the per-region map (statement +
   proof + algorithmic realization + dependencies + cross-checks).
4. `paper/DEPENDENCY_GRAPH.md` — the DAG of results and the implementation build
   order (leaves first).
5. `paper/FINDINGS.md` — the living log of paper issues: `.tex` typos / notation
   slips, load-bearing subtleties, suspected constant errors, open questions.
   Skim before touching a new region; **append to it** when you find a new one,
   and cite `paper/FINDINGS.md §Xn` from the source comment where it bites.

If a claim in code is not anchored to a `paper/src/main.tex` line number, it is
undocumented; fix that before changing the code.

## The Laws (unconditional)

**Law 1 — Ground truth before code.** Every implementation decision cites the
`.tex` line it implements, with a verbatim copy of the equation/statement in a
source comment. No paraphrasing the construction from memory. The paper is on
disk — open it.

**Law 2 — Reuse before reinvention.** Do not reinvent numerical linear algebra.
Double path: **LAPACK** (`zheev` for the $2\times2$/$4\times4$ Hermitian spectral
decompositions; a closed-form $2\times2$ Hermitian eigendecomposition is exact up
to rounding — prefer it, validated against `zheev`). Arb path: **FLINT/arb**
(`acb_mat_*`, certified eigenvalue enclosures) for the certified balls. The user
picked FLINT for certified arbitrary precision; wrap it, do not reimplement or
"modernize" it.

**Law 3 — The bound is the spec.** The artifact is a finite algorithm meeting
the paper's stated inequality, tested against it. Record, per result, the
paper's proof technique and the inequality the test asserts.

**Law 4 — Audition, don't presume.** Algorithm/representation choices (closed-form
vs library eigensolver; how to decide the gapped/degenerate threshold under
finite precision; data layout for Pauli decompositions) are candidates
auditioned via red-green TDD against correctness AND the error bounds, then
selected on evidence. Keep a Pareto frontier when no candidate dominates.

## The Rules (numbered, non-negotiable)

0. **Laws 1–3 apply.** Always.
1. **Cite everything.** Every routine cites `(a)` the `.tex` line and `(b)` the
   verbatim equation/statement.
2. **Skepticism.** Be skeptical of your own assumptions, subagent output,
   previous-session claims, the existing tests, and the paper itself (LaTeX
   typos happen — this paper has several; off-by-one constants happen). Verify
   against the `.tex`.
3. **All bugs are deep.** No bandaids. A constant tuned to pass one example but
   wrong on the triangle Hamiltonian, or a gap test that misclassifies a matrix
   whose $\Delta$ sits right at $\eta$, is a future incident. Find the root cause.
4. **Fail fast, fail loud.** `assert` invariants (Hermiticity, unit norm
   $\|h_I\|\le1$, $\eps\le1$, the gap precondition for pinching). Never silently
   return. A pinch by an operator whose gap is numerically zero is a loud error,
   not a divide-by-near-zero.
5. **"Runs without errors" is NOT a passing test.** Every test asserts an
   invariant against a known value or bound: the paper's inequality holds; two
   independent routines agree; an exact special case reproduces a closed form;
   the rounded terms commute to tolerance.
6. **Cross-checks > unit tests.** The strongest tests here:
   - the **two worked triangle examples** (`main.tex:483`, `main.tex:748`) as
     end-to-end ground truth (the second gives explicit $\hat h_{ij}$);
   - **bound certification:** for random/adversarial almost-commuting inputs at
     the hypothesis boundary, the output provably satisfies the theorem's
     inequality, and the empirical constant does **not** exceed the paper's;
   - **exact-commuting oracle:** when $\eps=0$ the algorithm must leave already
     commuting terms essentially unchanged and output exactly commuting terms.
   Add the cross-check **before** the code.
7. **TDD.** RED → GREEN → refactor, or port-and-verify with mutation testing
   (perturb the impl, confirm the test goes RED, restore). "A test has caught a
   real regression" is the bar, not "the test was committed first."
8. **Get feedback fast.** Run the relevant test after every non-trivial change.
9. **Tiered workflow + reviewer-gating.** Trivial (≤5 LOC): direct. Small (≤30
   LOC): test + code + one reviewer. Core (new result/algorithm, math routine):
   research the `.tex` + shard first; write the cross-check before the code;
   hostile reviewer subagent always.
10. **LOC limit ~200 per source file.** Split when a module approaches it.
11. **Literate programming.** Each source file opens with a docstring: which
    `.tex` result it realizes, the proof technique, the precision argument,
    which defensive checks guard which degeneracy.
12. **No emojis, no marketing.** Read like SQLite / TigerBeetle docs. Concrete
    numbers always ("max term error 2.1e-2 at $\eps=10^{-3}$, bound 216·$\eps^{1/6}$
    = 65", not "very accurate"). No "robust", "blazing fast", "production-grade".
13. **No GitHub CI.** Quality gates run locally. Do not create
    `.github/workflows/`; do not propose "add CI" tasks.
14. **Re-read this file** at session start, after `/clear`, after compaction.

## Domain hallucination-risk callouts

Mistakes that look right but aren't. When you catch yourself about to do one,
stop and re-check the cited `.tex` line.

- **The norm is the operator norm throughout** — not the cb-norm. This paper
  bounds $\|[h_I,h_J]\|$ in operator norm everywhere (`main.tex:993`). (Contrast
  the sibling, which is all cb-norm.) Do not import cb-norm machinery here.
- **Transitivity is a qubit-only miracle and fails for $d\ge3$.** `lem:transitivity`
  (`main.tex:1373`) needs the pivot $B$ to have a *nonzero spectral gap* so its
  eigenbasis is unique; the whole rounding rests on this and on the fact that a
  $2\times2$ Hermitian with small gap is *close to a multiple of identity* (so it
  can be snapped). Neither survives to qutrits — do not "generalize" the
  algorithm to qudits (`main.tex:951`, Discussion).
- **`thm:pinch` is an exact equality:** $\|B-\cP_A(B)\|=\|[B,A]\|/\Delta(A)$
  (`main.tex:1232`), not an inequality. The snapping bound
  $\|B-\mathcal S(B)\|=\Delta(B)$ (`main.tex:1333`) is likewise exact. Use these
  as exact oracles; if your code disagrees, the code is wrong.
- **Pinch lands you in the pivot's eigenbasis, snap removes a qubit.** Pinching
  $\cP_A(B)=\Pi B\Pi+(I-\Pi)B(I-\Pi)$ makes $\cP_A(B)$ commute with $A$ (only).
  Commutation among *different* pinched operators on the same qubit comes from
  **transitivity through the gapped pivot** (`lemma:double-extra-cheese` step 1),
  not from pinching alone. Snapping $A\mapsto\lambda_{\max}(A)I$ makes it commute
  with *everything*.
- **Two distinct small parameters: $\eps$ (commutator) and $\eta$ (gap
  threshold).** The algorithm runs two snapping rounds with $\eta_2=\eps^{1/3}$
  then $\eta_1=\sqrt{\eps+16\eta_2}\le5\eps^{1/6}$, and tracks two commutator
  budgets $\eps_2=\eps$, $\eps_1=\eps+16\eta_2$ (`main.tex:1779`). Keep them
  distinct; never silently identify them.
- **Simplified $\eps^{1/3}$ vs full $\eps^{1/6}$.** The technical-overview sketch
  (`main.tex:707`) assumes every degenerate term snaps all the way to a multiple
  of identity in one round → $O(\eps^{1/3})$. The *real* theorem needs a second
  snapping round for terms that become 1-local → $O(\eps^{1/6})$. The headline
  rate is $\eps^{1/6}$; do not quote $\eps^{1/3}$ as the theorem.
- **The gapped/degenerate decision is a thresholded comparison $\Delta\gtrless\eta$.**
  Right at $\Delta\approx\eta$ this is finite-precision-sensitive; a wrong
  branch changes which arm of "gap or snap" fires. Treat the comparison
  carefully (certified gap if precision is in doubt) — but note the *bound* is
  robust to the choice because both arms are individually bounded.
- **A term can be 2-local, 1-local, or 0-local after snapping.** The bookkeeping
  sets $T_2,T_1,T_0$ / $H^\snp_2,H^\snp_1,H^\snp_0$ (`main.tex:1635`) are
  load-bearing; the per-term error depends on how many snapping rounds it saw
  (0, 4η₂, or 4η₂+4η₁). The `.tex` is sloppy with `$H_1$` vs `$H^\snp_1$`
  (`main.tex:1690`) — see `paper/FINDINGS.md`.

## Paper structure map (canonical line numbers)

`paper/src/main.tex`, 1993 lines, single file. Sections and key labelled results:

| § | Title | Lines | Key results (label @ line, proof) |
|---|---|---|---|
| 1 | Introduction + Technical Overview | 161–965 | `InformalTheoremOne`@267, `InformalContainment`@281; gap-or-snap paradigm @528; algorithm sketch @707; worked triangle examples @483, @748 (prose/roadmap) |
| 2 | Preliminaries | 966–1192 | `lem:transitivity-of-almost-commutatitivty`@999 (proved); `fact:sim-diag`@1022; `lem:spectral-stab`@1033 (Weyl, cited); `fact:weyl-corollary`@1042; `fact:op-norm-ptrace`@1055 (proved); `fact:pauli-properties`@1084; defns `defn:k-LH`@1106, CLH@1120, ACLH@1129; KKR thm@1180 (proved, gap-amp); `thm:clh-in-np`@1186 (cited) |
| 3 | Commutativity in qubit world | 1195–1422 | `def:pinching-operator`@1207; **`thm:pinch`@1221** (proved, exact eq); `def:snapping-operator`@1319; **`lemma:snapping-...`@1326** (proved, exact eq); `lem:transitivity`@1373 (proved); **`lem:transitivity-almost`@1406** (proved) |
| 4 | Local-to-global framework | 1424–1596 | **`algebra-fact-pauli-decomposition`@1437** (proved); `def:gapped-pauli-decomp`@1470; `lem:opnorm-orthog-components`@1483 (proved); **`thm:comm-propagates-down`@1534** (proved); `thm:snapping-2-local-hamiltonian-term`@1570 (proved) |
| 5 | Main rounding theorem | 1598–1875 | **`thm:transforming-hamiltonian`@1601** (HEADLINE, proved); **`lemma:double-extra-cheese`@1803** (multi-qubit pinching, proved) |
| 6 | Applications | 1877–1989 | `thm:aclh-to-clh-reduction`@1881 (proved); `corollary:NP-Containment`@1896 (proved); `prop:continuity`@1925 (cited, Capel); Gibbs reduction thm@1935 (proved); `lem:com-ham-fast`@1959 (proved); Ham-sim sketch @1975 |

## File map

```
CLAUDE.md                      # this file
AGENTS.md                      # shell/agent quick reference
HANDOFF.md                     # five-minute orientation (current state)
README.md                      # project overview
paper/
  source.tar.gz                # verbatim arXiv e-print (do not edit)
  src/main.tex                 # canonical ground truth
  src/{crypto,references}.bib  # bibliography
  shards/shard-*.md            # per-region maps (statement+proof+realization)
  DEPENDENCY_GRAPH.md          # result DAG + implementation build order
  FINDINGS.md                  # living log of paper issues
include/rac.h                  # public C API + storage-layout contract
src/                           # C cores, double + arb paths, <=200 LOC each
tests/                         # C cross-checks (double vs arb, bound certification)
julia/RoundingAlmostCommuting.jl/   # Julia package, ccall wrappers, runtests.jl
CMakeLists.txt                 # CMake build (sibling pattern); Makefile forwards to it
```

## Implementation stack (confirmed 2026-06-15: C + FLINT/arb + Julia)

Full mirror of the sibling `../almost-idempotent-channels`. Three layers,
cross-validated against each other:

```
Julia (RoundingAlmostCommuting.jl)    <- ccall surface, high-level API, tests
        │  ccall
        ▼
C cores (src/*.c, include/rac.h)       <- algorithms; two number paths:
        ├── double path  (LAPACK/closed-form 2x2)   fast, the prec=53 anchor
        └── arb path     (FLINT acb/arb)            certified error balls
```

Every nontrivial routine exists (eventually) in **both** number paths; the arb
path at `prec=53` must agree with the double path — the primary cross-check. The
arb path is what *certifies* the paper's bounds (the inequalities of each lemma
and the end-to-end `216 m eps^(1/6)`); the double path keeps the suite fast.

Where precision is load-bearing here: (i) the **gapped/degenerate decision**
`Delta(R_i) >< eta` right at `Delta ≈ eta` — a wrong branch flips "gap or snap"
(though both arms are individually bounded, so the *bound* is robust); (ii)
**pinching** `||B - P_A(B)|| = ||[B,A]||/Delta(A)` when `Delta(A)` is close to the
threshold `eta` (near-singular denominator); (iii) certifying the exact
equalities of `thm:pinch` and the snapping lemma to tight balls. Elsewhere the
bounds are explicit polynomials in `eps`, so the double path suffices and arb is
the certificate.

Do not replace FLINT (sibling Law 2). The arb path is the point.

## Session completion

This repo is **not yet under git or beads.** Do not run `git init` / `bd init`
or push anywhere unless the user asks. When ending a session: update
`HANDOFF.md`, append any new paper issues to `paper/FINDINGS.md`, and leave a
clear next-step. Persistent cross-session knowledge that is non-obvious goes in
the harness memory directory.


<!-- BEGIN BEADS INTEGRATION v:1 profile:minimal hash:ca08a54f -->
## Beads Issue Tracker

This project uses **bd (beads)** for issue tracking. Run `bd prime` to see full workflow context and commands.

### Quick Reference

```bash
bd ready              # Find available work
bd show <id>          # View issue details
bd update <id> --claim  # Claim work
bd close <id>         # Complete work
```

### Rules

- Use `bd` for ALL task tracking — do NOT use TodoWrite, TaskCreate, or markdown TODO lists
- Run `bd prime` for detailed command reference and session close protocol
- Use `bd remember` for persistent knowledge — do NOT use MEMORY.md files

## Session Completion

**When ending a work session**, you MUST complete ALL steps below. Work is NOT complete until `git push` succeeds.

**MANDATORY WORKFLOW:**

1. **File issues for remaining work** - Create issues for anything that needs follow-up
2. **Run quality gates** (if code changed) - Tests, linters, builds
3. **Update issue status** - Close finished work, update in-progress items
4. **PUSH TO REMOTE** - This is MANDATORY:
   ```bash
   git pull --rebase
   bd dolt push
   git push
   git status  # MUST show "up to date with origin"
   ```
5. **Clean up** - Clear stashes, prune remote branches
6. **Verify** - All changes committed AND pushed
7. **Hand off** - Provide context for next session

**CRITICAL RULES:**
- Work is NOT complete until `git push` succeeds
- NEVER stop before pushing - that leaves work stranded locally
- NEVER say "ready to push when you are" - YOU must push
- If push fails, resolve and retry until it succeeds
<!-- END BEADS INTEGRATION -->
