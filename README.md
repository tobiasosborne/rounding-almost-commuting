# rounding-almost-commuting

A faithful, tested realization of

> Islam Faisal, Anand Natarajan, Alexander Poremba,
> *Rounding Almost Commuting Hamiltonians*,
> [arXiv:2605.26096](https://arxiv.org/abs/2605.26096).

## The result

Given a 2-local qubit Hamiltonian `H = sum_I h_I` whose terms pairwise
`eps`-almost commute in operator norm (`||[h_I, h_J]|| <= eps`), there is a
**deterministic, locality-preserving, linear-time** classical algorithm that
outputs a nearby **exactly commuting** 2-local qubit Hamiltonian
`Ĥ = sum_I ĥ_I` with

```
||ĥ_I - h_I|| <= 216 eps^(1/6)   (per term),     ||Ĥ - H|| <= 216 m eps^(1/6)   (total).
```

The algorithm is built from elementary 2x2 Hermitian linear algebra — **pinching**
(project a term into a gapped pivot's eigenbasis), **snapping** (replace a
near-degenerate 2x2 Hermitian by `lambda_max * I`), the **qubit-only transitivity**
of commutation, and **propagation** of commutator bounds through local Pauli
decompositions. Consequences: the `eps`-almost-commuting 2-local qubit local
Hamiltonian problem lies in NP when the relative gap `gamma >> eps^(1/6)`, plus
applications to Gibbs sampling and Hamiltonian simulation.

## What this repo is for

The paper's main theorem is already a constructive, terminating algorithm, so the
goal here is **not** to constructivize it but to (i) implement the algorithm and
every supporting lemma as literate, cited code, and (ii) **numerically certify
every error bound the paper proves** — each lemma's inequality becomes a test,
checked on random and adversarial inputs and against the paper's two worked
triangle examples. See `CLAUDE.md` for the working principles (inherited from the
sibling project `../almost-idempotent-channels`).

The implementation language/stack is an open decision (see `CLAUDE.md` →
"Implementation stack"); the paper decomposition below comes first and is
stack-agnostic.

## Layout

```
CLAUDE.md                  authoritative instruction set (Laws, Rules, paper map)
AGENTS.md                  shell/agent quick reference
HANDOFF.md                 current state / next step
paper/
  src/main.tex             canonical ground truth (arXiv source)
  shards/shard-A..F.md     per-region decomposition (statement+proof+realization)
  DEPENDENCY_GRAPH.md      result DAG + implementation build order
  results-dag.mmd          mermaid graph of the result DAG (byproduct artifact)
  FINDINGS.md              living log of paper typos / subtleties / open questions
include/  src/  tests/     implementation (populated once the stack is chosen)
```
