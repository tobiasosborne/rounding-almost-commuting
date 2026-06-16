# The mathematics

This page explains *what* the package computes and *why*, following

> Islam Faisal, Anand Natarajan, Alexander Poremba, *Rounding Almost Commuting
> Hamiltonians*, [arXiv:2605.26096](https://arxiv.org/abs/2605.26096) (2026).

After reading it you will understand the chain of results the rounding algorithm
walks, from the elementary ``2\times 2`` pinching/snapping identities up to the
headline ``216\,m\,\varepsilon^{1/6}`` theorem. Every nontrivial claim is anchored
to a line of `paper/src/main.tex`; subtleties are cited to `paper/FINDINGS.md`.

!!! warning "The norm is the operator norm throughout"
    Every commutator bound and every distance on these pages is in the operator
    norm (`main.tex:993`). This is unlike the sibling `almost-idempotent-channels`
    (all cb-norm); do not import cb-norm machinery here.

## The problem

A 2-local qubit Hamiltonian ``H = \sum_I h_I`` with each ``h_I`` Hermitian on at
most two qubits, ``\|h_I\| \le 1``, whose terms pairwise ``\varepsilon``-almost
commute, ``\|[h_I, h_J]\| \le \varepsilon`` (`def:k-LH`, `main.tex:1106`;
`thm:transforming-hamiltonian` hypotheses, `main.tex:1605`). We want a nearby
*exactly* commuting 2-local qubit Hamiltonian.

## The five-stage chain

| Stage | Object / result | Paper |
|---|---|---|
| Leaves | Pauli orthogonality, the commutator triangle inequality, the partial-trace norm bound, Weyl's corollary | `algebra-fact-pauli-decomposition`, `main.tex:1437`; `lem:transitivity-of-almost-commutatitivty`, `main.tex:999`; `fact:op-norm-ptrace`, `main.tex:1055`; `fact:weyl-corollary`, `main.tex:1042` |
| Qubit toolbox | pinching (exact eq), snapping (exact eq), qubit-only transitivity | `thm:pinch`, `main.tex:1221`; `lemma:snapping…`, `main.tex:1326`; `lem:transitivity`, `main.tex:1373`; `lem:transitivity-almost`, `main.tex:1406` |
| Local-to-global | local Pauli decomposition → commutator propagates down → snap 2-local to 1-local | `def:gapped-pauli-decomp`, `main.tex:1470`; `thm:comm-propagates-down`, `main.tex:1534`; `thm:snapping-2-local-hamiltonian-term`, `main.tex:1570` |
| Multi-qubit pinch | pinch every qubit by its pivot; transitivity gives mutual commutation | `lemma:double-extra-cheese`, `main.tex:1803` |
| Headline | the rounding theorem | `thm:transforming-hamiltonian`, `main.tex:1601` |
| Applications | NP containment, Gibbs reduction, Hamiltonian-simulation sketch | `corollary:NP-Containment`, `main.tex:1897`; `thm:aclh-to-clh-reduction`, `main.tex:1881`; `lem:com-ham-fast`, `main.tex:1959` |

## The two exact identities (the oracles)

These two equalities are the cleanest ground truth in the paper; if the code
disagrees, the code is wrong (`paper/FINDINGS.md §A2`).

**Pinching** (`thm:pinch`, `main.tex:1221`). For ``A \in
\mathrm{Herm}(\mathbb{C}^2)`` and any ``B``:

```math
[\mathcal{P}_A(B), A] = 0, \qquad
\|B - \mathcal{P}_A(B)\| = \frac{\|[B,A]\|}{\Delta(A)}.
```

**Snapping** (`lemma:snapping…`, `main.tex:1326`). For any ``X \in
\mathrm{Herm}(\mathbb{C}^2)``:

```math
\|X - \mathcal{S}(X)\| = \Delta(X), \qquad \mathcal{S}(X) = \lambda_{\max}(X)\,I.
```

## Why the headline rate is ``\varepsilon^{1/6}``

The technical-overview sketch (`main.tex:707`) snaps every degenerate term all the
way to a multiple of ``I`` in one round, reaching ``O(\varepsilon^{1/3})`` *only*
under that simplifying assumption (`paper/FINDINGS.md §A1`). The real theorem
needs a **second snapping round** for terms that become 1-local, with two
thresholds (`main.tex:1779`):

```math
\eta_2 = \varepsilon^{1/3}, \qquad
\eta_1 = \sqrt{\varepsilon + 16\,\eta_2} \le 5\,\varepsilon^{1/6},
```

and two commutator budgets ``\varepsilon_2 = \varepsilon``, ``\varepsilon_1 =
\varepsilon + 16\,\eta_2``. The triangle inequality adds the two distances to
``192\,\varepsilon^{1/6} + 4\eta_2 + 4\eta_1 \le 216\,\varepsilon^{1/6}``
(`main.tex:1796`). The headline rate is ``\varepsilon^{1/6}``; ``\varepsilon^{1/3}``
is the overview sketch, not the theorem.

## The applications in one breath

Rounding an almost-commuting LH to a commuting LH, plus Bravyi–Vyalyi
CLH ``\in \mathsf{NP}`` (`thm:clh-in-np`, `main.tex:1186`, cited), gives NP
containment when ``\gamma \gg \varepsilon^{1/6}`` — and the NP-reduction promise
gap doubles the constant to ``432`` (`corollary:NP-Containment`, `main.tex:1897`;
`paper/FINDINGS.md`). With Capel's Gibbs-state continuity (`prop:continuity`,
`main.tex:1925`, cited) the rounded Hamiltonian gives a Gibbs-sampling reduction;
a commuting Hamiltonian admits ``\log t`` Trotter simulation (`lem:com-ham-fast`,
`main.tex:1959`).

## See also

- [The two small parameters](two_parameters.md) — ``\varepsilon`` vs ``\eta`` in
  depth.
- [The pinch/snap pipeline](../tutorials/pipeline.md) — the chain made executable.
- [Notation glossary](../reference/notation.md) — every symbol to its paper line.
