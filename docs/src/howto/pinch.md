# Pinch a term into a gapped pivot

**Goal:** given two ``2\times 2`` Hermitians ``A`` (the pivot) and ``B``, make
``B`` commute with ``A`` by projecting it into ``A``'s eigenbasis, and know the
exact distance moved. The code below is **executed** against `librac.so`.

## The identity (the spec)

For ``A \in \mathrm{Herm}(\mathbb{C}^2)`` with spectral decomposition ``A =
\lambda_{\min}\Pi + \lambda_{\max}(I-\Pi)`` and any ``B \in \mathbb{C}^{2\times
2}``, the pinching operator (`def:pinching-operator`, `main.tex:1207`)

```math
\mathcal{P}_A(B) = \Pi B \Pi + (I-\Pi) B (I-\Pi)
```

satisfies, **exactly** (`thm:pinch`, `main.tex:1221`):

```math
[\mathcal{P}_A(B), A] = 0
\qquad\text{and}\qquad
\|B - \mathcal{P}_A(B)\| = \frac{\|[B,A]\|}{\Delta(A)},
```

where ``\Delta(A) = \lambda_{\max}(A) - \lambda_{\min}(A)`` is the spectral gap.
This is an **equality**, not a bound — the cleanest oracle in the paper.

## The recipe

The bound verb is `pinch(A, B)` — the pivot is the **first** argument:

```@example pinch
using RoundingAlmostCommuting, LinearAlgebra

A = ComplexF64[1 0; 0 -1]   # pivot Z, Δ(A) = 2
B = ComplexF64[0 1; 1 0]    # X

Bhat = pinch(A, B)          # P_A(B)
opnorm(Bhat * A - A * Bhat) # [P_A(B), A] = 0 exactly
```

Read the distance — it equals ``\|[B,A]\| / \Delta(A)`` exactly:

```@example pinch
Δ(M) = (ev = eigvals(Hermitian(M)); ev[2] - ev[1])
opnorm(B - Bhat), opnorm(B*A - A*B) / Δ(A)   # equal — thm:pinch
```

In the gapped case this is ``\le \varepsilon/\eta`` (`main.tex:530`): if the inputs
``\varepsilon``-almost commute (``\|[B,A]\| \le \varepsilon``) and ``\Delta(A) \ge
\eta``, then ``\|B - \mathcal{P}_A(B)\| \le \varepsilon/\eta``.

## The gap precondition is fail-loud

Pinching needs a **gapped** pivot: the ``\lambda_{\min}``-eigenspace projector
``\Pi`` is unique only when ``\Delta(A) > 0`` (`paper/FINDINGS.md §C1`). A
degenerate pivot is a loud `ArgumentError`, not a divide-by-near-zero (Rule 4):

```@example pinch
try
    pinch(Matrix{ComplexF64}(I, 2, 2), B)   # Δ(I) = 0 — degenerate pivot
catch e
    e isa ArgumentError
end
```

## Pitfalls

- **Argument order: `pinch(A, B)` pinches `B` by the pivot `A`.**
- **The threshold and the budget are different.** ``\eta`` is the gap threshold;
  ``\varepsilon`` is the commutator budget. They are distinct — see
  [The two small parameters](../explanation/two_parameters.md).
- **Pinching makes ``\mathcal{P}_A(B)`` commute with ``A`` only.** Mutual
  commutation of *different* pinched terms comes from transitivity through a
  gapped pivot (`lemma:double-extra-cheese`, `main.tex:1803`), not from pinching
  alone.
- **At ``\Delta(A) \approx \eta``** the gap-or-snap branch is finite-precision
  sensitive; certify the gap on the arb path if precision is in doubt. Both arms
  are individually bounded, so the *bound* is robust to the choice — see
  [Decide gapped vs degenerate](gap_or_snap.md).
