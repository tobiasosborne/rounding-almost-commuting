# How-to guides

Task-oriented recipes. Each answers a single "how do I…" question and links to the
underlying result. For the conceptual background, see the
[Explanation](../explanation/index.md) section; for learning-oriented
walkthroughs, see [Tutorials](../tutorials/index.md).

Every recipe's code block is **executed** against `librac.so` when the
documentation is built.

| Recipe | The result it uses | Paper anchor |
|---|---|---|
| [Pinch a term into a gapped pivot](pinch.md) | exact pinching identity | `thm:pinch`, `main.tex:1221` |
| [Snap a near-degenerate term](snap.md) | exact snapping identity | `lemma:snapping…`, `main.tex:1326` |
| [Decide gapped vs degenerate](gap_or_snap.md) | the ``\Delta \gtrless \eta`` decision | `main.tex:528` |
| [Round a 2-local Hamiltonian](round.md) | the headline algorithm | `thm:transforming-hamiltonian`, `main.tex:1601` |
| [Certify the per-term bound](certify_bound.md) | the arb-path certificate | `eq:overall-rounding-term-error`, `main.tex:1619` |
| [Check exact commutation](check_commutation.md) | the exact-commutation oracle | `eq:exact-commutation`, `main.tex:1615` |
| [Use the NP-containment check](np_containment.md) | ``\gamma' = \gamma - 432\varepsilon^{1/6}`` | `corollary:NP-Containment`, `main.tex:1896` |
