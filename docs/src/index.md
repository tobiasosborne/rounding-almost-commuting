# RoundingAlmostCommuting.jl

**A faithful, tested realization of the deterministic, locality-preserving,
linear-time rounding algorithm for almost commuting 2-local qubit Hamiltonians —
with numerical certification of every error bound the paper proves.**

This package implements

> Islam Faisal, Anand Natarajan, Alexander Poremba,
> *Rounding Almost Commuting Hamiltonians*,
> [arXiv:2605.26096](https://arxiv.org/abs/2605.26096) (2026),

as a Julia surface over the `librac` C/arb cores (LAPACK fast path + FLINT/arb
certified path).

## The result in three sentences

Given a 2-local qubit Hamiltonian ``H = \sum_{I} h_I`` whose terms pairwise
``\varepsilon``-almost commute in **operator norm**
(``\|[h_I, h_J]\| \le \varepsilon``, ``\|h_I\| \le 1``, ``0 < \varepsilon \le 1``),
there is a deterministic, locality-preserving, linear-time classical algorithm
that outputs a nearby **exactly commuting** 2-local qubit Hamiltonian
``\hat H = \sum_I \hat h_I``. The output commutes exactly
(``[\hat h_I, \hat h_J] = 0``) and is close term by term
(``\|\hat h_I - h_I\| \le 216\,\varepsilon^{1/6}``) and overall
(``\|\hat H - H\| \le 216\,m\,\varepsilon^{1/6}``)
(`thm:transforming-hamiltonian`, `main.tex:1601`). A direct consequence is that
the ``\varepsilon``-almost-commuting 2-local qubit local-Hamiltonian problem lies
in ``\mathsf{NP}`` when the relative promise gap ``\gamma \gg \varepsilon^{1/6}``
(`corollary:NP-Containment`, `main.tex:1897`).

## The gap-or-snap paradigm

The algorithm is built from elementary ``2\times 2`` Hermitian linear algebra.
Each ``2``-local term is a ``4\times 4`` Hermitian; on each qubit factor the
algorithm extracts a ``2\times 2`` "reduction" and faces a single decision —
**gap or snap** (`main.tex:528`):

| Verb | What it does | The exact identity (the spec) | Paper |
|---|---|---|---|
| **Pinch** ``\mathcal{P}_A(B) = \Pi B \Pi + (I-\Pi) B (I-\Pi)`` | project ``B`` into the eigenbasis of a *gapped* pivot ``A`` | ``[\mathcal{P}_A(B), A] = 0`` and ``\|B - \mathcal{P}_A(B)\| = \dfrac{\|[B,A]\|}{\Delta(A)}`` (EXACT) | `thm:pinch`, `main.tex:1221` |
| **Snap** ``\mathcal{S}(X) = \lambda_{\max}(X)\,I`` | collapse a *near-degenerate* term to a multiple of ``I`` | ``\|X - \mathcal{S}(X)\| = \Delta(X)`` (EXACT) | `lemma:snapping…`, `main.tex:1326` |
| **Transit** | qubit-only transitivity of commutation through a gapped pivot | almost-commutation propagates | `lem:transitivity`, `main.tex:1373`; `lem:transitivity-almost`, `main.tex:1406` |
| **Propagate** | a local commutator bound from the Pauli decomposition | ``\|[h_I, h_J]\|`` controls each Pauli component | `thm:comm-propagates-down`, `main.tex:1534` |

Both arms of the gap-or-snap decision are **individually bounded**, so the
headline ``216\,\varepsilon^{1/6}`` survives whichever branch fires — even when
the spectral gap ``\Delta`` sits right at the threshold ``\eta``. See
[The two small parameters](explanation/two_parameters.md) for ``\varepsilon`` (the
commutator budget) versus ``\eta`` (the gap threshold), which are **distinct**.

!!! warning "Two facts that are easy to get wrong"
    - **The norm is the operator norm throughout** — not the cb-norm
      (`main.tex:993`). (Contrast the sibling `almost-idempotent-channels`,
      which is all cb-norm.)
    - **`thm:pinch` and the snapping lemma are exact equalities**, not
      inequalities — they are the cleanest oracles in the paper. If the code
      disagrees with the equality, the code is wrong.

## Start here

Three routes through the documentation, by what you want:

- **"I want to build and run the package."** →
  [Installation](getting_started/install.md) →
  [Quick start](getting_started/quickstart.md). The C/arb core, the Julia
  package, and the test suite green.
- **"I read the paper and want the algorithm story."** →
  [The mathematics](explanation/math_story.md) →
  [The two small parameters](explanation/two_parameters.md) →
  [The pinch/snap pipeline](tutorials/pipeline.md).
- **"I care whether the numbers are trustworthy."** →
  [Certified arithmetic](explanation/certified_arithmetic.md) (the double vs arb
  cross-check) → [The eps = 0 oracle](tutorials/eps0_oracle.md) (the exact-
  commutation ground truth).

The [How-to guides](howto/index.md) are task-oriented recipes; the
[API reference](reference/api.md) renders every exported docstring; the
[Notation glossary](reference/notation.md) maps every symbol to its paper line.

## Status

The Julia surface is fully bound over the `librac` C/arb core: the value-types
(`RacTerm`, `RacHamiltonian`, `RacRounded`, `CertifiedBracket`), the qubit-toolbox
proof verbs (`pinch`, `snap`, `pauli_decompose`, `pauli_recompose`), the headline
`round_hamiltonian`, the arb-path certifiers (`certify_term_error`,
`certify_commutation`), and the Section-6 application verbs (`aclh_to_clh`,
`in_np`, `gibbs_reduction`, `comham_factorize`, `hamsim_decompose`, …). Every
result of arXiv:2605.26096 is realized as a double/arb-certified C core
(`paper/DEPENDENCY_GRAPH.md`). The tutorials and how-to recipes carry **executed**
examples that call these verbs against `build/librac.so`; the numbers they render
are live output.

## Citation

This is an independent realization of the constructions in:

> Islam Faisal, Anand Natarajan, Alexander Poremba, *Rounding Almost Commuting
> Hamiltonians*, arXiv:2605.26096 (2026).

The paper's authors have no involvement in this package; any errors in the
algorithms or their bounds are ours alone. The certified arithmetic uses
[FLINT/arb](https://flintlib.org/); the fast double path uses LAPACK/LAPACKE. The
package is licensed under the GNU Affero General Public License v3.0. See the
[Bibliography](reference/bibliography.md) for the full reference list.
