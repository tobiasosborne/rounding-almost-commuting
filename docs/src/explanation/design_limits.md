# Design decisions and known limits

After this page you will understand the deliberate boundaries of the algorithm and
this implementation: the qubit-only miracle, the size of the headline constant,
and what is relied upon but not reproved. Each limit is real and has a reason in
the paper.

## The algorithm is qubit-only by design

The whole rounding rests on two facts that are ``2\times 2`` miracles and **fail
for ``d \ge 3``** (`main.tex:951`, Discussion; `CLAUDE.md` callouts):

- **Transitivity needs a gapped pivot.** `lem:transitivity` (`main.tex:1373`)
  needs the pivot ``B`` to have a nonzero spectral gap so its eigenbasis is
  unique. In the qudit case operators can have no gap at all.
- **A small-gap ``2\times 2`` Hermitian is close to a multiple of ``I``.** That is
  what makes snapping cheap (`lemma:snapping…`, `main.tex:1326`). It does not
  survive to qutrits: a qudit can have no gap and still not be close to a multiple
  of ``I`` (`main.tex:537`).

So the implementation does **not** generalize the algorithm to qudits. The
value-types store ``4\times 4`` (two-qubit) terms; there is no ``d``-dimensional
path.

## The headline constant 216 is large for ``\varepsilon`` near 1

The bound ``\|\hat h_I - h_I\| \le 216\,\varepsilon^{1/6}`` is only meaningful when
``\varepsilon`` is small. At ``\varepsilon = 10^{-3}`` it is ``216 \cdot
(10^{-3})^{1/6} \approx 68.3`` — far above the unit-norm scale of the terms — yet
the *realized* per-term error is much smaller. The bound is the correctness spec, not
the typical value. The constant is not rounded or softened to ``O(1)`` anywhere in
this project (`CLAUDE.md`, the mandate): 216 stays 216, ``\varepsilon^{1/6}`` stays
``\varepsilon^{1/6}``, and the ``\varepsilon`` tails are not dropped.

The NP-containment reduction **doubles** the constant to ``432`` in the relative
promise gap ``\gamma`` (`corollary:NP-Containment`, `main.tex:1897`;
`paper/FINDINGS.md`); this is a real factor, not a typo.

## Relied upon but not reproved (external ingredients)

These are cited and used, not reproved (`CLAUDE.md`, "external"):

| Ingredient | Used for | Paper |
|---|---|---|
| Weyl's inequality | spectral stability | `lem:spectral-stab`, `main.tex:1033` |
| Bravyi–Vyalyi CLH ``\in \mathsf{NP}`` | the NP containment | `thm:clh-in-np`, `main.tex:1186` |
| KKR QMA-completeness baseline | the LH-problem framing | `main.tex:1180` |
| Capel's Gibbs continuity | the Gibbs-sampling reduction | `prop:continuity`, `main.tex:1925` |
| Solovay–Kitaev / Dawson–Nielsen | gate-set compilation | Applications |
| Low–Wiebe interaction-picture simulation | Hamiltonian-simulation sketch | `main.tex:1975` |

## This implementation: scope of the value-add

The paper's main theorem is already a constructive, finite, terminating algorithm.
So the value-add here is **not** constructivization (unlike the sibling) but: a
literate, cited implementation of the algorithm and every supporting lemma;
**numerical certification of every error bound the paper proves**; and end-to-end
verification that the rounded Hamiltonian commutes exactly and meets the
``216\,m\,\varepsilon^{1/6}`` bound, checked against the two worked triangle
examples (`main.tex:483`, `main.tex:748`).

## Implementation status

The Julia surface is fully bound over the `librac` C/arb core: the value-types, the
qubit-toolbox proof verbs (`pinch`, `snap`, `pauli_decompose`, `pauli_recompose`),
the headline `round_hamiltonian`, the arb-path certifiers, and the Section-6
application verbs. Every labelled result of arXiv:2605.26096 is realized as a
double/arb-certified C core. The tutorials and how-to recipes carry **executed**
examples that call these verbs against `build/librac.so`.

The application cores assemble the full ``2^n`` Hermitian for the
``\lambda_{\min}`` / Gibbs / unitary cross-checks, so they are capped at ``n \le
4`` (`rac_aclh.h:101`); the rounding pipeline itself is local and has no such cap.

## See also

- [The mathematics](math_story.md) — the result chain.
- [The two small parameters](two_parameters.md) — ``\varepsilon`` vs ``\eta``.
- [Architecture: C + FLINT + Julia](architecture.md) — the stack.
