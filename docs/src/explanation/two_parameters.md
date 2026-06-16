# The two small parameters

After this page you will keep ``\varepsilon`` and ``\eta`` distinct, and know why
the headline rate is ``\varepsilon^{1/6}`` and not ``\varepsilon^{1/3}``. Both are
easy to conflate and the conflation is a bug.

## ``\varepsilon`` is the commutator budget; ``\eta`` is the gap threshold

| Parameter | What it is | Where it enters |
|---|---|---|
| ``\varepsilon`` | the **commutator budget**: ``\|[h_I, h_J]\| \le \varepsilon``, ``0 < \varepsilon \le 1`` | the input promise (`thm:transforming-hamiltonian`, `main.tex:1605`) |
| ``\eta`` | the **gap threshold**: the algorithm pinches when ``\Delta \ge \eta`` and snaps when ``\Delta < \eta`` | the gap-or-snap decision (`main.tex:528`) |

They are not the same number and are never silently identified. ``\varepsilon`` is
given by the input; ``\eta`` is chosen by the algorithm as a function of
``\varepsilon``.

## Two snapping rounds, two thresholds, two budgets

The full theorem runs **two** snapping stages, with the index counting down
(`main.tex:1635`, `main.tex:1779`):

```math
\begin{aligned}
\text{stage 2 (2-local terms): } & \quad \eta_2 = \varepsilon^{1/3}, &
\varepsilon_2 = \varepsilon, \\
\text{stage 1 (terms now 1-local): } & \quad \eta_1 = \sqrt{\varepsilon_1} =
\sqrt{\varepsilon + 16\,\eta_2} \le 5\,\varepsilon^{1/6}, &
\varepsilon_1 = \varepsilon + 16\,\eta_2 = \varepsilon + 16\,\varepsilon^{1/3}.
\end{aligned}
```

The bookkeeping sets ``T_2, T_1, T_0`` (and ``H^{\mathrm{snp}}_2,
H^{\mathrm{snp}}_1, H^{\mathrm{snp}}_0``) track whether a term is 2-, 1-, or
0-local after snapping (`main.tex:1635`). A term's per-term error depends on how
many snapping rounds it saw — 0, ``4\eta_2``, or ``4\eta_2 + 4\eta_1``. This
bookkeeping is load-bearing; the `.tex` is sloppy with ``H_1`` vs
``H^{\mathrm{snp}}_1`` at `main.tex:1690` (`paper/FINDINGS.md`).

## ``\varepsilon^{1/6}`` vs ``\varepsilon^{1/3}``

The technical-overview sketch (`main.tex:707`) reaches ``O(\varepsilon^{1/3})``
*only* under the explicit simplifying assumption that every non-gapped term snaps
all the way to a multiple of ``I`` in one round (`main.tex:717`;
`paper/FINDINGS.md §A1`). The real algorithm needs the second snapping round, so
the headline rate is ``\varepsilon^{1/6}``, constant 216
(`thm:transforming-hamiltonian`, `main.tex:1601`). The two distances add by the
triangle inequality (`main.tex:1796`):

```math
\|\hat h_{i,j} - h_{i,j}\|
\le 192\,\varepsilon^{1/6} + 4\eta_2 + 4\eta_1
\le 192\,\varepsilon^{1/6} + 4\,\varepsilon^{1/3} + 20\,\varepsilon^{1/6}
\le 216\,\varepsilon^{1/6}.
```

Do not quote ``\varepsilon^{1/3}`` as the theorem. The figure plots the three
schedule components (``192\,\varepsilon^{1/6}``, ``4\eta_2``, ``4\eta_1``) and
their ``216\,\varepsilon^{1/6}`` sum against the simplified single-round
``\varepsilon^{1/3}`` rate. Because ``\varepsilon^{1/6} > \varepsilon^{1/3}`` for
``\varepsilon < 1``, the ``\varepsilon^{1/6}`` terms dominate — the *second*
snapping round, not the first, sets the rate:

![The headline 216 ε^{1/6} rate (two snapping rounds) and its 192 ε^{1/6} + 4 η_2 + 4 η_1 decomposition, contrasted with the simplified one-round ε^{1/3} sketch; ε^{1/6} dominates ε^{1/3} for ε < 1 (main.tex:1796 vs main.tex:707)](../assets/two_rates.png)

Regenerate it with `julia --project=docs/plots docs/plots/two_rates.jl`.

## The decision is finite-precision sensitive at ``\Delta \approx \eta``

Right at ``\Delta(R_i) \approx \eta`` the gapped/degenerate comparison is
precision-sensitive: a wrong branch flips "gap or snap". This is why the certified
gap (arb path) matters at the boundary — but note the **bound is robust to the
choice** because both arms are individually bounded. See
[Certified arithmetic](certified_arithmetic.md).

## See also

- [The mathematics](math_story.md) — the full result chain.
- [Snap a near-degenerate term](../howto/snap.md) and
  [Pinch a term into a gapped pivot](../howto/pinch.md) — the two arms.
