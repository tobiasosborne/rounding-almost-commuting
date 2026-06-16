# Tutorials

Learning-oriented walkthroughs. Each one takes a concrete input through the
rounding machinery and explains what happens and why, anchored to the paper.

The runnable code on these pages is **executed** against `librac.so` when the
documentation is built (`@example` blocks); the numbers rendered are live output.

| Tutorial | What you learn | Paper anchor |
|---|---|---|
| [The pinch/snap pipeline](pipeline.md) | the gap-or-snap decision per term, end to end | `thm:transforming-hamiltonian`, `main.tex:1601` |
| [The eps = 0 oracle](eps0_oracle.md) | already-commuting input returns essentially unchanged and exactly commuting | `eq:exact-commutation`, `main.tex:1615` |
| [The worked triangle](triangle.md) | the paper's two worked triangle examples as end-to-end ground truth | `main.tex:483`, `main.tex:748` |

If you have not built the package yet, start at
[Installation](../getting_started/install.md). For the conceptual background, see
[The mathematics](../explanation/math_story.md).
