# Explanation

Understanding-oriented pages: the mathematics behind the algorithm, why the
numbers are trustworthy, and the design decisions and their limits. For
task-oriented recipes see [How-to guides](../howto/index.md); for walkthroughs see
[Tutorials](../tutorials/index.md).

| Page | What it explains |
|---|---|
| [The mathematics](math_story.md) | the paper results the algorithm realizes, with `main.tex` anchors |
| [Certified arithmetic](certified_arithmetic.md) | the double vs arb cross-check and what a `CertifiedBracket` proves |
| [The two small parameters](two_parameters.md) | ``\varepsilon`` (commutator budget) vs ``\eta`` (gap threshold), and ``\varepsilon^{1/6}`` vs ``\varepsilon^{1/3}`` |
| [Architecture: C + FLINT + Julia](architecture.md) | the three-layer software stack and why it is not pure Julia |
| [Design decisions and known limits](design_limits.md) | the qubit-only miracle, the bound's size, and what is out of scope |
| [CM comparison: round vs PT vs exact](cm_comparison.md) | the condensed-matter study: 1D TFIM, 2D near-CLH, partition functions; certified-vs-empirical gaps |

The canonical ground truth is the paper source `paper/src/main.tex`
(arXiv:2605.26096); every nontrivial claim on these pages is anchored to a line
of it, and subtleties are cited to `paper/FINDINGS.md`.
