# Condensed-matter comparison: rounding vs perturbation theory vs exact

> Research-notes copy. The rendered, navigable version is the docs-site page
> `docs/src/explanation/cm_comparison.md` (linked from `docs/make.jl`); this file
> is the canonical `docs/research/` memo with figure paths into `docs/src/assets/`.

This page is the capstone of the condensed-matter comparison study (beads epic
`rac-gf8`). It puts the rounding algorithm of arXiv:2605.26096
(`thm:transforming-hamiltonian`, `main.tex:1601`) next to two reference methods —
perturbation theory and exact (free-fermion / exact-diagonalisation) results — on
three concrete lattice problems: the 1D transverse-field Ising model (TFIM) near
its ferromagnetic point, the 2D transverse-field Ising model framed as a
near-commuting Hamiltonian, and partition functions of near-commuting chains.

The honest summary up front: **the algorithm's *output* is correct and useful — it
returns an exactly-commuting, classically-solvable Hamiltonian in linear time — but
the certified per-term envelope ``216\,\varepsilon^{1/6}`` is a worst-case
guarantee that is *vacuous* for every physically relevant coupling in these
models.** The empirical error is orders of magnitude below the bound. We foreground
the measured numbers and treat the certified bound as the loose envelope it is. A
tighter, problem-specific bound — the elementary 1-Lipschitz fact (free energy is
1-Lipschitz in operator norm via Weyl + monotonicity; cf. Peierls-Bogoliubov),
``|\Delta f| \le \|H-\hat H\|/n`` — tracks the true error where the paper's general
envelope does not.

The canonical numbers below are reproduced from the study's results files
(`docs/research/data/obj*.md`) and the verified scoping (`.cmx_scope.json`). Every
quantitative claim cites its source.

## Objective 1 — 1D TFIM near the ferromagnetic point

**Model.** Periodic chain, ``H = -J\sum_i Z_i Z_{i+1} - h\sum_i X_i`` (`eq:ising`,
`main.tex:185`), ``g := h/J``. The rounding library is 2-local, so each site's
field is split equally onto its two incident bonds; the bond term is ``b = -J(Z
\otimes Z) - \tfrac{h}{2}(X\otimes I + I\otimes X)``, a ``4\times4`` Hermitian with
``\|b\| = \sqrt{J^2+h^2}`` exactly. The whole Hamiltonian is rescaled by ``s =
1/\sqrt{J^2+h^2}`` to satisfy ``\|h_I\|\le 1`` (`main.tex:1605`); energies are
divided by ``s`` at the end.

**The commutator is linear in the field.** Adjacent bonds share a qubit; the ZZ
parts commute and the cross terms give ``[b_{12},b_{23}] = iJh(Z_1 Y_2 - Y_2
Z_3)``, so the raw commutator norm is ``2Jh`` exactly. After unit-norm rescaling,
``\varepsilon = 2Jh/(J^2+h^2) = 2h/J + O(h^3)`` near the ferro point. ``\varepsilon(g)
= 2g/(1+g^2)`` exactly (verified to ``10^{-12}``); ``\varepsilon \to 2g`` (linear) as
``g\to 0``, so the weak-field (``g\le 0.03``) ``\varepsilon``-vs-``g`` log-log slope is
**0.9998** ``\approx 1.0`` (`docs/research/data/obj1_energy.md`). Over the *sampled* table
range ``g\in[0.05,1.5]`` the slope is only ``\approx 0.687`` — ``\varepsilon`` turns over
and decreases past ``g=1`` — so the linear law is a weak-field statement.

**Rounding discards the field → classical Ising.** The gapped Pauli component of
each bond is ``A^3 = -sJ\,Z`` with spectral gap ``2sJ \approx 2 \gg \eta_2 =
\varepsilon^{1/3}`` for small ``h``, so no snapping fires; commutation is enforced
by pivot selection plus global pinching in the Z-eigenbasis (Case 2b,
`main.tex:1733`; `lemma:double-extra-cheese`, `main.tex:1803`). The pinch kills the
off-diagonal field and keeps the diagonal coupling: ``\hat b = -sJ(Z\otimes Z)`` to
``10^{-14}``. The rounded Hamiltonian is the **classical Ising model** ``-J\sum_i
Z_i Z_{i+1}``; the transverse field is entirely discarded. The post-rounding
commutator over the whole sweep is ``\max\|[\hat h_I,\hat h_J]\| = 1.09\times
10^{-16}`` (machine zero, exact commutation).

**Per-term error is linear; ground-energy error is quadratic — the smoothing.**
The per-term rounding error is ``\|\hat b - b\| = s\,h \sim h`` (linear). But the
ground *energy* error is

```math
|e_{\text{round}} - e_{\text{exact}}| = \tfrac14 g^2 + \tfrac1{64} g^4 + \cdots = O(h^2),
```

quadratic, with measured log-log slope **2.0018** (`docs/research/data/obj1_energy.md`,
assertion 3). The discarded field is *first-order-vanishing* on the classical
ferromagnetic ground state (the "double-touch" fact: every virtual X-flip must be
undone by a second X on the same site, so the odd orders cancel), which buys a
factor of ``h``. The exact ground energy per site is the free-fermion / Pfeuty 1970
result

```math
e(g) = -\tfrac{2}{\pi}(1+g)\,E\!\left(\tfrac{4g}{(1+g)^2}\right),
```

with ``E`` the complete elliptic integral of the second kind; Rayleigh–Schrödinger
perturbation theory gives ``e_{\text{PT}} = -1 - \tfrac14 g^2 - \tfrac1{64} g^4 -
\tfrac1{256} g^6`` (even orders only). The leading rounding-energy coefficient
``\tfrac14`` is *identical* to the second-order PT term — rounding is exactly as
accurate as lowest-order PT on the energy, no better.

**The certified envelope is vacuous.** Across ``g\in(0,1.5]`` the per-term
envelope ``216\,\varepsilon^{1/6}`` lies in ``[147.1, 216.0]`` — always far above
the unit term norm. It only drops below 1 when ``\varepsilon < (1/216)^6 \approx
10^{-14}`` (``g < 5\times10^{-15}``). For every physical field the certified bound
is qualitatively informative (exact commutation, locality) but quantitatively
vacuous.

| ``g`` | ``\varepsilon`` | ``e_{\text{exact}}`` | ``e_{\text{round}}`` | ``216\,\varepsilon^{1/6}`` | ``\lvert e_{\text{round}}-e_{\text{exact}}\rvert`` | ``\lvert e_{\text{PT6}}-e_{\text{exact}}\rvert`` |
|---|---|---|---|---|---|---|
| 0.05 | 0.0998 | -1.000625 | -1.000000 | 147.10 | 6.25e-04 | 5.95e-14 |
| 0.10 | 0.1980 | -1.002502 | -1.000000 | 164.91 | 2.50e-03 | 1.53e-11 |
| 0.30 | 0.5505 | -1.022630 | -1.000000 | 195.54 | 2.26e-02 | 1.05e-07 |
| 0.50 | 0.8000 | -1.063544 | -1.000000 | 208.11 | 6.35e-02 | 6.81e-06 |
| 1.00 | 1.0000 | -1.273240 | -1.000000 | 216.00 | 2.73e-01 | 3.71e-03 |
| 1.50 | 0.9231 | -1.671926 | -1.000000 | 213.14 | 6.72e-01 | 1.42e-02 |

(`docs/research/data/obj1_energy.md`, full sweep.)

**Where rounding fails.** At and above the quantum critical point ``g\ge 1`` the
gap ``2J(1-g)`` closes, ``\varepsilon\to 1`` (``O(1)``, the hypothesis is
saturated), and rounding-to-classical-Ising is *qualitatively* wrong: the exact
system is disordered/paramagnetic there while ``\hat H`` stays ferromagnetic with a
flat gap ``2J``. At ``g=1`` the rounded per-site energy is 27% off. PT also breaks
down at ``g=1`` (the series radius of convergence is the QCP). Rounding wins on
determinism, ``O(m)`` cost, locality, and a correct ``O(h^2)`` energy in the
ordered phase; it loses on the certified bound (vacuous for all physical ``h``) and
across the transition.

![Three-curve ground-energy comparison for the 1D TFIM: exact (Pfeuty free-fermion), perturbation theory to orders 2/4/6, and the rounded classical-Ising energy (flat at -J), with a log-y residual panel showing the g^2/4 rounding parabola and the vacuous 216 eps^{1/6} envelope (docs/plots/tfim_energy.jl)](../src/assets/tfim_energy.png)

## Objective 2 — 2D transverse-field Ising as a near-commuting Hamiltonian

**The Schuch correction (scoping, not a result of this study).** It is tempting to
invoke Schuch (arXiv:1105.2843, *Complexity of commuting Hamiltonians on a square
lattice of qubits*) for 2D-qubit decidability. **It does not apply here.** Schuch's
theorem is about **4-local plaquette** terms (each acting on the four qubits of a
plaquette), where the commuting-Hamiltonian / frustration-free question can carry
topological order (e.g. the toric code). The rounding library is strictly
**2-local**: terms are ``4\times4`` on ordered pairs ``(s,r)``, ``|I|\le 2``. The
operative result for this 2-local regime is **Bravyi–Vyalyi** (the 2-local
commuting LH is in NP on arbitrary graphs, any dimension), which the paper cites as
`thm:clh-in-np` (`main.tex:1186`) and which underwrites `corollary:NP-Containment`
(`main.tex:1896`). Schuch's plaquette regime is *not* what the rounding pipeline
certifies; it is included here only to mark the boundary clearly.

**Energy gap vs independent exact diagonalisation.** On a ``w\times w`` open grid
(``J=1``, ``h=0.2``), the full quantum ``\lambda_{\min}(H)`` is computed by sparse
Lanczos (verified ``==`` dense ground energy at ``n=9`` to ``<10^{-8}``,
*independent* of the rounding pipeline), and ``\lambda_{\min}(\hat H)`` by dense ED
of the rounded commuting Hamiltonian (classical Ising, ``= -J\,m`` exactly). The
gap is tiny in absolute terms and microscopic relative to the certified envelope.

| ``w`` | ``n`` | ``m`` | ``\varepsilon`` | ``\lambda_{\min}(H)/J`` | ``\lambda_{\min}(\hat H)/J`` | ``\lvert\text{gap}\rvert`` | ``216\,m\,\varepsilon^{1/6}`` |
|---|---|---|---|---|---|---|---|
| 3 | 9 | 12 | 0.3892 | -12.071698 | -12.000000 | 0.071698 | 2214.8 |
| 4 | 16 | 24 | 0.3892 | -24.113379 | -24.000000 | 0.113379 | 4429.5 |

The realized gap is ``\lvert\text{gap}\rvert/\text{bound} \approx 3.24\times
10^{-5}`` (``w=3``), ``2.56\times 10^{-5}`` (``w=4``) — the Weyl envelope is loose
by four to five orders of magnitude (`docs/research/data/obj2_grid.md`).

![2D Ising-plus-transverse ground-energy gap vs independent Lanczos ED on a w x w open grid, with the certified 216 m eps^{1/6} Weyl envelope shown for scale (docs/plots/grid_scaling.jl)](../src/assets/grid_energy.png)

**Grid scaling.** Structured ``\varepsilon``-almost-commuting inputs (the
`build_struct_H` recipe, `tests/test_round_large_m_scaling.c:238`) are rounded on
grids ``w\in\{2,3,4,6,9,12\}`` (``n=4\ldots144``, ``m`` up to 264). The per-term
error obeys the ``216\,\varepsilon^{1/6}`` ceiling at every scale with a large
margin: the empirical constant ``C = \text{err}/\varepsilon^{1/6}`` ranges over
``[1.4\times10^{-9}, 4.07]`` (always ``\ll 216``), and the post-rounding commutator
never exceeds ``5.21\times10^{-16}``. The per-term-error-vs-``\varepsilon`` log-log
slope is **1.1926** — much steeper than the ``1/6 = 0.1667`` ceiling, so the
realized error decays *faster* than the bound and ``C\to 0`` as
``\varepsilon\to 0`` (`docs/research/data/obj2_grid.md`).

![Per-term rounding error and post-rounding commutator vs eps across grids up to n=144 (m=264); the empirical constant stays far below 216 and decays faster than the eps^{1/6} ceiling (docs/plots/grid_scaling.jl)](../src/assets/grid_scaling.png)

**The NP-containment boundary.** With ``\gamma = (b-a)/m = 0.25`` and threshold
``\text{thr} = n^{-2} = 0.0625`` (``n=4``, ``m=4``), the reduced relative gap is
``\gamma' = \gamma - 432\,\varepsilon^{1/6}`` — the constant **doubles** ``216\to
432`` in the NP reduction (`corollary:NP-Containment`, `main.tex:1896`;
`paper/FINDINGS.md` §A6). The instance is in NP (Bravyi–Vyalyi witness) when
``\gamma'\ge\text{thr}``. The sweep straddles the boundary: in-NP for
``\varepsilon\lesssim 10^{-22}``, out for larger ``\varepsilon`` — concretely the
crossover is at ``\varepsilon^\star = 6.685\times10^{-21}``. Because the certified
gap is so loose, NP-membership is only certified for *extraordinarily* small
commutator budgets, even though the rounded instance commutes to machine zero at
every ``\varepsilon`` (`docs/research/data/obj2_grid.md`).

![NP-containment boundary: the reduced relative gap gamma' = gamma - 432 eps^{1/6} crossing the 1/poly(n) threshold; points coloured by the in-NP verdict (corollary:NP-Containment, main.tex:1896)](../src/assets/np_containment.png)

## Objective 3 — partition functions of near-commuting chains

**The commuting ``Z`` is classical and exact.** Because ``\hat H`` commutes
exactly, ``e^{-\beta\hat H}`` factorises and ``Z_{\text{round}}`` is a classical
sum. It is computed three independent ways — dense ED of ``\hat H``, the C
classical core (`free_energy_commuting`, `rac_partition.h:120`), and an ``O(n)``
transfer matrix (`partition_function_transfer`, `rac_partition.h:152`) — agreeing
to machine precision (``|dense{-}ED - C{-}classical| = 0``, ``|dense{-}ED - O(n)
\text{ transfer}| \le 2.2\times10^{-16}``;
`docs/research/data/obj3_envelopes.md`, `obj3_pt_vs_round.md`).

**The linear-time win.** The transfer matrix never builds the ``2^n`` matrix
(`lem:com-ham-fast`, `main.tex:1959`). On the near-commuting chain ``-J\sum ZZ +
\delta\sum XX`` (``\delta=0.1``, ``\beta=2``) the dense-ED runtime grows
exponentially (log-runtime slope **0.5777** per qubit) while the transfer slope is
**0.0242** per qubit (``O(n)``). At ``n=12`` the transfer matrix is **240,680×**
faster (21.4 s dense vs ``8.9\times10^{-5}`` s transfer) and reaches ``n=40`` in
``2.6\times10^{-4}`` s where dense ED is hopeless past ``n\approx14``. The price is
the small, ``\delta``-scale rounding free-energy error (``\approx 2.99\times
10^{-3}``, the discarded XX) (`docs/research/data/obj3_transfer.md`).

![Runtime vs n: dense ED of the full quantum chain (exponential) against the O(n) transfer matrix of the rounded commuting chain, with the transfer matrix extending to n=40 past the dense-ED ceiling (docs/plots/transfer_matrix_scaling.jl)](../src/assets/transfer_matrix_scaling.png)

**The 1-Lipschitz bound stays flat; the Capel reference goes vacuous.** The
``\beta``-independent free-energy bound ``|\Delta f|\le\|H-\hat H\|/n = h = 0.3`` —
the elementary 1-Lipschitz fact (free energy 1-Lipschitz in op-norm via Weyl +
monotonicity; cf. Peierls-Bogoliubov) — holds at *every* ``\beta``, and the true
free-energy error stays under it (peak ``0.0253`` at ``\beta\approx1``, saturating to
the ground-energy error ``\approx g^2/4 = 0.0226``). For scale we also draw the
paper's Gibbs-state **trace-distance** envelope (`prop:continuity`, `main.tex:1925`;
Capel 2025), ``\|\rho_\beta(H)-\rho_\beta(\hat H)\|_1 \le e^{2\beta\|H-\hat H\|}-1`` —
a *reference curve* for a *different* object (the trace distance), not a free-energy
bound. For the TFIM at ``g=0.3`` (``\|H-\hat H\|_{\text{phys}} = hn = 2.4`` exactly)
it becomes vacuous (``\ge 1``) already at ``\beta = 0.170`` and reaches
``2.893\times10^{208}`` at ``\beta=100``. That this reference curve happens to sit
above the observed free-energy error here is an empirical/incidental observation, not
a proven free-energy bound.

| ``\beta`` | ``\lvert f_{\text{round}}-f_{\text{exact}}\rvert`` | Capel ``e^{2\beta\|H-\hat H\|}-1`` (ref) | 1-Lipschitz ``\|H-\hat H\|/n`` |
|---|---|---|---|
| 0.1 | 0.004470 | 6.161e-01 | 0.3000 |
| 0.3 | 0.012318 | 3.012e+00 | 0.3000 |
| 1.0 | 0.025252 | 1.205e+02 | 0.3000 |
| 10.0 | 0.022630 | 7.017e+20 | 0.3000 |
| 100.0 | 0.022630 | 2.893e+208 | 0.3000 |

(`docs/research/data/obj3_envelopes.md`.)

![Free-energy error of rounding-to-commuting against the beta-independent 1-Lipschitz bound (Weyl; cf. Peierls-Bogoliubov) that the true error respects at every temperature, with the Capel trace-distance envelope (exponential in beta, vacuous past beta=0.17) drawn as a reference curve (docs/plots/free_energy_envelopes.jl)](../src/assets/free_energy_envelopes.png)

**Rounding vs the high-temperature expansion.** The two methods are complementary
on opposite temperature regimes. The high-temperature expansion (HTE) is
essentially exact for ``\beta<0.5`` (residual ``\sim\beta^3``, slope **2.9807**)
but diverges to ``-\infty`` at low temperature (the wrong ground-state limit).
Rounding-to-classical is uniformly accurate at all temperatures (``\max|\Delta f| =
0.0252 \le`` 1-Lipschitz ``0.3``, correct ``\beta\to\infty`` limit) but never as sharp
as the HTE inside its window. The crossover where rounding overtakes the HTE is
``\beta^\star = 0.635``; at ``\beta=10`` the HTE error is ``4.49`` against the
rounding error ``0.0226`` — worse by 198× (`docs/research/data/obj3_pt_vs_round.md`).

![TFIM free energy: exact vs high-temperature expansion (sharp at small beta, diverging at large beta) vs rounding-to-commuting (uniformly bounded across all temperatures), with the crossover at beta=0.635 (docs/plots/free_energy_pt_vs_round.jl)](../src/assets/free_energy_pt_vs_round.png)

## Summary: certified vs empirical gaps

The recurring theme across all three objectives: the certified bound is a
worst-case envelope, vacuous for benign physical instances; the realized error is
much smaller and is captured by a problem-specific bound.

| Quantity | Certified bound | Realized / tighter | Gap |
|---|---|---|---|
| 1D per-term error (Obj1) | ``216\,\varepsilon^{1/6}\in[147,216]``, vacuous for all physical ``h`` | ``\|\hat b - b\| = s\,h \sim h`` (linear) | bound ``>1`` always; meaningful only at ``g<5\times10^{-15}`` |
| 1D ground-energy error (Obj1) | — (no energy bound, only term/Weyl) | ``\tfrac14 g^2`` measured slope 2.0018 (quadratic) | the field-discarding smoothing: term error linear, energy error quadratic |
| 2D energy gap (Obj2) | ``216\,m\,\varepsilon^{1/6} = 2.2\times10^3`` (``w=3``) | ``\lvert\text{gap}\rvert = 0.072`` | ``\lvert\text{gap}\rvert/\text{bound}\approx 3\times10^{-5}`` |
| 2D per-term constant (Obj2) | ``C\le 216`` | ``C\in[1.4\times10^{-9},4.07]``, ``\to 0`` as ``\varepsilon\to 0`` | empirical slope 1.19 ``\gg`` ceiling 1/6 |
| 2D NP-containment (Obj2) | ``\gamma' = \gamma - 432\,\varepsilon^{1/6}\ge n^{-2}`` | commutes to ``10^{-16}`` at every ``\varepsilon`` | certified in-NP only for ``\varepsilon\lesssim 6.7\times10^{-21}`` |
| Free-energy error (Obj3) | Capel ``e^{2\beta\|H-\hat H\|}-1 = 2.9\times10^{208}`` (``\beta=100``, trace-dist reference) | 1-Lipschitz ``\|H-\hat H\|/n = 0.3`` (flat in ``\beta``) | Capel exponential in ``\beta``; true error ``\le 0.0253`` |
| Free-energy compute cost (Obj3) | — | ``O(n)`` transfer vs ``2^n`` dense | 240,680× at ``n=12``; reaches ``n=40`` |

**Reading.** The rounding algorithm delivers exactly what `thm:transforming-hamiltonian`
promises — an exactly-commuting, 2-local, locality-preserving ``\hat H`` produced
deterministically in linear time, classically diagonalisable, with a correct
ground energy to ``O(h^2)`` in the ordered phase and an ``O(n)`` partition
function. What it does *not* deliver is a quantitatively tight error bound from the
paper's constants: ``216\,\varepsilon^{1/6}`` is vacuous for every physical
coupling here, and the Capel Gibbs envelope is astronomically loose. The realized
accuracy is governed by the physics (the discarded field, first-order-vanishing on
the classical ground state) and is faithfully captured by the elementary
1-Lipschitz bound (Weyl; cf. Peierls-Bogoliubov), not by the general worst-case theorem.

## Reproducibility

Each figure is produced by a CairoMakie script under `docs/plots/`; the numbers
rendered above come from the corresponding results files under
`docs/research/data/`.

| Figure | Script | Data |
|---|---|---|
| `tfim_energy.png` | `docs/plots/tfim_energy.jl` | `docs/research/data/obj1_energy.md` |
| `grid_energy.png`, `grid_scaling.png` | `docs/plots/grid_scaling.jl` | `docs/research/data/obj2_grid.md` |
| `np_containment.png` | `docs/plots/np_containment.jl` | `docs/research/data/obj2_grid.md` |
| `free_energy_envelopes.png` | `docs/plots/free_energy_envelopes.jl` | `docs/research/data/obj3_envelopes.md` |
| `free_energy_pt_vs_round.png` | `docs/plots/free_energy_pt_vs_round.jl` | `docs/research/data/obj3_pt_vs_round.md` |
| `transfer_matrix_scaling.png` | `docs/plots/transfer_matrix_scaling.jl` | `docs/research/data/obj3_transfer.md` |

The verified scoping (model encodings, exact ``\varepsilon`` and energy formulas,
convention translations) is recorded in `.cmx_scope.json` at the repository root.

## References

- Faisal, Natarajan, Poremba, *Rounding Almost Commuting Hamiltonians*,
  arXiv:2605.26096 — `paper/src/main.tex` (this project's ground truth);
  headline `thm:transforming-hamiltonian` (`main.tex:1601`), NP containment
  `corollary:NP-Containment` (`main.tex:1896`), Bravyi–Vyalyi `thm:clh-in-np`
  (`main.tex:1186`), `lem:com-ham-fast` (`main.tex:1959`), `prop:continuity`
  (`main.tex:1925`).
- P. Pfeuty, *The one-dimensional Ising model with a transverse field*, Ann. Phys.
  **57** (1970) 79–90 — the free-fermion exact ground energy.
- S. Sachdev, *Quantum Phase Transitions* — standard reference for the
  Pauli-convention dispersion ``\varepsilon_k = 2J\sqrt{1+g^2-2g\cos k}`` and the
  ordered-phase gap ``2J(1-g)``.
- S. Bravyi, M. Vyalyi, *Commutative version of the local Hamiltonian problem and
  common eigenspace problem*, Quantum Inf. Comput. **5** (2005) — the 2-local
  CLH-in-NP result the paper relies on.
- N. Schuch, *Complexity of commuting Hamiltonians on a square lattice of qubits*,
  arXiv:1105.2843, QIC **11** (2011) — the **4-local plaquette** result, included
  for scoping context; it does *not* apply to the 2-local pipeline here.

## See also

- [Design decisions and known limits](../src/explanation/design_limits.md) — the qubit-only miracle
  and why the constant 216 is large.
- [The two small parameters](../src/explanation/two_parameters.md) — ``\varepsilon`` vs ``\eta``,
  ``\varepsilon^{1/6}`` vs ``\varepsilon^{1/3}``.
- [The mathematics](../src/explanation/math_story.md) — the result chain the algorithm realises.
