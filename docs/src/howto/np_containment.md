# Use the NP-containment check

**Goal:** decide whether a ``(\gamma, \varepsilon)``-2-ACLH instance lands in
``\mathsf{NP}`` via the reduced relative gap ``\gamma' = \gamma - 432\,
\varepsilon^{1/6}``, and read the decision margin. The code below is **executed**
against `librac.so`.

## The statement

`corollary:NP-Containment` (`main.tex:1896`): the ``(\gamma, \varepsilon)``-2-ACLH
promise problem is in ``\mathsf{NP}`` when

```math
\gamma' = \gamma - 432\,\varepsilon^{1/6} \;\ge\; \frac{1}{\mathrm{poly}(n)}.
```

The constant **doubles** ``216 \to 432`` because both promise thresholds move
inward by ``216\,m\,\varepsilon^{1/6}`` (`paper/FINDINGS.md`; the reduction
`thm:aclh-to-clh-reduction`, `main.tex:1881`). The reduced ``\hat H`` is exactly
commuting, so the external Bravyi–Vyalyi ``\mathrm{CLH} \in \mathsf{NP}``
(`thm:clh-in-np`, `main.tex:1186`) supplies the NP witness — relied on, not
reproved.

## The relative gap

`in_np` computes the relative promise gap ``\gamma = (b-a)/m`` of the instance
``(H, a, b)`` (the KKR relative-gap form, `main.tex:1181`) and decides
``\gamma' \ge \mathrm{thr}``. Build a ``1/\mathrm{poly}(n)`` threshold with
`poly_threshold`:

```@example np
using RoundingAlmostCommuting, LinearAlgebra

Z = ComplexF64[1 0; 0 -1]; I2 = Matrix{ComplexF64}(I, 2, 2)
h01 = kron(Z, I2) / 2; h02 = kron(Z, Z) / 2; h12 = kron(I2, Z) / 2
Hc = RacHamiltonian(3, [RacTerm(0,1,h01), RacTerm(0,2,h02), RacTerm(1,2,h12)])

thr = poly_threshold(3, 2.0)     # 1/n^c = 1/3^2 ≈ 0.111 (rac_npc.h:135)
```

## A TRUE verdict (tiny ``\varepsilon``, large gap)

With a large promise gap and a tiny commutator budget, ``\gamma' \ge \mathrm{thr}``
and the instance is in ``\mathsf{NP}``:

```@example np
v = in_np(Hc, 1e-30, 0.0, 1.0, thr)    # gamma = (1-0)/3 = 1/3
(v.in_np, v.gamma, v.gammap, v.thr, v.margin)
```

The `margin = gammap - thr` is ``\ge 0`` exactly when `in_np` is true:

```@example np
v.in_np == (v.margin ≥ 0)
```

## A FALSE verdict (``\varepsilon`` too large)

``432\,\varepsilon^{1/6}`` shrinks only slowly in ``\varepsilon`` (the
``1/6``-power), so a modest ``\varepsilon`` pushes ``\gamma'`` negative and the
verdict flips to false:

```@example np
w = in_np(Hc, 0.02, 0.0, 1.0, thr)     # 432 * 0.02^(1/6) ≈ 247
(w.in_np, round(w.gammap, digits=3), round(432 * 0.02^(1/6), digits=2))
```

Sweeping ``\varepsilon`` shows the crossover: the reduced gap ``\gamma' = \gamma -
432\,\varepsilon^{1/6}`` drops below the threshold at a small ``\varepsilon`` (the
``1/6``-power shrinks slowly), so a witness exists only to the left of the
crossover ``\varepsilon^\star`` (shaded region):

![NP containment: the reduced relative gap γ′ = γ − 432 ε^{1/6} crosses the 1/poly(n) threshold at a small ε; points are coloured by the in_np verdict and the in-NP region is shaded (corollary:NP-Containment, main.tex:1898)](../assets/np_containment.png)

Regenerate it with `julia --project=docs/plots docs/plots/np_containment.jl`.

## The underlying reduction

`aclh_to_clh` is the reduction the verdict runs on. It returns the exactly
commuting ``\hat H``, the shifted thresholds, the reduced ``\gamma'``, and the
certified spectral `shift` ``= |\lambda_{\min}(\hat H) - \lambda_{\min}(H)| \le
216\,m\,\varepsilon^{1/6}`` (`fact:weyl-corollary`, `main.tex:1042`):

```@example np
A = aclh_to_clh(Hc, 1e-30, 0.0, 1.0)
(round(A.gammap, digits=4), A.shift)    # shift is tiny at small eps
```

## Pitfalls

- **The doubling is real.** The reduction uses ``432``, not ``216`` — both
  thresholds move (`main.tex:1897`). Do not "simplify" to 216.
- **Applications accept ``\varepsilon = 0`` exactly**, unlike `round_hamiltonian`:
  at ``\varepsilon = 0`` the reduction is the identity and the verdict reduces to
  ``\gamma \ge \mathrm{thr}`` (see [The eps = 0 oracle](../tutorials/eps0_oracle.md)).
- **The qubit cap.** The application cores assemble the full ``2^n`` Hermitian for
  the ``\lambda_{\min}`` cross-check, capped at ``n \le 4`` (`rac_aclh.h:101`).
