# Bibliography

The primary source and the libraries the package builds on.

---

**Faisal, Islam; Natarajan, Anand; Poremba, Alexander.** _Rounding Almost
Commuting Hamiltonians._ arXiv:2605.26096, 2026.

This is the paper the package implements. Every algorithm is a faithful, tested
realization of a result in this paper; every source comment cites a line number
from its LaTeX source (`paper/src/main.tex`).

```bibtex
@misc{faisal2026rounding,
  author        = {Faisal, Islam and Natarajan, Anand and Poremba, Alexander},
  title         = {Rounding Almost Commuting Hamiltonians},
  year          = {2026},
  eprint        = {2605.26096},
  archivePrefix = {arXiv},
  primaryClass  = {quant-ph}
}
```

---

**Bravyi, Sergey; Vyalyi, Mikhail.** _Commutative version of the local Hamiltonian
problem and common eigenspace problem._ Quantum Information & Computation, 2005.

Source of the result that the commuting local-Hamiltonian problem (CLH) lies in
``\mathsf{NP}`` (`thm:clh-in-np`, `main.tex:1186`), which the rounding theorem
composes with to put the almost-commuting problem in ``\mathsf{NP}`` when
``\gamma \gg \varepsilon^{1/6}`` (`corollary:NP-Containment`, `main.tex:1897`).
Relied upon, not reproved.

---

**Capel, Ángela; et al.** _Continuity of the Gibbs state._ (cited in
`prop:continuity`, `main.tex:1925`.)

Source of the Gibbs-state continuity bound used in the Gibbs-sampling reduction
(`thm:aclh-to-clh-reduction` and the Gibbs reduction theorem, `main.tex:1881`,
`main.tex:1935`). Relied upon, not reproved.

---

**Weyl, Hermann.** Weyl's perturbation inequality for Hermitian eigenvalues.

Source of the spectral-stability bound (`lem:spectral-stab`, `main.tex:1033`;
`fact:weyl-corollary`, `main.tex:1042`) used to control eigenvalue movement under
perturbation. Relied upon, not reproved.

---

**The FLINT project / arb.** _Fast Library for Number Theory_, including the
`acb`/`arb` arbitrary-precision ball arithmetic.
[https://flintlib.org/](https://flintlib.org/)

The arb path of the C core uses FLINT's certified ball arithmetic for the
bound-certification steps: the per-term ``216\,\varepsilon^{1/6}`` error and the
exact-commutation residual are returned as outward-rounded
[`CertifiedBracket`](api.md)s. See
[Certified arithmetic](../explanation/certified_arithmetic.md).

---

**LAPACK / LAPACKE.** Anderson et al., _LAPACK Users' Guide_, SIAM, 1999.
[https://www.netlib.org/lapack/](https://www.netlib.org/lapack/)

The fast double path uses `LAPACKE_zheev` for the ``2\times 2``/``4\times 4``
Hermitian eigendecompositions (validated against a closed-form ``2\times 2``
formula). The double path is the speed anchor and the `prec=53` cross-check
target for the arb path.

---

**License.** This package is distributed under the GNU Affero General Public
License v3.0 (AGPL-3.0); see the `LICENSE` file at the repository root.

This is an independent realization of the algorithms in arXiv:2605.26096. The
paper's authors have no involvement in this package; any errors in the algorithms
or their bounds are ours.
