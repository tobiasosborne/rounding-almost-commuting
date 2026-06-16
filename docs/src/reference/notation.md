# Notation glossary

Look up any symbol used in the docs and the paper, with its meaning, `main.tex`
line, and the Julia type or function it maps to. For the full mathematical story,
see [The mathematics](../explanation/math_story.md).

| Symbol | Meaning | Paper anchor | Julia type / function |
|--------|---------|-------------|----------------------|
| ``H = \sum_I h_I`` | the input 2-local qubit Hamiltonian, ``m = \|\mathcal{I}\|`` terms | `thm:transforming-hamiltonian`, `main.tex:1601` | `RacHamiltonian` |
| ``h_I`` | a Hermitian term on ``\le 2`` qubits, unit norm ``\|h_I\| \le 1`` | `main.tex:1605` | `RacTerm` |
| ``\hat H = \sum_I \hat h_I`` | the output exactly-commuting Hamiltonian | `main.tex:1601` | `rounded(R::RacRounded)` |
| ``\varepsilon`` | commutator budget: ``\|[h_I, h_J]\| \le \varepsilon``, ``0 < \varepsilon \le 1`` (operator norm) | `main.tex:1605`, `main.tex:993` | the `eps` argument of the rounding verb |
| ``\eta`` | gap threshold: pinch if ``\Delta \ge \eta``, snap if ``\Delta < \eta`` | `main.tex:528` | the gap-or-snap decision |
| ``\eta_2, \eta_1`` | the two snapping thresholds, ``\eta_2 = \varepsilon^{1/3}``, ``\eta_1 \le 5\varepsilon^{1/6}`` | `main.tex:1779` | — (internal to the rounding verb) |
| ``\varepsilon_2, \varepsilon_1`` | the two commutator budgets, ``\varepsilon_2 = \varepsilon``, ``\varepsilon_1 = \varepsilon + 16\eta_2`` | `main.tex:1779` | — |
| ``\|\cdot\|`` | the operator norm (throughout — not the cb-norm) | `main.tex:993` | `LinearAlgebra.opnorm` |
| ``[A, B]`` | commutator ``AB - BA`` | `main.tex:999` | `A*B - B*A` |
| ``\mathcal{P}_A(B)`` | pinching: ``\Pi B \Pi + (I-\Pi) B (I-\Pi)``, projects ``B`` into ``A``'s eigenbasis | `def:pinching-operator`, `main.tex:1207`; `thm:pinch`, `main.tex:1221` | `pinch(A, B)` |
| ``\mathcal{S}(X)`` | snapping: ``\lambda_{\max}(X)\,I``, collapse to a multiple of identity | `def:snapping-operator`, `main.tex:1319`; `lemma:snapping…`, `main.tex:1326` | `snap(X)` |
| ``\Delta(A)`` | spectral gap ``\lambda_{\max}(A) - \lambda_{\min}(A)`` | `main.tex:525` | `eigvals(Hermitian(A))` difference |
| ``\lambda_{\min}, \lambda_{\max}`` | the two eigenvalues of a ``2\times 2`` Hermitian; ``\Pi`` projects onto ``\lambda_{\min}``; ``\mathcal{S}(X) = \lambda_{\max}(X)\,I`` | `thm:pinch`, `main.tex:1221`; `def:snapping-operator`, `main.tex:1319` | `eigvals(Hermitian(A))` |
| ``\sigma^{(\alpha)}`` | the Pauli basis ``\{\sigma^{(\alpha)}\}_{\alpha=0}^3`` (``\sigma^{(0)} = I``) | `algebra-fact-pauli-decomposition`, `main.tex:1437` | the ``\sigma`` tuple in `pauli_recompose` |
| ``A^{(\alpha)}`` | Pauli coefficient ``\tfrac12 \operatorname{Tr}_r[(I \otimes \sigma^{(\alpha)})\,h]`` (the ``\tfrac12`` is load-bearing) | `main.tex:1092`, `paper/FINDINGS.md §B1` | `pauli_decompose(h)[α+1]` |
| ``R_i`` | the per-qubit pivot (gapped operator, or identity); pinch each term by the pivots of its two qubits | `main.tex:1701`, `main.tex:1709`; triangle ``R_1=X, R_2=\|0\rangle\langle0\|, R_3=X`` `main.tex:861,879,894` | the pivot argument of `pinch` |
| ``\kappa_i`` | per-qubit commutator error ``\|[h^\snp_{i,j}, R_i \otimes I_j]\| \le \kappa_i`` | `main.tex:1713`, `main.tex:1716` | — (internal to the rounding verb) |
| ``\zeta_i`` | per-qubit pivot gap: ``R_i = I`` or ``\Delta(R_i) \ge \zeta_i`` | `main.tex:1718` | — (internal) |
| ``m`` | number of terms ``\|\mathcal{I}\|`` | `main.tex:1604` | `nterms(H::RacHamiltonian)` |
| ``n`` | number of qubits | `main.tex:1602` | `nqubits(H::RacHamiltonian)` |
| ``(s, r)`` | the ordered qubit pair a term acts on, ``0 \le s < r < n`` | `rac_round.h:96` | `support(t::RacTerm)` |
| ``216\,\varepsilon^{1/6}`` | the per-term rounding bound (the spec) | `eq:overall-rounding-term-error`, `main.tex:1619` | `bound(R::RacRounded)` |
| ``216\,m\,\varepsilon^{1/6}`` | the total rounding bound | `eq:rounding-error`, `main.tex:1625` | — |
| ``[\hat h_I, \hat h_J] = 0`` | exact commutation of the output | `eq:exact-commutation`, `main.tex:1615` | `max_pair_commutator(R)` (~0) |
| ``\gamma`` | the relative promise gap ``(b-a)/m``; NP containment when ``\gamma \gg \varepsilon^{1/6}`` | `corollary:NP-Containment`, `main.tex:1897`; `main.tex:1181` | `RacNpc.gamma` (`in_np`) |
| ``\gamma' = \gamma - 432\,\varepsilon^{1/6}`` | the reduced relative gap (the constant DOUBLES 216→432; both thresholds move) | `corollary:NP-Containment`, `main.tex:1896`; `thm:aclh-to-clh-reduction`, `main.tex:1882` | `RacNpc.gammap`, `RacAclh.gammap` |
| ``\mathrm{lo} \le x \le \mathrm{hi}`` | a certified two-sided bracket (arb path, rounded outward) | `CLAUDE.md` (Implementation stack) | `CertifiedBracket` |
