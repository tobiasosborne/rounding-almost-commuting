# Shard F — Applications to Almost Commuting 2-local Hamiltonians (L1877-L1989)

## Scope
Section 6 ("Applications to Almost Commuting $2$-local Hamiltonians", L1877-L1989) consumes
the main rounding theorem (`thm:transforming-hamiltonian` @1601) to derive three downstream
consequences: (1) NP containment of the almost-commuting 2-local Hamiltonian problem via a
linear-time reduction to the commuting version (`thm:aclh-to-clh-reduction` @1881,
`corollary:NP-Containment` @1896); (2) a reduction of Gibbs sampling for an
$\eps$-almost-commuting Hamiltonian to Gibbs sampling for a nearby commuting one
(`prop:continuity` @1925, cited from Capel; unlabelled Gibbs reduction theorem @1935, handle
`thm:gibbs-reduction`); (3) faster Hamiltonian simulation for approximately commuting
Hamiltonians (`lem:com-ham-fast` @1959, folklore + Solovay-Kitaev; `sketch:ham-sim` @1975,
Low-Wiebe interaction picture). All four external ingredients (Capel continuity, Bravyi-Vyalyi
CLH-in-NP, Solovay-Kitaev/Dawson-Nielsen, Low-Wiebe) are cited, not reproved. This is the
LAST section of the body; nothing in the paper depends on it. Its only upstream dependencies
are the main theorem (Shard E), `fact:weyl-corollary` (Shard B/Preliminaries), `thm:clh-in-np`,
and the ACLH/CLH/NP definitions (Preliminaries). The section is the "so what" layer: it does
not introduce new linear-algebra primitives, it wraps the rounding map $H \mapsto \hat H$.

---

## Results

### thm:aclh-to-clh-reduction — Theorem "ACLH -> CLH linear-time reduction" (statement L1881-L1883, proof L1884-L1893 inline)
- **Statement (faithful):** There exists a linear-time computable reduction from the
  $(\gamma,\eps)$-$2$-$\mathrm{ACLH}$ problem to the $(\gamma')$-$2$-$\mathrm{CLH}$ problem,
  where
  $$\gamma' = \gamma - 432\,\eps^{1/6}, \qquad \text{for any } 0 \le \eps \le 1.$$
  (Note: `defn:k-LH` @1106-1110 requires each term to have $\|h_{i,j}\| \le 1$ and be at most
  2-local; ACLH @1129-1134 adds $\|[h_{i,j},h_{k,\ell}]\| \le \eps$ for all pairs; CLH @1120
  requires exact commutation $[h_{i,j},h_{k,\ell}] = 0$.)
- **Proof:** L1884-L1893, inline. Steps:
  1. Given ACLH instance $(H,a,b)$, set $H' := \hat H$ = output of `thm:transforming-hamiltonian`
     applied to $H$ (the commuting Hamiltonian). This is the entire reduction map $H \mapsto H'$;
     it runs in deterministic time $O(m)$ (from the main theorem), hence "linear-time computable."
  2. The main theorem gives $\|H' - H\| \le 216\,m\,\eps^{1/6}$ (operator-norm bound,
     eq:rounding-error @1623).
  3. Apply `fact:weyl-corollary` @1042 to $A=H'$, $B=H$ with $\eps_{\text{Weyl}} = 216 m\eps^{1/6}$:
     $\|H'-H\|\le 216m\eps^{1/6} \Rightarrow |\lambda_{\min}(H')-\lambda_{\min}(H)| \le 216 m\eps^{1/6}$.
  4. Shift the thresholds: $a' = a + 216 m\eps^{1/6}$, $b' = b - 216 m\eps^{1/6}$. Then
     $\lambda_{\min}(H) \le a \Rightarrow \lambda_{\min}(H') \le a'$ and
     $\lambda_{\min}(H) \ge b \Rightarrow \lambda_{\min}(H') \ge b'$ (L1888-L1891). So $H'$ is a
     YES (resp. NO) CLH instance iff $H$ is a YES (resp. NO) ACLH instance.
  5. New absolute gap $\Gamma' = b' - a' = (b-a) - 432 m\eps^{1/6}$, so the relative gap
     satisfies $\gamma' = \Gamma'/m = \gamma - 432\eps^{1/6}$ (the paper writes
     "$\gamma' \le (b'-a')/m$", L1892; with $\gamma=(b-a)/m$ this is the exact equality after
     the two shifts). Here $a$, $b$ are absolute energies, $\gamma = (b-a)/m$ is the relative gap
     (`defn:k-LH` @1111).
- **Algorithmic realization:** The reduction IS the rounding algorithm of
  `thm:transforming-hamiltonian` (two-stage snapping with $\eta_2 = \eps^{1/3}$,
  $\eta_1 = \sqrt{\eps + 16\eta_2} \le 5\eps^{1/6}$), plus a constant-time arithmetic shift of
  the two scalar thresholds $a \mapsto a + 216m\eps^{1/6}$, $b \mapsto b - 216m\eps^{1/6}$.
  Inputs: $(H,a,b,\eps,m)$. Outputs: $(H' = \hat H, a', b')$, a CLH instance. The
  Weyl-corollary step is an EXTERNAL cited fact (a corollary of Weyl's inequality, proved in
  Preliminaries) used only to certify the eigenvalue shift; it is not a runtime computation —
  no eigenvalue of $H$ or $H'$ is ever computed by the reduction. Already constructive.
- **Bound / correctness spec:** Test asserts (a) $\|H' - H\| \le 216 m \eps^{1/6}$ (inherited
  from main theorem); (b) $|\lambda_{\min}(H') - \lambda_{\min}(H)| \le 216 m \eps^{1/6}$
  (the Weyl step — assertable on small instances by direct diagonalization); (c) $H'$ exactly
  commuting; (d) the produced relative gap equals $\gamma' = \gamma - 432\eps^{1/6}$.
- **Cross-check / oracle:** At $\eps=0$ the main theorem returns $\hat H$ exactly commuting and
  $\|\hat H - H\| = 0$ (the rounding is identity on already-commuting input), so $a'=a$, $b'=b$,
  $\gamma' = \gamma$, and the reduction is the identity-on-thresholds embedding ACLH $\subseteq$
  CLH at $\eps=0$ — the cleanest oracle. On a small explicit ACLH instance, diagonalize $H$ and
  $H'$ directly and check $|\lambda_{\min}(H')-\lambda_{\min}(H)| \le 216 m\eps^{1/6}$ holds with
  margin (the empirical gap is typically far below the bound).
- **Numerical precision notes:** The reduction never diagonalizes $H$; the only numerics are
  inside the rounding algorithm (the $2\times2$ gapped/degenerate $\Delta \gtrless \eta$ decision,
  see `thm:transforming-hamiltonian`/`thm:pinch`/snapping). The threshold shifts $a',b'$ are
  exact arithmetic. The constant $432 = 2 \times 216$ arises because BOTH $a$ and $b$ move by
  $216 m\eps^{1/6}$, shrinking the gap by twice that.
- **Depends on:** `thm:transforming-hamiltonian` @1601 (the rounding map + $\|H'-H\|\le 216m\eps^{1/6}$;
  invoked L1885), `fact:weyl-corollary` @1042 (eigenvalue stability; invoked L1885).
- **Used by:** `corollary:NP-Containment` @1896 (invoked at L1901, combined with `thm:clh-in-np`).
- **Risks / subtleties / suspected typos:** (i) L1892 writes "$\gamma' \le (b'-a')/m$" then
  asserts $\gamma' = \gamma - 432\eps^{1/6}$; the "$\le$" is a slight looseness — with the exact
  shifts the relation is equality $(b'-a')/m = \gamma - 432\eps^{1/6}$. Harmless (a smaller
  $\gamma'$ only makes the promise weaker / still valid). (ii) The reduction tacitly requires
  $\gamma' > 0$ for $(H',a',b')$ to be a valid CLH promise instance ($a' < b'$); this is exactly
  the admissibility condition handled by the corollary. (iii) The main-theorem hypothesis is
  $0 < \eps \le 1$ (L1606), but this theorem states "$0 \le \eps \le 1$" (L1882); at $\eps=0$
  the bound is vacuously $\gamma'=\gamma$ and the rounding is trivial, so the extension to
  $\eps=0$ is fine but is a mild hypothesis mismatch with @1606.

---

### corollary:NP-Containment — Corollary "ACLH in NP" (statement L1896-L1899, proof L1900-L1902 inline)
- **Statement (faithful):** The $(\gamma,\eps)$-$2$-$\mathrm{ACLH}$ promise problem is in
  $\NP$ when
  $$\gamma - 432\,\eps^{1/6} \ge 1/\poly(n).$$
- **Proof:** L1900-L1902, inline (one line). Direct composition: `thm:aclh-to-clh-reduction`
  @1881 maps ACLH to $(\gamma')$-2-CLH with $\gamma' = \gamma - 432\eps^{1/6}$ in linear time;
  the side condition $\gamma' \ge 1/\poly(n)$ makes $\gamma'$ "admissible" (the CLH definition
  requires $\gamma \ge 1/\poly(n)$, footnote @1188); then `thm:clh-in-np` @1186 (Bravyi-Vyalyi)
  places $(\gamma')$-2-CLH in $\NP$. A linear-time many-one reduction to an NP problem keeps the
  problem in NP.
- **Algorithmic realization:** No new computation; it is the existence statement composing the
  rounding reduction with the cited Bravyi-Vyalyi NP verifier. The NP witness for the ACLH
  instance is the NP witness for the rounded CLH instance $H' = \hat H$ (an explicit certificate
  of a common eigenspace / low-energy assignment), and the verifier first runs the $O(m)$
  rounding then the Bravyi-Vyalyi CLH verifier. `thm:clh-in-np` is EXTERNAL (Bravyi-Vyalyi 2004,
  via the common-eigenspace problem CES for 2-local projectors); we do not implement it.
- **Bound / correctness spec:** Containment claim (no inequality to certify numerically beyond
  what the reduction already certifies). The activation condition is exactly
  $\gamma - 432\eps^{1/6} \ge 1/\poly(n)$, i.e. the rounded gap stays inverse-polynomial.
- **Cross-check / oracle:** Consistency with the QMA-hardness baseline (KKR @1180): 2-LH is
  QMA-complete down to $\gamma = O(m^{-c})$. The corollary says ACLH collapses to NP once
  $\gamma \gg \eps^{1/6}$ (precisely $\gamma - 432\eps^{1/6} \ge 1/\poly$). So for fixed
  inverse-poly $\gamma$, ACLH is NP (not QMA-hard) provided $\eps \ll (\gamma/432)^6$ — the
  almost-commuting structure removes quantum hardness. The boundary case $\eps$ so large that
  $\gamma - 432\eps^{1/6} < 1/\poly$ is exactly where the corollary stops applying.
- **Numerical precision notes:** Purely complexity-theoretic; no finite-precision numerics. The
  only "decision" is whether $\gamma - 432\eps^{1/6} \ge 1/\poly(n)$, a promise on the inputs.
- **Depends on:** `thm:aclh-to-clh-reduction` @1881 (invoked L1901), `thm:clh-in-np` @1186
  (Bravyi-Vyalyi, invoked L1901). Transitively `thm:transforming-hamiltonian` @1601 and
  `fact:weyl-corollary` @1042.
- **Used by:** This is the formal version of `InformalContainment` @281 (informal NP containment
  theorem). Headline NP-containment result; not used further in the body.
- **Risks / subtleties / suspected typos:** None substantive. The "admissible $\gamma$" footnote
  @1188 ($\gamma \ge 1/\poly(n)$) is exactly the condition the corollary imposes on $\gamma'$.

---

### prop:continuity — Proposition "Continuity of the Gibbs state" (statement L1925-L1931, proof cited from Capel_2025)
- **Statement (faithful):** Let $H, \hat H$ be Hermitian operators on a finite-dimensional
  complex vector space. Then for any inverse temperature $\beta > 0$,
  $$\| \rho_\beta(H) - \rho_\beta(\hat H) \|_1 \;\le\; e^{2\beta \|H - \hat H\|} - 1,$$
  where $\rho_\beta(H) = e^{-\beta H}/\Tr[e^{-\beta H}]$ is the Gibbs state (eq @1909-1911) and
  $\|\cdot\|_1$ is the trace norm. In particular, if $\|H - \hat H\| \le \ln(1+\delta)/2\beta$,
  then $\|\rho_\beta(H) - \rho_\beta(\hat H)\|_1 \le \delta$.
- **Proof:** Cited. Stated as "implicit in [Capel_2025, Proposition 15]" (L1924). EXTERNAL.
- **Algorithmic realization:** EXTERNAL cited continuity bound — we do not implement or reprove
  it. It can, however, be used as a NUMERICAL ORACLE in tests: for small $H, \hat H$, compute
  $\rho_\beta(H)$ and $\rho_\beta(\hat H)$ by exact matrix exponential and check the trace-norm
  inequality directly. The "in particular" clause is elementary algebra: set
  $\|H-\hat H\| = \ln(1+\delta)/2\beta$, then $e^{2\beta\|H-\hat H\|} - 1 = e^{\ln(1+\delta)} - 1
  = \delta$.
- **Bound / correctness spec:** Test asserts $\|\rho_\beta(H) - \rho_\beta(\hat H)\|_1 \le
  e^{2\beta\|H-\hat H\|} - 1$ on random Hermitian pairs, and the implication
  $\|H-\hat H\| \le \ln(1+\delta)/2\beta \Rightarrow \|\rho_\beta(H)-\rho_\beta(\hat H)\|_1 \le \delta$.
- **Cross-check / oracle:** At $H = \hat H$: RHS $= e^0 - 1 = 0$, LHS $= 0$. Monotone increasing
  in $\beta$ and in $\|H-\hat H\|$ as expected (high $\beta$ / large perturbation -> looser
  bound). For small $\|H-\hat H\|$, $e^{2\beta\|H-\hat H\|}-1 \approx 2\beta\|H-\hat H\|$
  (linear regime).
- **Numerical precision notes:** For large $\beta$ the exponent $2\beta\|H-\hat H\|$ overflows;
  the bound becomes vacuous ($\ge$ the trace-norm cap of $2$) well before that. Computing
  $\rho_\beta$ via dense matrix exponential is fine only for small dimension; this is a test
  oracle, not part of the rounding algorithm.
- **Depends on:** [Capel_2025, Proposition 15] (EXTERNAL).
- **Used by:** `thm:gibbs-reduction` (unlabelled) @1935 (invoked at L1948).
- **Risks / subtleties / suspected typos:** The "in particular" uses $\delta$ as the bound;
  the Gibbs reduction theorem @1935 instantiates it with $\delta/2$ in place of $\delta$
  (so the condition becomes $\|H-\hat H\| \le \ln(1+\delta/2)/2\beta$, giving error $\delta/2$).
  Keep the two $\delta$'s distinct — see Gibbs theorem below.

---

### thm:gibbs-reduction — Theorem (UNLABELED) "Gibbs sampling ACLH -> commuting reduction" (statement L1935-L1941, proof L1942-L1952 inline)
- **Handle:** The .tex `\begin{theorem}` at L1935 has NO `\label`. Assign the handle
  `thm:gibbs-reduction` (per registry). Any code/cross-reference must use this synthetic handle
  and cite L1935.
- **Statement (faithful):** Let $H = \sum_{i=1}^m h_i$ be an $\eps$-almost-commuting $2$-local
  qubit Hamiltonian with $\|[h_i,h_j]\| \le \eps$ for all $i,j$. Then for any inverse temperature
  $\beta > 0$ and precision $\delta > 0$ such that
  $$216\,m\,\eps^{1/6} \;\le\; \ln\!\Big(1 + \frac{\delta}{2}\Big)\Big/2\beta
  \qquad (\text{eq:paramrters @1938}),$$
  there exists a reduction from $(H,\beta,\delta)$-Gibbs sampling to $(\hat H,\beta,\delta/2)$-Gibbs
  sampling for a $2$-local commuting qubit Hamiltonian $\hat H$. Moreover, if the Gibbs sampler for
  $\hat H$ runs in time $T$, the resulting Gibbs sampler for $H$ runs in time $T + O(m)$.
  (The $(H,\beta,\delta)$-Gibbs sampling task is: output $\rho$ with $\|\rho - \rho_\beta(H)\|_1
  \le \delta$, L1913-L1916.)
- **Proof:** L1942-L1952, inline. Steps:
  1. Apply `thm:transforming-hamiltonian` @1601 to $H$ to get a 2-local commuting qubit $\hat H$
     with $\|H - \hat H\| \le 216 m\eps^{1/6}$ (the rounding step, deterministic, $O(m)$ time).
  2. Run a successful $(\hat H,\beta,\delta/2)$-Gibbs sampler to get $\rho$ with
     $\|\rho - \rho_\beta(\hat H)\|_1 \le \delta/2$.
  3. Triangle inequality:
     $\|\rho - \rho_\beta(H)\|_1 \le \|\rho - \rho_\beta(\hat H)\|_1 + \|\rho_\beta(\hat H) - \rho_\beta(H)\|_1$.
  4. First term $\le \delta/2$ (sampler assumption). Second term: by `prop:continuity` @1925,
     $\|\rho_\beta(\hat H) - \rho_\beta(H)\|_1 \le e^{2\beta\|H-\hat H\|} - 1$.
  5. Parameter condition eq:paramrters $\Rightarrow 2\beta\|H-\hat H\| \le 2\beta \cdot 216 m\eps^{1/6}
     \le \ln(1+\delta/2)$, so $e^{2\beta\|H-\hat H\|} - 1 \le \delta/2$. Total $\le \delta/2 + \delta/2 = \delta$.
  6. Rounding is deterministic and $O(m)$, so total runtime is $T + O(m)$.
- **Algorithmic realization:** The reduction = run the $O(m)$ rounding algorithm of the main
  theorem to produce $\hat H$ (two-stage snapping), then hand $\hat H$ to a black-box commuting
  Gibbs sampler at precision $\delta/2$. Inputs: $(H,\beta,\delta,\eps,m)$. Output: a sampling
  procedure for $\rho \approx \rho_\beta(H)$. The Gibbs sampler itself is a black box (not
  implemented here); `prop:continuity` is EXTERNAL (Capel). The rounding is already constructive.
- **Bound / correctness spec:** Under eq:paramrters $216 m\eps^{1/6} \le \ln(1+\delta/2)/2\beta$,
  asserts: (a) $\|H - \hat H\| \le 216 m\eps^{1/6}$ (main theorem); (b) the composed sampler
  achieves $\|\rho - \rho_\beta(H)\|_1 \le \delta$; specifically the Capel step contributes
  $\le \delta/2$ and the inner sampler contributes $\le \delta/2$.
- **Cross-check / oracle:** Self-consistency of the constant: instantiating `prop:continuity`'s
  "in particular" clause with target $\delta/2$ requires $\|H-\hat H\| \le \ln(1+\delta/2)/2\beta$,
  which is exactly eq:paramrters with $\|H-\hat H\|$ replaced by its upper bound $216 m\eps^{1/6}$.
  The two halves $\delta/2 + \delta/2 = \delta$ partition the budget. At $\eps=0$:
  $\|H-\hat H\|=0$, condition holds for all $\beta,\delta$, and $\rho_\beta(\hat H)=\rho_\beta(H)$
  so a $\delta/2$-sampler for $\hat H$ already gives a $\delta/2 \le \delta$ sampler for $H$.
- **Numerical precision notes:** The parameter window shrinks fast: $\eps \le
  \big(\ln(1+\delta/2)/(432 m\beta)\big)^6$, i.e. the admissible commutator error decays like the
  6th power of the (tiny) RHS. For large $\beta$ (low temperature) or large $m$, the usable $\eps$
  is extremely small. No finite-precision branch issues beyond those inside the rounding algorithm.
- **Depends on:** `thm:transforming-hamiltonian` @1601 (rounding + $\|H-\hat H\|\le 216m\eps^{1/6}$,
  invoked L1943), `prop:continuity` @1925 (Capel continuity, invoked L1948).
- **Used by:** Remark @1953 notes this reduction can be composed with [hwang2025..., Theorem 9]
  to reduce (certain) almost-commuting Gibbs sampling to classical Hamiltonians. Otherwise
  terminal (last result of the subsection). This is an application of the main theorem; nothing
  in the body depends on it.
- **Risks / subtleties / suspected typos:** (i) eq label is "eq:paramrters" (typo for
  "parameters") at L1937 — cosmetic, but cite it verbatim if referencing. (ii) The theorem has
  NO `\label` (synthetic handle `thm:gibbs-reduction`). (iii) The two precisions $\delta$ (outer,
  for $H$) and $\delta/2$ (inner, for $\hat H$) and the $\delta/2$ inside the log must be tracked;
  the proof relies on $\ln(1+\delta/2)$, not $\ln(1+\delta)$, so the budget split is tight.
  (iv) Hypothesis says $h_i$ unit-norm 2-local qubit ($\|[h_i,h_j]\|\le\eps$) — matches main
  theorem's hypotheses; the implicit $0<\eps\le1$ is needed for $\eps^{1/6}$ to be the rounding
  rate.

---

### lem:com-ham-fast — Lemma "fast simulation of commuting Hamiltonians" (statement L1959-L1965, proof L1966-L1973 inline, folklore)
- **Statement (faithful):** Suppose $H = \sum_{i=1}^m h_i$ is an $O(1)$-local commuting
  Hamiltonian on $n$ qubits, with $m = \Omega(n)$, and $\delta > 0$. Then there exists a unitary
  quantum circuit on $n$ qubits of gate complexity
  $$O\big(m\,\poly(\log(m/\delta),\,\log t)\big)$$
  implementing a unitary $U$ with $\|U - e^{iHt}\|_\infty \le \delta$. Moreover, this circuit can
  be computed from a classical description of $H$ and $t$ in classical time scaling as
  $$O\big(m\,\poly(\log\tfrac{1}{m\delta},\,\log t)\big).$$
- **Proof:** L1966-L1973, inline (folklore). Steps:
  1. Commutativity $\Rightarrow$ the exponential factorizes:
     $e^{iHt} = e^{i\sum_i h_i t} = \prod_{i=1}^m e^{i h_i t}$ (L1968). So it suffices to
     simulate each local $e^{i h_i t}$.
  2. Each $h_i$ acts on $O(1)$ qubits, so $e^{i h_i t}$ is a constant-dimensional unitary;
     compute it to finite precision and synthesize it from elementary gates via the
     Solovay-Kitaev theorem in the algorithmic form of [dawson2006solovay].
  3. Error budgeting (L1972): to get total error $\delta$, simulate each $e^{i h_i t}$ to error
     $\delta/m$; for $k$-local $h_i$ compute each matrix entry of $e^{i h_i t}$ to error
     $\delta/100 m k^2$ (so the computed matrix is $\le \delta/100m$ in operator norm from the
     true one), then Solovay-Kitaev-synthesize the resulting unitary to error $\delta/100m$.
     Plugging into [dawson2006solovay] yields the claimed gate and time complexities.
- **Algorithmic realization:** Constructive. For each commuting local term: (a) compute the
  $O(1)\times O(1)$ matrix exponential $e^{i h_i t}$ to entrywise error $\delta/100 m k^2$
  (closed-form / dense expm on a $2^k \times 2^k$ matrix); (b) apply Solovay-Kitaev
  (Dawson-Nielsen) to compile it into elementary gates to error $\delta/100m$. Concatenate over
  $i=1..m$. The matrix-exponential step is a small dense numerical primitive (NOT the
  $2\times2$ Hermitian eigendecomposition used by the rounding algorithm — it is $e^{ih_i t}$).
  Solovay-Kitaev / Dawson-Nielsen is EXTERNAL cited (we rely on it, do not implement gate
  synthesis). The factorization $\prod_i e^{ih_i t}$ holds ONLY because the $h_i$ commute —
  this is exactly what the rounding buys.
- **Bound / correctness spec:** Test asserts $\|U - e^{iHt}\|_\infty \le \delta$ (with $U$ the
  product of synthesized local unitaries), and that gate count $= O(m\,\poly(\log(m/\delta),\log t))$.
  The factorization identity $e^{iHt} = \prod_i e^{ih_i t}$ is an exact equality oracle when
  $[h_i,h_j]=0$ for all $i,j$.
- **Cross-check / oracle:** Decisive oracle: the factorization $e^{i\sum_i h_i t} = \prod_i e^{ih_i t}$
  holds iff all $[h_i,h_j]=0$. Verify on a commuting set (equality to machine precision) and
  confirm it FAILS on a non-commuting set (the product differs from the true exponential by
  $O(t^2 \|[h_i,h_j]\|)$ — Lie product / BCH). This sharply distinguishes the commuting case the
  lemma requires.
- **Numerical precision notes:** Error budget is split per-term ($\delta/m$) and per-matrix-entry
  ($\delta/100 m k^2$). The $1/100$ slack and $k^2$ factor absorb the accumulation across the
  $\le 4^k$ entries of a $2^k\times2^k$ matrix. For $k=O(1)$ this is constant overhead. Matrix
  exponential of a small Hermitian-times-$i$ argument is well-conditioned; the main precision
  risk is the per-entry rounding feeding Solovay-Kitaev, handled by the $\delta/100m$ targets.
- **Depends on:** [dawson2006solovay] (Solovay-Kitaev algorithmic form, EXTERNAL); the underlying
  Solovay-Kitaev theorem. No paper-internal dependency (folklore).
- **Used by:** `sketch:ham-sim` @1975 (provides $C_A$, the simulation of $e^{-iH'/\alpha_B}$ /
  $e^{-iH't}$, invoked L1985).
- **Risks / subtleties / suspected typos:** (i) L1964 "computed form a classical description"
  — typo for "computed from". (ii) L1972 "operartor norm" — typo for "operator norm". (iii) The
  classical time bound L1964 is written $O(m\,\poly(\log\frac{1}{m\delta},\log t))$ while the gate
  complexity L1961 is $O(m\,\poly(\log(m/\delta),\log t))$; the arguments of the polylog differ
  in form ($\frac{1}{m\delta}$ vs $m/\delta$) — both are polylog and the distinction is cosmetic.
  (iv) Norm is $\|\cdot\|_\infty$ (operator/spectral norm) here, consistent with the paper-wide
  operator-norm convention.

---

### sketch:ham-sim — Sketch "faster Hamiltonian simulation via interaction picture" (L1975-L1989, sketch)
- **Statement (faithful):** A method to speed up Hamiltonian simulation for approximately
  commuting Hamiltonians. The rounding gives a decomposition
  $$H = H' + \Delta,$$
  where $H'$ is a commuting Hamiltonian with $\|H'\| := \alpha_A \le m$, and $\Delta$ is a local
  Hamiltonian with $\|\Delta\| := \alpha_B \le 216\,m\,\eps^{1/6}$; both $H'$ and $\Delta$ are
  efficiently computable from $H$. Assuming a block encoding of $\Delta/\alpha_B$ with gate
  complexity $T_{\text{block}}$, the Low-Wiebe interaction-picture algorithm [low2018hamiltonian,
  Theorem 7] (with $H'$ as the "fast" part, $\Delta$ as the "slow" part) gives gate complexity
  $$O\big(\alpha_B\, t\, (C_B + C_A)\,\polylog(t(\alpha_A + \alpha_B)/\delta)\big),$$
  where $C_B = T_{\text{block}}$ (block encoding of $\Delta/\alpha_B$) and
  $C_A = O(m\,\poly(\log(m/\delta),\,\log\alpha_B^{-1}))$ (simulation of $e^{-iH'/\alpha_B}$ to
  error $\delta$, via `lem:com-ham-fast`). Ignoring polylog factors, the total gate complexity is
  $$\tilde O\big(m\,(T_{\text{block}} + m)\,\eps^{1/6}\,t\big).$$
- **Proof:** L1975-L1989, sketch (the paper explicitly says "We will now sketch", L1975).
  Steps: (1) note the oracle-vs-explicit model mismatch — Hamiltonian-simulation algorithms
  assume oracle/block-encoding access $(\bra0\otimes I)O_H(\ket0\otimes I)\propto H$, but the
  rounding needs explicit classical input; so the block-encoding size $T_{\text{block}}$ is left
  as a parameter (L1975). (2) Write $H = H' + \Delta$ from the rounding (L1977-L1979), with the
  norm bounds. (3) Apply Low-Wiebe Theorem 7 with the commuting $H'$ as fast part and $\Delta$ as
  slow part. (4) Substitute $C_A$ from `lem:com-ham-fast` and $C_B = T_{\text{block}}$; the
  prefactor scales with $\alpha_B \le 216 m\eps^{1/6}$, giving the final $\tilde O(m(T_{\text{block}}+m)\eps^{1/6}t)$.
- **Algorithmic realization:** The rounding is constructive (computes $H' = \hat H$ and $\Delta =
  H - \hat H$ in $O(m)$ time; $\|\Delta\| \le 216 m\eps^{1/6}$ from the main theorem). The
  commuting part $H'$ is simulated by `lem:com-ham-fast` (constructive, our scope). The
  interaction-picture composition is EXTERNAL: Low-Wiebe [low2018hamiltonian, Theorem 7] is
  used in "essentially a black-box way" (L1956) and is NOT implemented. The block encoding of
  $\Delta/\alpha_B$ is an assumed primitive with cost $T_{\text{block}}$ (a parameter, not
  constructed here). So: rounding (ours) + commuting-sim (ours, `lem:com-ham-fast`) + Low-Wiebe
  (external) + block-encoding (assumed).
- **Bound / correctness spec:** The headline complexity claim is
  $\tilde O(m(T_{\text{block}}+m)\eps^{1/6}t)$. The load-bearing inequality that makes this a
  speedup is $\|\Delta\| = \alpha_B \le 216 m\eps^{1/6}$ (from the main theorem) — the complexity
  scales in $\alpha_B$ (the rounding error), NOT in $\|H\|$. A test would assert
  $\|H - H'\| \le 216 m\eps^{1/6}$ and $\|H'\| \le m$ (so $\alpha_A \le m$, $\alpha_B \le
  216 m\eps^{1/6}$); the gate-count formula is taken from the external theorem.
- **Cross-check / oracle:** The decomposition oracle: $H' + \Delta = H$ exactly (so $\Delta =
  H - \hat H$), $H'$ exactly commuting, $\|\Delta\| \le 216 m\eps^{1/6}$. At $\eps=0$:
  $\Delta = 0$, $\alpha_B = 0$, and the simulation reduces to `lem:com-ham-fast` for $H' = H$
  directly (the interaction-picture correction vanishes) — the cleanest degenerate check.
- **Numerical precision notes:** The bound $\|H'\| := \alpha_A \le m$ uses $\|\hat h_I\| \le
  \|h_I\| + 216\eps^{1/6}$ over $m$ terms (each $\le 1$, plus rounding); the paper states
  $\alpha_A \le m$ directly. The Low-Wiebe prefactor $\alpha_B$ being small is the entire point;
  if rounding were sloppy ($\alpha_B$ near $m$) the speedup disappears. The block-encoding cost
  $T_{\text{block}}$ is exogenous.
- **Depends on:** `thm:transforming-hamiltonian` @1601 ($H = H' + \Delta$, $\|\Delta\| \le
  216 m\eps^{1/6}$, $\|H'\| \le m$; invoked L1977-L1979), `lem:com-ham-fast` @1959 (gives $C_A$,
  invoked L1985), [low2018hamiltonian, Theorem 7] (EXTERNAL, interaction-picture algorithm).
- **Used by:** Terminal (last block of the paper body, L1989, before bibliography). Application
  only; nothing depends on it.
- **Risks / subtleties / suspected typos:** (i) This is a SKETCH, not a theorem — no formal
  statement/label. Treat the complexity bound as informal. (ii) L1956 "we use can use" — typo
  for "we can use". (iii) The bound $\|H'\| := \alpha_A \le m$ is asserted without re-derivation;
  with $\|\hat h_I\| \le 1 + 216\eps^{1/6}$ the naive bound is $m(1 + 216\eps^{1/6})$, not $m$ —
  so "$\le m$" is an informal/leading-order claim. FINDINGS candidate. (iv) $C_A$ at L1985 is
  written as simulation of $e^{-iH'/\alpha_B}$ in the bullet but the parenthetical (and Low-Wiebe
  requirement) refers to $e^{-iH't}$ scaling as $O(t\log^\gamma(t/\eta))$; both are covered by
  `lem:com-ham-fast`, but the $1/\alpha_B$ vs $t$ time argument is glossed. (v) The whole
  subsection assumes a block-encoding of $\Delta/\alpha_B$ exists with cost $T_{\text{block}}$ —
  a load-bearing assumption that sits outside the explicit-input model the paper otherwise uses.

---

## Dependencies OUT / Dependencies INTO this region

- **OUT** (results here used by later shards): NONE. Section 6 is the final body section; no
  later result in the paper depends on it. `corollary:NP-Containment` @1896 is the formal version
  of the informal `InformalContainment` @281 (Shard A / Introduction). The Gibbs remark @1953
  points to an external follow-up [hwang2025gibbsstatepreparationcommuting, Theorem 9].

- **INTO** (results from outside cited here):
  - `thm:transforming-hamiltonian` @1601 (Shard E, main theorem) — used by
    `thm:aclh-to-clh-reduction` @1885, `thm:gibbs-reduction` @1943, `sketch:ham-sim` @1977.
  - `fact:weyl-corollary` @1042 (Preliminaries / Shard B) — used by
    `thm:aclh-to-clh-reduction` @1885.
  - `thm:clh-in-np` @1186 (Preliminaries, EXTERNAL Bravyi-Vyalyi) — used by
    `corollary:NP-Containment` @1901.
  - Definitions `defn:k-LH` @1106, ACLH @1129, CLH @1120, $\NP$ @1140 (Preliminaries) — used
    throughout Section 6.1.
  - `lem:com-ham-fast` @1959 (this shard, internal) — used by `sketch:ham-sim` @1985.
  - `prop:continuity` @1925 (this shard, EXTERNAL Capel) — used by `thm:gibbs-reduction` @1948.
  - EXTERNAL: [Capel_2025, Prop 15] (Gibbs continuity); [bravyi2004..., Lemma 5 + Theorem 3]
    (CLH in NP); [dawson2006solovay] / Solovay-Kitaev (gate synthesis); [low2018hamiltonian,
    Theorem 7] (interaction-picture simulation); [Watrous_2018, Theorem 6.12] (contractivity of
    positive unital maps, cited at L1867 just before this region, in `lemma:double-extra-cheese`);
    [hwang2025gibbsstatepreparationcommuting, Theorem 9] (downstream Gibbs composition, @1953);
    [kkr] (QMA-completeness baseline, @1180, for contrast not dependency).

## Open questions / escalations
1. `thm:aclh-to-clh-reduction` @1882 states "$0 \le \eps \le 1$" but the main theorem @1606
   requires "$0 < \eps \le 1$". The $\eps=0$ case is trivially fine (identity rounding,
   $\gamma'=\gamma$) but the hypothesis ranges do not match. Confirm whether implementation
   should accept $\eps=0$ in the reduction wrapper (recommend: yes, special-case it as identity).
2. `sketch:ham-sim` asserts $\|H'\| := \alpha_A \le m$ (L1978) without derivation; with
   $\|\hat h_I\| \le 1 + 216\eps^{1/6}$ the rigorous bound is $m(1+216\eps^{1/6})$. Is "$\le m$"
   intended as leading-order, or is there a normalization making it exact? Flag as FINDINGS;
   since it is inside a sketch, low priority, but the speedup claim depends only on $\alpha_B$
   being small, so it does not affect the headline.
3. The Gibbs reduction theorem @1935 is UNLABELED in the .tex. We adopt the synthetic handle
   `thm:gibbs-reduction` (per registry). Any implementation reference must note the source line
   L1935, since there is no `\ref`-able label.
4. Typos to log: L1937 `\label{eq:paramrters}` (parameters); L1956 "we use can use"; L1964
   "computed form"; L1972 "operartor norm". All cosmetic; none affect correctness.
