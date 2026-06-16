# PROFILING.md — rounding-almost-commuting

> The performance counterpart to the algorithm docs and shards. Records, with
> concrete numbers, where the time goes, what the double path buys over the
> certified arb path, and the Law-4 audition slate per primitive. House style
> (CLAUDE.md Rule 12): concrete numbers only, no adjectives; measured vs
> estimated labeled distinctly; external claims cite a source. Companion to bead
> epic **`rac-3md`** (the bench corpus).
>
> Methodology: 6 bench executables (`bench/bench_*.c`) run under
> `ctest -L bench` in `build-parity`, plus a full serial `ctest` hot-path
> ranking of the test suite. Every quantitative claim below cites the
> `bench/bench_*.c` (or the ctest run) that produced it. No invented figures.
> Numbers captured 2026-06-16 on the hardware in §0; single-machine timings
> jitter run-to-run by ~10-20% (compare the two `bench_opnorm` runs in §3b:
> n=8 ratio 161.6 vs 182.2), so trust the ORDERS OF MAGNITUDE and the TRENDS,
> not the third significant figure.

## 0. Hardware / build under test

- **CPU**: 13th Gen Intel Core i7-1365U (Raptor Lake-U), 10 physical cores
  (2 P + 8 E) / 12 threads, base ~1.8 GHz / turbo up to 5.2 GHz, **AVX2 + FMA,
  no AVX-512** (`lscpu` flags: `avx avx2 fma sse4_1 sse4_2 vaes vpclmulqdq`),
  L1d 352 KiB total, **L2 6.5 MiB (4 instances), L3 12 MiB shared**. Native
  Linux 6.8.0-124 (Ubuntu 24.04), NOT WSL2 — hardware PMU is in principle
  available, but all attribution below is wall-clock (`clock_gettime
  (CLOCK_MONOTONIC)` via `bench/rac_bench.h`), not `perf`.
- **Numerical stack**: FLINT 3.0.1 (arb/acb/mag inside it, `libflint.so.18`),
  **reference netlib BLAS + LAPACK** (the Debian/Ubuntu `libblas3`/`liblapack3`
  default) + LAPACKE. gcc 13.3.0.
- **Build** (`build-parity`, CMake `RelWithDebInfo`): `-O2 -g -std=c11`,
  **`-DNDEBUG` stripped** by the top `CMakeLists.txt` (asserts stay live — a
  correctness choice, CLAUDE.md Rule 4; verified: the bench `flags.make` reads
  `C_FLAGS = -O2 -g -std=c11 -Wall -Wextra -Wpedantic -Wshadow
  -Wstrict-prototypes`, no `NDEBUG`). No `-march=native`, no LTO,
  single-threaded (`flint_set_num_threads` never called → FLINT default 1).
  Benches add `-D_POSIX_C_SOURCE=200809L` (for `clock_gettime` under `-std=c11`)
  and `-Ibench` (for `rac_bench.h`), nothing else.

## 1. The two-worlds framing (the central finding)

There are two disjoint number paths with **different levers**, exactly as in the
sibling — but rac sits in the OPPOSITE size regime, which inverts the
conclusions.

| | **Double path** (`_d`, the prec=53 anchor) | **Arb path** (`_arb`, certified) |
|---|---|---|
| Backs | `rac_round_hamiltonian_d` (the headline pipeline), the prec=53 cross-checks, the Julia default | the bound-certification ladder (every lemma inequality + the end-to-end `216 m eps^{1/6}`) |
| Arithmetic | LAPACKE `zheev` (n≥4) / closed-form 2x2; reference netlib BLAS | pure FLINT ball arithmetic (GMP/MPFR limbs) — **never touches BLAS** |
| Dominant cost | a small Hermitian eig: 2x2 (closed form), 4x4/8x8 (`zheev`) | the same eig as a certified enclosure (`acb_mat_approx_eig_qr` seed + `acb_mat_eig_global_enclosure`) |
| Lever | none needed — it is the floor (10s-100s of ns at 2x2, µs at n≤32) | **precision** (§3c) and **algorithm choice** (NOT BLAS, NOT threads) |

**Consequence and contrast with the sibling.** AIC's drivers are arb on
**n²×n² superoperators** (one arb op = minutes at d=16), so its whole
PROFILING.md is an arb-path-parallelism-and-precision story and the double path
is irrelevant. rac is the inverse: the matrices are **2x2, 4x4, 8x8** (a
2-local qubit Hamiltonian; the largest dense op is the 8x8 commutator lift in
`thm:comm-propagates-down`, main.tex:1534). At those sizes the DOUBLE path is
the product (`rac_round_hamiltonian_d` rounds a 63-term chain in 2.8 ms, §3d)
and the arb path is the CERTIFICATE, run offline in the test suite. The
arb/double penalty is real (13x at 2x2, ~490x at n=32; §3b) but the absolute
arb cost is small (sub-ms at n≤8), so there is no minute-scale driver to
parallelize and **no OpenBLAS / `flint_set_num_threads` / `-march` campaign is
warranted** at these sizes — the levers that dominated the sibling are moot here.

## 2. Hot-path ranking (measured — full serial `ctest`, 2026-06-16)

Source: `ctest --test-dir build-parity -LE bench -j1` (the test suite, benches
excluded). Summed test wall **12.99 s** (serial). All 24 tests:

| rank | test (driver exercised) | wall (s) | % of suite |
|---|---|---|---|
| 1 | `test_opnxn` (`rac_opnxn_opnorm_herm_{d,arb}`, the n×n op-norm) | **2.26** | 17.4% |
| 2 | `test_round` (`rac_round_hamiltonian_{d,arb}`, the headline) | **1.91** | 14.7% |
| 3 | `test_comm_propagates` (`rac_comm_propagates`, thm:comm-propagates-down) | **1.66** | 12.8% |
| 4 | `test_transitivity_almost` (`lem:transitivity-almost`) | **1.30** | 10.0% |
| 5 | `test_double_cheese` (`lemma:double-extra-cheese`, multi-qubit pinch) | **1.19** | 9.2% |
| 6 | `test_weyl` (`lem:spectral-stab` / Weyl, cited) | 1.06 | 8.2% |
| 7 | `test_transitivity` (`lem:transitivity`) | 0.71 | 5.5% |
| 8 | `test_aclh` (`thm:aclh-to-clh-reduction`) | 0.63 | 4.8% |
| 9 | `test_opnorm_orthog` (`lem:opnorm-orthog-components`) | 0.47 | 3.6% |
| 10 | `test_op_norm_ptrace` (`fact:op-norm-ptrace`) | 0.40 | 3.1% |
| 11 | `test_gibbs` | 0.23 | 1.8% |
| 12 | `test_op4x4` | 0.21 | 1.6% |
| 13 | `test_hamsim` | 0.19 | 1.5% |
| 14 | `test_commutator_tri` | 0.16 | 1.2% |
| 15 | `test_comham` | 0.14 | 1.1% |
| 16 | `test_pinch` | 0.12 | 0.9% |
| 17 | `test_gapped_pauli` | 0.08 | 0.6% |
| 18 | `test_snap_2local` | 0.06 | 0.5% |
| 19 | `test_pauli` | 0.06 | 0.5% |
| 20 | `test_npc` | 0.06 | 0.5% |
| 21 | `test_simdiag` | 0.04 | 0.3% |
| 22 | `test_qubit2x2` | 0.03 | 0.2% |
| 23 | `test_snap` | 0.02 | 0.2% |
| 24 | `test_smoke` | 0.00 | 0.0% |

**Top 5 = 8.32 s = 64% of the suite.** All five share one engine: the certified
**arb Hermitian op-norm / eig** (`test_opnxn` is it directly; round /
comm_propagates / double_cheese / transitivity_almost all call it on 4x4 and 8x8
lifts to certify a commutator norm). The whole suite is 13 s serial — the
test cost is the arb certification of small matrices, exercised many times, not
any single heavy driver. This is a different profile from the
sibling, whose top-4 took 667 s (48%) and bottomed out in a recursive C*-algebra
build.

> NOTE (CLAUDE.md Rule 2): these are *test-harness* wall times — a proxy for the
> library hot paths. The arb op-norm dominates because every commutator-norm
> certification routes through it; the per-call cost is in §3b/§3c.

## 3. Measured primitive costs

### 3a. The Layer-0/1 leaves (`bench/bench_qubit2x2.c`, fixed well-gapped 2x2)

The primitives called O(m) times per `thm:transforming-hamiltonian` run (one per
term, two snapping rounds). prec=53; double at 2e6 iters, arb at 2e4 iters.

| op | double (ns/op) | arb@53 (ns/op) | arb/double |
|---|---|---|---|
| 2x2 Hermitian eig + Π_min (`rac_2x2_herm_eig`) | 67.97 | 1297.6 | **19.1×** |
| gap Δ(A) (`rac_2x2_gap_d`, double-only) | 57.60 | — | — |
| Hermitian op-norm (`rac_2x2_opnorm_herm_d`, double-only) | 62.47 | — | — |
| pinch 𝒫_A(B) (`rac_2x2_pinch`) | 187.0 | 8015.7 | **42.9×** |
| snap 𝒮(B)=λ_max I (`rac_2x2_snap`) | 66.70 | 853.96 | **12.8×** |

The double leaves are 58-187 ns — the pipeline's hot-loop floor. pinch is the
priciest double leaf (187 ns: it forms Π, then ΠBΠ + (I−Π)B(I−Π)) and the
widest arb gap (42.9×: the arb pinch builds the certified projector AND two
certified 2x2 products). snap is the cheapest arb (12.8×: one eig, one scalar×I).

### 3b. Double vs arb op-norm, per n — the rac analogue of AIC's 58-149× table

Source: `bench/bench_opnorm.c`, well-separated Hermitian spectrum,
`rac_opnxn_opnorm_herm_d` (LAPACKE `zheev`) vs `_arb` (`acb_mat_approx_eig_qr`
seed + `acb_mat_eig_global_enclosure`), prec=53. **The penalty widens with n**,
and faster than the sibling's did:

| n | double eig (ns/op) | arb@53 eig (ns/op) | ratio |
|---|---|---|---|
| 2 | 1622 | 21 324 | 13.1× |
| 4 | 3483 | 223 495 | 64.2× |
| 8 | 9973 | 1 817 100 | 182.2× |
| 16 | 41 456 | 11 464 269 | 276.5× |
| 32 | 151 339 | 74 518 629 | **492.4×** |

(AIC's `bench_latd.c` measured 58× at n=4 → 149× at n=32; rac's arb path widens
harder — 64× → 492× — because rac's arb op-norm runs the full
`approx_eig_qr` + `global_enclosure` certification, where AIC's used a single
Miyajima `global_enclosure` pass.) **The load-bearing fact**: the certification
budget for the 8x8 commutator lifts (the round / comm_propagates hot path, §2)
is ~1.8 ms per certified op-norm at n=8, the size that actually appears. The
n=16/32 rows are headroom probes, not on the 2-local critical path.

The growth is asserted in the bench (`opnorm_ratio_growth`: small_n2=13.1 <
large_n32=492.4, fail-loud).

### 3c. Precision is the arb-path cost knob (`bench/bench_opnorm.c`, n=16)

The precision sweep at a fixed size — the rac analogue of AIC PROFILING.md §3c.
prec is the central arb lever: the arb path is BLAS-independent, so cost is set
by mantissa width, not dimension. Two numbers per rung — ns/op (cost) AND the
certified ball radius `mag_get_d(arb_radref(·))` (tightness):

| prec | ns/op | × prev | ball radius |
|---|---|---|---|
| 53 | 10 973 305 | — | 8.81e-13 |
| 128 | 16 621 424 | 1.51× | 2.41e-35 |
| 256 | 32 678 096 | 1.97× | 6.41e-74 |
| 512 | 45 513 787 | 1.39× | 6.30e-151 |

**512/53 cost ≈ 4.15×; ~1.5-2× per doubling.** The ball tightens by ~138
decades over the same span (8.8e-13 → 6.3e-151). Adaptive precision (compute
low, certify the ball, bump only on a straddle) is therefore a 2-4× lever
wherever a prec=53 ball is already wide enough — the canonical arb idiom
([Johansson, *Using ball arithmetic*](https://flintlib.org/doc/using.html): the
guess-and-verify precision-doubling loop keyed on `acb_rel_accuracy_bits`).
Both monotonicities are asserted in the bench (`opnorm_prec_sweep`: cost up,
radius down from prec=53 to prec=512, fail-loud).

### 3d. The headline pipeline scales O(m) (`bench/bench_round.c`)

The paper states `thm:transforming-hamiltonian` runs in classical deterministic
O(m) (main.tex:1620). `rac_round_hamiltonian_d` on a path/chain Hamiltonian
(m = n−1 edges, consecutive terms share one qubit → an 8x8 lift in the verifier)
at a FIXED eps = 1e-3 (so the bound 216·eps^{1/6} = 68.31 is constant across
sizes; only m varies):

| m | µs/op (whole H) | µs/term | × vs m=3 |
|---|---|---|---|
| 3 | 89.0 | 29.7 | 1.00 |
| 7 | 203.6 | 29.1 | 2.29 |
| 15 | 610.7 | 40.7 | 6.86 |
| 31 | 1394.9 | 45.0 | 15.68 |
| 63 | 2808.2 | 44.6 | 31.56 |

**The per-term cost is roughly flat (29.7 → 44.6 µs/term, a 1.5× drift over a
21× range in m), consistent with the O(m) claim** — the work is per-term plus a
per-pair commutator scan over adjacent edges. The whole-H time grows 31.6× for a
21× increase in m: mildly super-linear, attributable to the per-term cost rising
~1.5× from m=3 to m=15 (cache warm-up + the adjacent-pair verifier scan) then
flattening, NOT an O(m²) blow-up (m=31→63 doubles m and the µs/term is flat at
~45). The bench's CANARY line asserts each run stays in-hypothesis:
`max_term_err ≤ 68.31` (eq:overall-rounding-term-error) and `max_pair_comm ~
1e-16` (eq:exact-commutation) at every size, fail-loud — so the O(m) timing is
measured on runs that provably meet the theorem.

### 3e. The branch-free Pauli bridge (`bench/bench_pauli.c`, fixed 4x4, prec=53)

`rac_local_pauli_{decompose,recompose}` (algebra-fact-pauli-decomposition,
main.tex:1437) is an EXACT linear map with no degeneracy branch, so its
double-vs-arb ratio isolates pure ball-arithmetic overhead from the eig cost
that dominates §3b:

| op | double (ns/op) | arb@53 (ns/op) | arb/double |
|---|---|---|---|
| decompose (4x4 → 4 Pauli coeffs) | 260.4 | 7796.0 | 29.9× |
| recompose (4 coeffs → 4x4) | 281.4 | 6791.9 | 24.1× |

These are the cleanest arb-overhead numbers in rac: ~25-30× for branch-free 4x4
ball linear algebra, vs the 64-492× for the eig-bearing op-norm at the same/larger
sizes — the eig certification (`approx_eig_qr` + `global_enclosure`), not the ball
arithmetic per se, is what makes the op-norm path expensive.

### 3f. Near-threshold pinch + certified ball-radius blow-up (`bench/bench_threshold.c`)

The one place precision is load-bearing for a reason OTHER than dimension.
`thm:pinch` (main.tex:1221-1232) is the exact equality
`||B − 𝒫_A(B)|| = ||[B,A]|| / Δ(A)`, and the closed-form min-eigenspace
projector is `Π = (λ_max I − A)/Δ(A)` (src/rac_qubit2x2.c, main.tex:980-985), so
**both paths divide by the gap**. As Δ(A) → eta the denominator nears zero and
the certified ball of 𝒫_A(B) inherits the amplification. Rotated pivot (exact
gap Δ, generic eigenbasis so both error channels of `rac_pinch.h` fire),
prec=53, gap swept over 5 decades (all above the double envelope
√DBL_EPSILON ≈ 1.5e-8):

| gap Δ | arb pinch ns/op | ball radius | rad × Δ |
|---|---|---|---|
| 1e-1 | 8724 | 4.73e-15 | 4.73e-16 |
| 1e-2 | 8353 | 1.81e-14 | 1.81e-16 |
| 1e-3 | 8929 | 1.55e-13 | 1.55e-16 |
| 1e-4 | 8368 | 1.52e-12 | 1.52e-16 |
| 1e-5 | 9061 | 1.52e-11 | 1.52e-16 |

**Cost is flat in Δ (~8.4-9.1 µs/op — the closed-form pinch does the same work
regardless of gap); the certified RADIUS blows up ~10⁴× as Δ shrinks 10⁴×.**
The witness is `rad × Δ`: it is flat at 1.5e-16 to 4.7e-16 across the sweep
(`pinch_invDelta_law` ratio 3.11, asserted < 1e3) — a clean **1/Δ law, NOT
1/Δ²**, matching the `rac_pinch.h` operating-envelope analysis
(R(Δ) ~ ||B||·DBL_EPSILON/Δ). **prec is the lever that buys it back**: at the
worst gap Δ=1e-5, raising prec=53 → 256 tightens the ball from 1.52e-11 to
1.18e-72 (`pinch_prec_lever`, asserted fail-loud). This sets the certification
budget for STEP D of `rac_round_hamiltonian` (the global pinch): a pivot whose
gap sits just above eta = eps^{1/3} is the worst case, and the prec to hold a
target ball radius scales as ~log₂(1/Δ) extra bits.

## 4. Where the wins are (lever ranking)

Ranked by leverage × feasibility. Unlike the sibling, rac has no minute-scale
driver, so the ranking is short and most "big" levers are moot.

### L1 — Adaptive precision (the only material arb lever; 2-4×, §3c, §3f)

Wrap the certification ladder in guess-and-verify precision doubling keyed on
the ball radius (`mag_get_d(arb_radref(·))` / `acb_rel_accuracy_bits`), with a
hard prec cap that fails loud (Rule 4). The win is largest exactly where §3f
shows it is needed — the near-threshold pinch in STEP D — and where a prec=53
ball is already wide enough elsewhere it costs nothing. **[measured ceiling
~4.15× from the 512→53 span; realized win depends on how many sites are
prec-bound vs already-tight — measure per site before trusting.]**

### L2 — Faster certified primitives (the arb op-norm route, §3b)

The arb op-norm is `approx_eig_qr` seed + `global_enclosure` certify (§3b),
which is what widened rac's ratio to 492× vs the sibling's 149×. For *just*
λ_max-magnitude (which is all op-norm needs, ||H|| = max|λ_i|) a verified power
iteration + one O(n²) Weyl/Kato-Temple ball residual is cheaper than a full QR
eig — a Law-4 audition (§6). On the 2-local critical path the only sizes are
n ∈ {4, 8}, where the absolute arb cost is sub-2 ms, so this is a test-suite-speed
lever, not a product-speed one.

### L3 — Everything the sibling chased is moot here

No OpenBLAS campaign (the matrices are 2x2-8x8; LAPACKE `zheev` is the double
path and it is the floor, not a bottleneck — §3a/§3b show double at 10s-100s of
ns). No `flint_set_num_threads` (FLINT matrix code is single-threaded and "not
useful" below ~10⁴ digits, [Johansson 2019 §VI](https://arxiv.org/abs/1901.04289);
rac runs prec ≤ 512). No task-level parallelism need (the whole suite is 13 s
serial, §2). No `-march=native` (the time is inside precompiled libflint; the
sibling measured 0-7% noise from glue recompilation, §3e there). These are
recorded as DELIBERATELY-NOT-DONE so a future session does not re-open them.

## 5. Build / backend recommendations

- **BLAS**: keep **reference netlib** as the deterministic default (it feeds the
  double-vs-arb cross-check, which needs run-to-run determinism;
  multithreaded OpenBLAS has no reproducibility guarantee,
  [OpenBLAS #5267](https://github.com/OpenMathLib/OpenBLAS/issues/5267)). At
  rac's sizes (n ≤ 8 on the critical path) OpenBLAS would not Pareto-dominate
  anyway — the sibling measured it *slower* at n=32 and the double path is not a
  bottleneck here.
- **NEVER `-ffast-math`/`-Ofast` on any TU in the arb/ball path** — it enables
  `-fno-rounding-math`, letting the compiler fold FP under round-to-nearest and
  silently invalidate the certified enclosure
  ([Simon Byrne](https://simonbyrne.github.io/notes/fastmath/),
  [CGAL #3180](https://github.com/CGAL/cgal/issues/3180)). Hard rule; currently
  moot (build is `-O2`) but a guardrail for any future "speed up the glue" change.
- **Keep `-DNDEBUG` stripped** (§0): the asserts are the fail-loud guards
  (Rule 4) — the gap precondition for pinching, Hermiticity, ‖h‖ ≤ 1, eps ≤ 1,
  and every CANARY/RATIO bench assertion. Re-enabling NDEBUG silently disables
  the spec checks.
- **Threading / `-march`**: not warranted at these sizes (§4 L3).

## 6. Audition slate (Law 4 — keep candidates alive until a benchmark retires one)

| lever | candidate A (current) | candidate B | metric to decide | bench |
|---|---|---|---|---|
| 2x2 Hermitian eig | closed-form (`rac_2x2_herm_eig_d`, 68 ns) | LAPACKE_zheev | ns/op AND accuracy vs zheev oracle at small gap | `bench_qubit2x2.c` (closed form measured; zheev side TODO) |
| n×n op-norm (arb) | `approx_eig_qr` + `global_enclosure` | verified power iter + Weyl/Kato-Temple O(n²) residual | ns/op × ball tightness for λ_max-magnitude only | `bench_opnorm.c` (route A measured; route B TODO) |
| precision | fixed (prec passed in) | adaptive doubling keyed on ball radius | ns/op × cert-success rate | `bench_opnorm.c` §3c sweep is the cost model |
| pinch ball at small gap | full ball arithmetic at the caller's prec | adaptive prec ~ log₂(1/Δ) bits | ball radius held at fixed target vs ns/op | `bench_threshold.c` (cost-flat + 1/Δ law measured) |
| pinch+snap on a term | separate calls (current) | fused single-pass | ns/op on the round hot loop | `bench_round.c` (separate measured; fused TODO) |

**Retired / decided so far:**
- **2x2 eig closed form vs zheev**: the closed form is the double path floor
  (68 ns, `bench_qubit2x2.c`); a zheev 2x2 call carries LAPACKE setup overhead
  the §3a/§3b n=2 op-norm row already reflects (1622 ns at n=2 via the n×n
  zheev route vs 62 ns for the 2x2-specialized `rac_2x2_opnorm_herm_d`) — a ~26×
  gap that retires zheev for the 2x2 case on speed. Kept as the validation
  oracle (CLAUDE.md Law 2 double-path cross-check), not the hot path.

Candidates marked TODO are kept alive: no benchmark has retired them yet, and
none should be removed from this table until one does.

## 7. Profiling playbook

`clock_gettime(CLOCK_MONOTONIC)` (via `bench/rac_bench.h`) is the instrument:
the matrices are small and the per-op cost is ns-to-µs, so wall-clock over a
warmed loop is the right tool, not `perf`/callgrind (those would be dominated by
loop and timer overhead at this granularity). The discipline:

1. **Warm up outside the timer** (page-in, branch predictor, converge the arb QR
   seed) — every bench does one untimed call first.
2. **Iteration counts sized so the loop dominates timer granularity**: double at
   1e6-2e6, arb@53 at 2e4, arb@512 at 600 (the dearest rung still sub-minute).
3. **Assert an invariant, never "ran"** (Rule 5): every bench fails loud on a
   spec violation — the arb ball must contain the double value (`bench_opnorm`),
   arb must be slower than double (`bench_qubit2x2` RATIO), the CANARY bound must
   hold (`bench_round`), the 1/Δ law must hold (`bench_threshold`).
4. **Print the BENCH/CANARY/RATIO line BEFORE the assert** so a jitter-induced
   abort still leaves the numbers on stdout for inspection.
5. **Re-run for jitter**: single-machine timings drift ~10-20% (§ top note);
   compare runs, trust trends.

For deeper attribution if a hot path is ever found inside libflint (none is at
these sizes), the sibling's valgrind playbook applies (callgrind/DHAT on a
reduced corpus) — but at rac's 2x2-8x8 scale the §2-§3 wall-clock ranking is
sufficient.

## 8. Practical size limits

rac's size variable is the **local dimension of a Hamiltonian term's support**:
2x2 (1-local), 4x4 (2-local, the headline case), 8x8 (the one-shared-qubit
commutator lift in the verifier). The op-norm bench probes n up to 32 as
headroom, but the algorithm itself never exceeds 8x8 — transitivity is a
qubit-only miracle (CLAUDE.md; main.tex:1373), so there is no qudit/larger-n
path to scale. The binding cost is therefore **m** (number of terms), not the
local dimension:

- **Double pipeline** (`rac_round_hamiltonian_d`): 2.8 ms at m=63 (§3d), O(m),
  ~45 µs/term. m in the thousands is milliseconds-to-seconds — comfortable.
- **Arb certification** (the test suite): 13 s serial for the full 24-test suite
  at the current fixture sizes (§2); the cost is per-certified-op-norm (~1.8 ms
  at n=8, §3b) × the number of pairs/terms certified, × the precision factor
  (§3c, ~4× at prec=512). A large-m certified end-to-end run scales as O(m) ops
  each ~ms — minutes at m in the hundreds at prec=53, more at higher prec.

No memory wall at these sizes (the largest dense object is 8×8 = 64 acb entries).

## 9. Status / open beads

- **`rac-3md`** (the bench/profiling epic): `rac-3md.1` (rac_bench.h),
  `rac-3md.2` (CMake `RAC_BUILD_BENCH` + `bench` CTest label), `rac-3md.3`
  (`bench_smoke`), `rac-3md.4` (`bench_qubit2x2`), `rac-3md.5` (`bench_opnorm`),
  `rac-3md.6` (`bench_pauli`), `rac-3md.7` (`bench_round`), **`rac-3md.9`** (this
  file + the §3c precision sweep added to `bench_opnorm.c` + `bench_threshold.c`).
- **Audition TODOs kept alive (§6)**, candidates not yet retired by a benchmark:
  zheev-2x2 accuracy-at-small-gap arm; the verified-power-iteration op-norm route;
  adaptive precision realized win per site; fused pinch+snap.

> The headline: rac is a **sub-µs-double-path, ms-arb-certificate** problem at
> 2x2-8x8 scale — the inverse of the sibling's minute-scale n²×n² arb drivers.
> The product (`rac_round_hamiltonian_d`) is sub-3 ms at m=63 and O(m); the
> certified suite is 13 s serial. The only material lever is **adaptive
> precision** (§4 L1), needed exactly at the near-threshold pinch (§3f). OpenBLAS,
> FLINT threads, and `-march` — the sibling's whole campaign — are measured-moot
> here and recorded as such so they are not re-opened.
