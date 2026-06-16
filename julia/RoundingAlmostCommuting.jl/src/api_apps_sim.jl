# api_apps_sim.jl — the HIGH-LEVEL idiomatic verbs over the SAMPLING/SIMULATION
# applications, split from api_apps.jl for the 200-LOC house limit (Rule 10):
# gibbs_reduction / gibbs_continuity_check / gibbs_trace_norm (thm:gibbs-reduction,
# main.tex:1935 + prop:continuity, main.tex:1925), comham_factorize /
# comham_sk_gate_count (lem:com-ham-fast, main.tex:1959), and hamsim_decompose /
# hamsim_gate_complexity (sketch:ham-sim, main.tex:1975). Built on the
# ccall_apps_sim.jl internal wrappers and the value-types (types_apps.jl). Included
# AFTER api_apps.jl, which defines the shared keep-the-abort-out-of-Julia guards
# (_APP_MAX_QUBITS, _assert_app_qubits, _assert_app_eps) and reuses api.jl's
# _assert_round_hypotheses. bead rac-8f7.8.

# ===========================================================================
# gibbs_reduction — the Gibbs-sampling reduction
# ===========================================================================

"""
    gibbs_reduction(H::RacHamiltonian, eps, beta, delta) -> RacGibbs

The Gibbs-sampling reduction of thm:gibbs-reduction (main.tex:1935): a
`(H, beta, delta)`-Gibbs-sampling task for the eps-almost-commuting `H` reduces to a
`(Ĥ, beta, delta/2)` task for the commuting `Ĥ`, valid under eq:paramrters
`216 m eps^{1/6} <= ln(1 + delta/2)/2beta`. Rounds `H -> Ĥ`, measures the rounding
error and the trace-norm distance `‖ρ_β(H) - ρ_β(Ĥ)‖₁`, SANITY-CHECKS the EXTERNAL
Capel continuity (prop:continuity, main.tex:1925), and accounts the composed budget
`delta/2 + (e^{2 beta ‖H-Ĥ‖} - 1) <= delta`. Returns a [`RacGibbs`](@ref) carrying
`param_ok`, `rounding_err`, `round_bound`, `capel_rhs`, `gibbs_dist`, `total_err`,
`delta` — and, when `param_ok`, the C core asserts `total_err <= delta`.

HYPOTHESES (guarded first; C aborts otherwise, rac_gibbs.h:94): `0 ≤ eps ≤ 1`,
`beta > 0`, `delta > 0`, `1 ≤ n ≤ 4`. At `eps = 0`: `Ĥ = H`, `rounding_err = 0`,
`gibbs_dist = 0`, `param_ok = true` for all `beta, delta`.
"""
function gibbs_reduction(H::RacHamiltonian, eps::Real, beta::Real, delta::Real)::RacGibbs
    e = Float64(eps); bt = Float64(beta); dl = Float64(delta)
    _assert_app_eps(e); _assert_app_qubits(H)
    bt > 0 || throw(ArgumentError(
        "gibbs_reduction: need beta > 0 (prop:continuity), got beta=$bt (rac_gibbs.h:95)"))
    dl > 0 || throw(ArgumentError(
        "gibbs_reduction: need delta > 0 (the precision is positive), got delta=$dl (rac_gibbs.h:96)"))
    e == 0 || _assert_round_hypotheses(H)
    return _gibbs_reduction(H, e, bt, dl)
end

"""
    gibbs_continuity_check(H::RacHamiltonian, Hhat::RacHamiltonian, beta) -> Float64

The Capel continuity SANITY-CHECK (prop:continuity, main.tex:1925, EXTERNAL): on the
SAME-n pair `(H, Ĥ)` at inverse temperature `beta > 0`, asserts the EXTERNAL
inequality `‖ρ_β(H) - ρ_β(Ĥ)‖₁ <= e^{2 beta ‖H-Ĥ‖} - 1` and returns the nonnegative
certified margin `rhs - dist >= 0` (the slack by which Capel holds on this witness).
VERIFIES the inequality on a witness; does NOT prove it (it is external). Guards
`beta > 0`, matching `n`, `1 ≤ n ≤ 4`.
"""
function gibbs_continuity_check(H::RacHamiltonian, Hhat::RacHamiltonian, beta::Real)::Float64
    bt = Float64(beta)
    bt > 0 || throw(ArgumentError(
        "gibbs_continuity_check: need beta > 0, got beta=$bt (rac_gibbs.h:95)"))
    nqubits(H) == nqubits(Hhat) || throw(ArgumentError(
        "gibbs_continuity_check: n mismatch ($(nqubits(H)) vs $(nqubits(Hhat))) (rac_gibbs.h:163)"))
    _assert_app_qubits(H)
    return _gibbs_continuity_check(H, Hhat, bt)
end

"""
    gibbs_trace_norm(A::AbstractMatrix) -> Float64

The trace norm `‖A‖₁ = Σ_k |μ_k(A)|` of a HERMITIAN `A` (rac_gibbs.h:152), the metric
of the Gibbs task (main.tex:1915). The exact eigenvalue-sum formula (NOT `‖·‖₂`); use
on the Hermitian difference `ρ_β(H) - ρ_β(Ĥ)`.
"""
gibbs_trace_norm(A::AbstractMatrix)::Float64 = _gibbs_trace_norm(A)

# ===========================================================================
# comham_factorize — the e^{iHt} = prod e^{ih_i t} factorization oracle
# ===========================================================================

"""
    comham_factorize(H::RacHamiltonian, t; require_commuting=false,
                     comm_tol=1e-10, res_tol=1e-9) -> (RacComham, Matrix{ComplexF64})

The factorization oracle of lem:com-ham-fast (main.tex:1959): for a COMMUTING `H`,
`e^{iHt} = prod_i e^{i h_i t}` EXACTLY (the BCH series truncates). Builds the full
`e^{iHt}` and the product `prod_i e^{i (lift h_i) t}`, measures the residual
`‖e^{iHt} - prod_i e^{i h_i t}‖` (the exact oracle: ~0 iff `H` commutes, `>> 0`
otherwise — the discriminating power) and the input `max_pair_comm`. Returns a
[`RacComham`](@ref) plus the `2^n × 2^n` PRODUCT unitary (the simulated time-evolution).

With `require_commuting = true` the C core ASSERTS the input commutes
(`max_pair_comm <= comm_tol`) AND the factorization is exact (`residual <= res_tol`) —
SIGABRT on violation, so call it only on a known-commuting `H`. With the default
`require_commuting = false` it runs on ANY `H` (used to demonstrate non-vacuity: a
non-commuting `H` yields `residual >> 0`). Guards `1 ≤ n ≤ 4`, `m ≥ 1`.
"""
function comham_factorize(H::RacHamiltonian, t::Real; require_commuting::Bool=false,
                          comm_tol::Real=1e-10, res_tol::Real=1e-9)
    _assert_app_qubits(H)
    return _comham_factorize(H, Float64(t); require_commuting=require_commuting,
                             comm_tol=Float64(comm_tol), res_tol=Float64(res_tol))
end

"""
    comham_sk_gate_count(m::Integer, delta, t) -> Float64

The EXTERNAL Solovay-Kitaev gate-count estimate (rac_comham.h:180,
[dawson2006solovay]): the per-term unitary synthesized to error `delta/(100 m)`, `m`
terms total. A DOCUMENTED estimate of the external bound (NOT a certification of SK);
its SHAPE (grows in `m`, grows as `delta` shrinks) is what the test pins. Asserts
`m ≥ 1`, `0 < delta < 1`, `t ≥ 0`.
"""
function comham_sk_gate_count(m::Integer, delta::Real, t::Real)::Float64
    m ≥ 1 || throw(ArgumentError("comham_sk_gate_count: need m ≥ 1, got m=$m (rac_comham.h:179)"))
    (0 < Float64(delta) < 1) || throw(ArgumentError(
        "comham_sk_gate_count: need 0 < delta < 1, got delta=$delta (rac_comham.h:179)"))
    Float64(t) ≥ 0 || throw(ArgumentError("comham_sk_gate_count: need t ≥ 0, got t=$t (rac_comham.h:179)"))
    return _comham_sk_gate_count(m, delta, t)
end

# ===========================================================================
# hamsim_decompose — the H = Ĥ + Δ interaction-picture decomposition
# ===========================================================================

"""
    hamsim_decompose(H::RacHamiltonian, eps) -> RacHamsim

The interaction-picture decomposition of sketch:ham-sim (main.tex:1975): round `H` to
the EXACTLY COMMUTING "fast" part `Ĥ` and form the "slow" part `Δ_I = h_I - ĥ_I`, so
`H = Ĥ + Δ`. Returns a [`RacHamsim`](@ref) carrying `Ĥ` (`rounded`), `Δ` (`Delta`),
and the two operator norms `alpha_A = ‖Ĥ_full‖` (`<= m(1+216 eps^{1/6})`, §F5) and
`alpha_B = ‖Δ_full‖` (`<= 216 m eps^{1/6}` = `bound_B`; the norm the Low-Wiebe
speedup scales in — the headline feature) plus `decomp_resid ~ 0`. The C core asserts
all three bounds.

HYPOTHESES (guarded first; C aborts otherwise, rac_hamsim.h:76): `0 < eps ≤ 1` (the
decomposition routes through the HEADLINE round, which requires the STRICT `eps > 0`),
`1 ≤ n ≤ 4`, `m ≥ 1`.
"""
function hamsim_decompose(H::RacHamiltonian, eps::Real)::RacHamsim
    e = Float64(eps)
    (e > 0 && e ≤ 1) || throw(ArgumentError(
        "hamsim_decompose: need 0 < eps ≤ 1, got eps=$e (the decomposition routes " *
        "through the HEADLINE round, which requires eps > 0; rac_hamsim.h:76)"))
    _assert_app_qubits(H)
    _assert_round_hypotheses(H)
    return _hamsim_decompose(H, e)
end

"""
    hamsim_gate_complexity(m::Integer, T_block::Integer, eps, t) -> Float64

The EXTERNAL Low-Wiebe gate-complexity estimate `~O(m(T_block + m) eps^{1/6} t)`
(rac_hamsim.h:136, [low2018hamiltonian] Thm 7). A DOCUMENTED estimate (NOT a
certification of Low-Wiebe); the test pins its SHAPE: positive; grows in `m`,
`T_block`, `t`; and SHRINKS as `eps` shrinks (the headline feature — it scales in the
COMMUTATOR ERROR `eps^{1/6}`, NOT in `‖H‖`). Asserts `m ≥ 1`, `T_block ≥ 0`,
`0 < eps ≤ 1`, `t ≥ 0`.
"""
function hamsim_gate_complexity(m::Integer, T_block::Integer, eps::Real, t::Real)::Float64
    m ≥ 1 || throw(ArgumentError("hamsim_gate_complexity: need m ≥ 1, got m=$m (rac_hamsim.h:135)"))
    T_block ≥ 0 || throw(ArgumentError("hamsim_gate_complexity: need T_block ≥ 0, got $T_block (rac_hamsim.h:135)"))
    (0 < Float64(eps) ≤ 1) || throw(ArgumentError(
        "hamsim_gate_complexity: need 0 < eps ≤ 1, got eps=$eps (rac_hamsim.h:135)"))
    Float64(t) ≥ 0 || throw(ArgumentError("hamsim_gate_complexity: need t ≥ 0, got t=$t (rac_hamsim.h:135)"))
    return _hamsim_gate_complexity(m, T_block, eps, t)
end
