# perturbation.jl — the PERTURBATION-THEORY reference curves for the rounding-vs-PT-vs-
# exact condensed-matter study (epic rac-gf8, bead rac-gf8.4). Two analytic series,
# both deliberately on a DIFFERENT code path from the dense exact diagonalization
# (ed.jl) and the free-fermion solver (freefermion.jl) they are cross-checked against
# (CLAUDE.md Rule 5/6 — assert against an independent baseline):
#
#   tfim_pt_series(g; order)    the small-FIELD (Rayleigh-Schrödinger) ground-energy
#                               series of the 1D TFIM, e_PT/J = -1 - g²/4 - g⁴/64 -
#                               g⁶/256, truncatable at any order; the WEAK-field limit
#                               the rounding paper invokes (eq:ising, main.tex:185, "the
#                               transverse-field Ising model in the weak-field regime
#                               ~\cite{Sachdev2011}" with "h ≪ 1"; perturbation theory
#                               ~\cite{Kato:1966:PTL}, main.tex:197);
#
#   tfim_hte_free_energy(H, β)  the small-β (HIGH-temperature) free-energy density of a
#                               2-local RacHamiltonian to O(β), built from Tr H and
#                               Tr H² computed LOCALLY from the 2-local terms — NEVER
#                               forming the 2ⁿ matrix (that is the point: the HTE is the
#                               O(m) analytic free-energy reference the exponential-cost
#                               ED of ed.jl is checked against at small β).
#
# Pure Julia (LinearAlgebra only); reuses the RacHamiltonian/RacTerm value-types
# (types.jl) but NO ccall and NO 2ⁿ lift. Included AFTER types/models (it consumes
# RacHamiltonian) and AFTER freefermion (the default-order tfim_pt_series equals the
# fixed-order tfim_pt_energy_density, the cross-check the test pins).
#
# ── PHYSICS / GROUND TRUTH (.cmx_scope.json OBJECTIVE 1/2; Pfeuty 1970, Ann. Phys. 57,
# 79; Sachdev "Quantum Phase Transitions" Ch. 4) ───────────────────────────────────
#
# (1) SMALL-FIELD SERIES. With g = h/J the 1D TFIM ground energy per site has the
#     small-g expansion with ONLY EVEN powers (the "double-touch" property: every
#     virtual X-flip costs ΔE = 4J and must be undone by a second X on the same site,
#     so odd orders vanish):
#         e(g)/J = -1 - g²/4 - g⁴/64 - g⁶/256 - O(g⁸).
#     c₂ = -1/4 is 2nd-order Rayleigh-Schrödinger PT (E^(2)/site = -h²/(4J)); the higher
#     coefficients are the standard Pfeuty/Sachdev series. Matches the EXACT
#     free-fermion e(g) (tfim_gs_energy_density) to O(g^{order+2}); the order-2 form
#     -1 - g²/4 already matches to < 1e-3 for g < 0.3.
#
# (2) HIGH-TEMPERATURE FREE ENERGY. With d = 2ⁿ, the Hilbert-space dimension, and the
#     normalized moments m₁ = Tr(H)/d, m₂ = Tr(H²)/d, the cumulant expansion of
#     Z = Tr e^{-βH} = d·⟨e^{-βH}⟩ (⟨·⟩ = Tr(·)/d, the maximally-mixed expectation)
#     gives log Z = n·log2 - β m₁ + β²(m₂ - m₁²)/2 - O(β³). Hence the free-energy
#     density f(β) = -(1/(βn)) log Z expands as
#         f_HTE(β) = -(log2)/β + m₁/n - β·κ₂/(2n) + O(β²),   κ₂ = m₂ - m₁².
#     The leading -(log2)/β is the infinite-temperature entropy per site; the linear-in-β
#     term is the energy-fluctuation (specific-heat) correction. The DROPPED term is
#     O(β²) in f, so the residual vs the exact f scales as ~β³.
#
# (3) LOCAL TRACES (the no-2ⁿ point). Tr and Tr² of H = Σ_I h_I factor over the local
#     supports. For a single 2-local term lifted to n qubits with identity elsewhere,
#         Tr(lift h_I) = 2^{n-2} · Tr(h_I).
#     For a pair (I, J) with support union U (|U| ≤ 4 qubits), lifting both to the |U|-
#     qubit subsystem and tracing,
#         Tr(lift h_I · lift h_J) = 2^{n-|U|} · Tr_U(lift_U h_I · lift_U h_J),
#     so Tr(H²) = Σ_{I,J} of that — O(m²) tiny (≤16×16) traces, never the 2ⁿ matrix.
#     These reproduce the full dense Tr(H_full) / Tr(H_full²) of ed.jl to < 1e-9.

using LinearAlgebra

# ── 2x2 Paulis for the union-support lift (the σ^(a) basis, main.tex:1078) ──────────
const _PT_X  = ComplexF64[0 1; 1 0]
const _PT_I2 = ComplexF64[1 0; 0 1]

# ============================================================================
# tfim_pt_series — the small-field RS ground-energy series, truncatable at any order
# ============================================================================

# The even-power coefficients c_{2k} of e(g)/J = Σ_k c_{2k} g^{2k} (Pfeuty/Sachdev).
const _PT_COEFFS = (0 => -1.0, 2 => -1 / 4, 4 => -1 / 64, 6 => -1 / 256)

"""
    tfim_pt_series(g::Real; order::Integer=6, J::Real=1.0) -> Float64

The small-field (Rayleigh-Schrödinger) perturbation series of the 1D TFIM ground
energy PER SITE, truncated at `g^order`:

    e_PT(g)/J = -1 - g²/4 - g⁴/64 - g⁶/256        (only EVEN powers survive)

with `g = h/J ≥ 0`. The weak-field regime the rounding paper invokes (eq:ising,
main.tex:185, "`h ≪ 1`"; perturbation theory main.tex:197 cite Kato 1966). `order`
keeps all terms up to and including `g^order`; odd `order` is identical to `order-1`
(no odd coefficient — the double-touch property). The 2nd-order form `-1 - g²/4`
matches the EXACT free-fermion `e(g)` ([`tfim_gs_energy_density`](@ref)) to < 1e-3 for
`g < 0.3`; the order-`o` residual scales as `g^{o+2}`. The default `order = 6` equals
the fixed-order [`tfim_pt_energy_density`](@ref) of freefermion.jl. Linear in `J`.
"""
function tfim_pt_series(g::Real; order::Integer=6, J::Real=1.0)
    g ≥ 0 || throw(ArgumentError("tfim_pt_series: g=$g must be ≥ 0 (g = h/J)"))
    order ≥ 0 || throw(ArgumentError("tfim_pt_series: order=$order must be ≥ 0"))
    s = 0.0
    for (p, c) in _PT_COEFFS
        p ≤ order && (s += c * g^p)
    end
    return J * s
end

# ============================================================================
# Local traces — Tr H and Tr H² from the 2-local terms, NO 2ⁿ matrix
# ============================================================================

# Lift a 2-local 4×4 term on pair (s, r) onto the |U|-qubit subsystem whose qubit set is
# `supp` (sorted, 0-based global indices), with identity on the union qubits not in
# {s, r}. The qubit s is the HIGH bit of the pair and the HIGH bit within the union of
# its position (the librac ABI, rac_pauli.h:31-49 / ed.jl). Returns a 2^|U| × 2^|U|.
function _pt_union_lift(supp::Vector{Int}, t::RacTerm)
    u = length(supp)
    du = 1 << u
    pos = Dict(supp[i] => i - 1 for i in 1:u)     # 0-based position within the union
    ps = pos[t.s]; pr = pos[t.r]                   # positions of s (HIGH), r (LOW)
    ws = 1 << (u - 1 - ps); wr = 1 << (u - 1 - pr)
    mask = ~(ws | wr)                              # union qubits that must agree (identity)
    full = zeros(ComplexF64, du, du)
    for I in 0:du-1, J in 0:du-1
        (I & mask) == (J & mask) || continue
        is = (I >> (u - 1 - ps)) & 1; ir = (I >> (u - 1 - pr)) & 1
        js = (J >> (u - 1 - ps)) & 1; jr = (J >> (u - 1 - pr)) & 1
        full[I+1, J+1] = t.h[2*is + ir + 1, 2*js + jr + 1]
    end
    return full
end

"""
    tfim_trace(H::RacHamiltonian) -> Float64

`Tr(H_full)` of the 2-local qubit Hamiltonian `H = Σ_I h_I` (the input of
thm:transforming-hamiltonian, main.tex:1601), computed LOCALLY from the terms WITHOUT
forming the `2ⁿ` matrix: each 2-local term contributes `2^{n-2} Tr(h_I)` (identity on
the absent `n-2` qubits). Reproduces the full dense `tr(hamiltonian_matrix(H))` (ed.jl)
to < 1e-9. Cost `O(m)`. For the TFIM (traceless ZZ + X bonds) this is `0`.
"""
function tfim_trace(H::RacHamiltonian)::Float64
    n = nqubits(H)
    s = 0.0
    for t in terms(H)
        s += 2.0^(n - 2) * real(tr(t.h))           # Tr(lift h_I) = 2^{n-2} Tr(h_I)
    end
    return s
end

"""
    tfim_trace_sq(H::RacHamiltonian) -> Float64

`Tr(H_full²) = ‖H_full‖_F²` of the 2-local qubit Hamiltonian `H = Σ_I h_I`, computed
LOCALLY by summing over term pairs `(I, J)`: with support union `U` (≤ 4 qubits),
`Tr(lift h_I · lift h_J) = 2^{n-|U|} Tr_U(lift_U h_I · lift_U h_J)` — only tiny
(≤ 16×16) sub-traces, NEVER the `2ⁿ` matrix. Reproduces the full dense
`tr(hamiltonian_matrix(H)^2)` (ed.jl) to < 1e-8. Cost `O(m²)` tiny traces; real and
positive (it is a Frobenius norm squared). The energy-fluctuation moment of the
high-temperature [`tfim_hte_free_energy`](@ref).
"""
function tfim_trace_sq(H::RacHamiltonian)::Float64
    n = nqubits(H)
    ts = terms(H)
    s = 0.0
    for ti in ts, tj in ts
        supp = sort(unique([ti.s, ti.r, tj.s, tj.r]))
        u = length(supp)
        Li = _pt_union_lift(supp, ti)
        Lj = _pt_union_lift(supp, tj)
        s += 2.0^(n - u) * real(tr(Li * Lj))       # 2^{n-|U|} Tr_U(lift_U h_I lift_U h_J)
    end
    return s
end

# ============================================================================
# tfim_hte_free_energy — the O(β) high-temperature free-energy density
# ============================================================================

"""
    tfim_hte_free_energy(H::RacHamiltonian, β::Real) -> Float64

The high-temperature (small-`β`) expansion of the free-energy density (per site) of
the 2-local qubit Hamiltonian `H` to O(`β`):

    f_HTE(β) = -(log2)/β + m₁/n - β·κ₂/(2n),   m₁ = Tr(H)/d, m₂ = Tr(H²)/d, κ₂ = m₂ - m₁²

with `d = 2ⁿ`. Built from the LOCAL traces [`tfim_trace`](@ref) / [`tfim_trace_sq`](@ref)
— NO `2ⁿ` matrix (the analytic, O(m²)-tiny-trace reference; cf. the exponential-cost
dense [`free_energy_density`](@ref) of ed.jl it is checked against). The leading
`-(log2)/β` is the infinite-temperature entropy per site; the linear-in-`β` term is the
specific-heat correction. Matches the exact dense-ED `free_energy_density(H, β)` to
< 1e-3 for `β < 0.2` (e.g. n=5 periodic, J=1, h=0.3: residual 5.16e-4 at β=0.2,
2.7e-3 at β=0.3); the residual scales as ~`β³` (the dropped O(`β²`)-in-`f` term).
`β > 0`.
"""
function tfim_hte_free_energy(H::RacHamiltonian, β::Real)::Float64
    β > 0 || throw(ArgumentError("tfim_hte_free_energy: β=$β must be > 0"))
    n = nqubits(H)
    d = 2.0^n
    m1 = tfim_trace(H) / d                          # Tr(H)/d
    m2 = tfim_trace_sq(H) / d                        # Tr(H²)/d
    κ2 = m2 - m1^2                                    # second cumulant (energy variance)
    return -(log(2)) / β + m1 / n - β * κ2 / (2n)
end
