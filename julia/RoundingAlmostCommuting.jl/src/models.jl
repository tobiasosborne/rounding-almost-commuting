# models.jl — condensed-matter MODEL BUILDERS that emit a `RacHamiltonian` (the
# 2-local qubit input of thm:transforming-hamiltonian, main.tex:1601) for the study
# comparing the rounding algorithm of arXiv:2605.26096 against perturbation theory
# and exact results (epic rac-gf8). Three named instance generators:
#   tfim_chain          1D transverse-field Ising, open or periodic
#   ising_grid_2d       2D Ising + transverse field on a w x w open grid
#   near_commuting_chain  a classical ZZ chain + a small delta XX perturbation
#
# All three return `(H::RacHamiltonian, s::Float64)` where `s` is the WHOLE-H scale
# applied so every term satisfies the thm:transforming-hamiltonian unit-norm
# hypothesis ||h_I|| <= 1 (main.tex:1605); physical energies of the unscaled model
# are recovered by dividing by `s`. Each builder also MEASURES the realized maximum
# pairwise commutator (the `eps` that enters the theorem) via the existing
# `max_pair_commutator(::RacHamiltonian)` verb (ccall_round.jl / rac_round.h:143) and
# returns it from the `..._epsilon` companion — Rule 4: the eps hypothesis is
# MEASURED, never assumed.
#
# GROUND TRUTH (.cmx_scope.json, OBJECTIVE 1; verified numerically here):
#   TFIM bond on (s,r):   b = -J (Z (x) Z) - (h/2)(X (x) I + I (x) X)   (field split)
#   ||b|| = sqrt(J^2 + h^2)  EXACTLY  ->  whole-H scale s = 1 / sqrt(J^2 + h^2)
#   adjacent bonds b_{12}, b_{23} share a qubit; the ZZ parts commute, the cross
#   terms give [b_{12}, b_{23}] = i J h (Z_1 Y_2 - Y_2 Z_3), and because Z_1 Y_2 and
#   Y_2 Z_3 act on disjoint extra qubits ||Z_1 Y_2 - Y_2 Z_3|| = 2, so the RAW
#   commutator is ||[b_{12}, b_{23}]|| = 2 J h EXACTLY. After the unit-norm rescale
#   (b -> s b) the certified eps = s^2 * 2 J h = 2 J h / (J^2 + h^2) ~ 2 h / J near
#   the ferro point (LINEAR in h, constant 2). The eps-vs-h log-log slope is 1.0
#   (Pfeuty 1970; Sachdev "Quantum Phase Transitions"; main.tex:993 operator-norm
#   eps-almost-commuting). This is the headline regression assertion of bead rac-gf8.1.
#
# LAYOUT. Qubit `s` is the HIGH (left) kron factor, qubit `r` the LOW factor, matching
# the librac |i_s i_r> ABI (rac_round.h:92, types.jl). On a w x w grid qubit
# q = row*w + col (0-based); horizontal bonds (q, q+1), vertical bonds (q, q+w) — the
# same open-grid edge set as tests/test_round_large_m_scaling.c:219 (grid_edges).
#
# FIELD FOLDING. A single-site field sigma acting on qubit i is NOT a 2-local term on
# a pair; it is folded into the 2-local bonds incident to i, split EQUALLY over the
# deg(i) incident bonds (h/deg(i) per bond). On a degree-2 chain interior this is the
# symmetric h/2 split above; on the grid it is h/deg. Folding preserves the physical
# H = -J sum ZZ - h sum X exactly (each X_i is reassembled from its incident-bond
# pieces) while keeping every term 2-local (def:k-LH, main.tex:1106, |I| <= 2).

using LinearAlgebra

# ---- 2x2 Pauli building blocks (the sigma^(a) basis, main.tex:1078) ----
const _MX  = ComplexF64[0 1; 1 0]      # X = sigma^(1)
const _MZ  = ComplexF64[1 0; 0 -1]     # Z = sigma^(3)
const _MI2 = ComplexF64[1 0; 0 1]      # I = sigma^(0)

# ============================================================================
# grid_edges — the w x w open-grid edge set (mirror of grid_edges in
# tests/test_round_large_m_scaling.c:219)
# ============================================================================

"""
    grid_edges(w::Integer) -> Vector{Tuple{Int,Int}}

The ordered (s < r) bond list of a `w x w` OPEN square grid of qubits, qubit
`q = row*w + col` (0-based, row-major): horizontal bonds `(q, q+1)` within a row and
vertical bonds `(q, q+w)` between rows. `n = w*w` qubits, `m = 2 w (w-1)` bonds. The
same construction as `tests/test_round_large_m_scaling.c:219` (the C stress grid),
reused as the interaction graph of [`ising_grid_2d`](@ref).
"""
function grid_edges(w::Integer)
    w ≥ 1 || throw(ArgumentError("grid_edges: w=$w must be ≥ 1"))
    edges = Tuple{Int,Int}[]
    for r in 0:w-1, c in 0:w-1
        q = r * w + c
        c < w - 1 && push!(edges, (q, q + 1))      # horizontal bond
        r < w - 1 && push!(edges, (q, q + w))      # vertical bond
    end
    return edges
end

# Per-qubit degree (number of incident bonds) over an edge list on `n` qubits.
function _degrees(n::Integer, edges::AbstractVector{<:Tuple{Integer,Integer}})
    deg = zeros(Int, n)
    for (s, r) in edges
        deg[s + 1] += 1                            # 0-based qubit -> 1-based array
        deg[r + 1] += 1
    end
    return deg
end

# Assemble a RacHamiltonian from raw (un-rescaled) 4x4 bond matrices: rescale the
# WHOLE H by s = 1/max_I ||h_I|| (the smallest whole-H scale making every ||h_I|| <= 1,
# the thm:transforming-hamiltonian unit-norm hypothesis, main.tex:1605) when rescale,
# else s = 1. Returns (H, s).
function _assemble(n::Integer, edges::AbstractVector{<:Tuple{Integer,Integer}},
                   raw::AbstractVector{<:AbstractMatrix}; rescale::Bool)
    s = rescale ? 1.0 / maximum(opnorm.(raw)) : 1.0
    rt = [RacTerm(edges[k][1], edges[k][2], s .* raw[k]; n=n) for k in eachindex(edges)]
    return RacHamiltonian(Int(n), rt), s
end

# ============================================================================
# tfim_chain — 1D transverse-field Ising H = -J sum_i Z_i Z_{i+1} - h sum_i X_i
# ============================================================================

"""
    tfim_chain(n, J, h; periodic=true, rescale=true) -> (H::RacHamiltonian, s::Float64)

The 1D transverse-field Ising model `H = -J Σ_i Z_i Z_{i+1} - h Σ_i X_i` on `n`
qubits as a 2-local `RacHamiltonian` (the input of thm:transforming-hamiltonian,
main.tex:1601). Bond on the ordered pair `(i, i+1)`:

    b = -J (Z ⊗ Z) - (h/2)(X ⊗ I + I ⊗ X)            (field split h/2 onto each bond)

`periodic` adds the wrap bond `(0, n-1)` (so every site is interior, degree 2); open
omits it (the two end sites then carry `h` on their single bond — see the deg-aware
split). `rescale` divides the whole `H` by `s = 1/max_I ‖b_I‖ = 1/√(J²+h²)` so every
‖b_I‖ ≤ 1 (the unit-norm hypothesis, main.tex:1605); physical energies are recovered
by dividing by `s`.

The adjacent bonds share a qubit and `ε`-almost commute with (after rescale)
`ε = 2Jh/(J²+h²) ≈ 2h/J` near the ferro point (Pfeuty 1970; the eps-vs-h slope is
1.0). Measure the realized `ε` with [`tfim_chain_epsilon`](@ref) (Rule 4 — do not
assume). Rounding discards the transverse field, snapping `H` to the classical Ising
model `-J Σ ZZ` (b̂ = -sJ ZZ; max pairwise commutator 0).
"""
function tfim_chain(n::Integer, J::Real, h::Real; periodic::Bool=true, rescale::Bool=true)
    n ≥ 2 || throw(ArgumentError("tfim_chain: n=$n must be ≥ 2 (need at least one bond)"))
    edges = Tuple{Int,Int}[(i, i + 1) for i in 0:n-2]
    periodic && n > 2 && push!(edges, (0, n - 1))
    deg = _degrees(n, edges)
    Jf = Float64(J); hf = Float64(h)
    raw = [(-Jf) .* kron(_MZ, _MZ) .-
           (hf / deg[s+1]) .* kron(_MX, _MI2) .-
           (hf / deg[r+1]) .* kron(_MI2, _MX) for (s, r) in edges]
    return _assemble(n, edges, raw; rescale=rescale)
end

"""
    tfim_chain_epsilon(n, J, h; periodic=true, rescale=true) -> Float64

The MEASURED maximum pairwise commutator `max_{I,J} ‖[b_I, b_J]‖` of
[`tfim_chain`](@ref)`(n, J, h; ...)`, via the librac oracle
`max_pair_commutator(::RacHamiltonian)` (rac_round.h:143) — the `ε` entering
thm:transforming-hamiltonian, computed not assumed (Rule 4). With `rescale`, for the
periodic chain this equals `2Jh/(J²+h²)` to machine precision.
"""
tfim_chain_epsilon(n::Integer, J::Real, h::Real; periodic::Bool=true, rescale::Bool=true) =
    max_pair_commutator(first(tfim_chain(n, J, h; periodic=periodic, rescale=rescale)))

# ============================================================================
# ising_grid_2d — 2D Ising + transverse field on a w x w open grid
# ============================================================================

"""
    ising_grid_2d(w, J, h; rescale=true) -> (H::RacHamiltonian, s::Float64)

The 2D Ising model with a transverse field `H = -J Σ_⟨ij⟩ Z_i Z_j - h Σ_i X_i` on a
`w x w` OPEN square grid (`n = w²` qubits, `m = 2w(w-1)` bonds; the
[`grid_edges`](@ref) interaction graph). Each single-site field `X_i` is folded into
the `deg(i)` bonds incident to qubit `i`, split equally (`h/deg(i)` per bond), so
every term stays 2-local:

    b_{ij} = -J (Z ⊗ Z) - (h/deg(i)) (X ⊗ I) - (h/deg(j)) (I ⊗ X)

`rescale` divides the whole `H` by `s = 1/max_I ‖b_I‖` so every ‖b_I‖ ≤ 1
(main.tex:1605). The 2-local commuting `Ẑ`-base + small transverse field is the
Bravyi–Vyalyi 2-local-CLH-in-NP regime the rounding paper cites (thm:clh-in-np,
main.tex:1186; NOT Schuch, which is 4-local plaquette — out of the 2-local rac
format). Measure the realized `ε` with [`ising_grid_2d_epsilon`](@ref). Rounding
yields an EXACTLY commuting classical Ising model (max pairwise commutator 0).
"""
function ising_grid_2d(w::Integer, J::Real, h::Real; rescale::Bool=true)
    w ≥ 2 || throw(ArgumentError("ising_grid_2d: w=$w must be ≥ 2 (need at least one bond)"))
    n = w * w
    edges = grid_edges(w)
    deg = _degrees(n, edges)
    Jf = Float64(J); hf = Float64(h)
    raw = [(-Jf) .* kron(_MZ, _MZ) .-
           (hf / deg[s+1]) .* kron(_MX, _MI2) .-
           (hf / deg[r+1]) .* kron(_MI2, _MX) for (s, r) in edges]
    return _assemble(n, edges, raw; rescale=rescale)
end

"""
    ising_grid_2d_epsilon(w, J, h; rescale=true) -> Float64

The MEASURED maximum pairwise commutator of [`ising_grid_2d`](@ref)`(w, J, h; ...)`
via `max_pair_commutator` (rac_round.h:143) — the `ε` entering
thm:transforming-hamiltonian (Rule 4). Linear in `h` for small `h`.
"""
ising_grid_2d_epsilon(w::Integer, J::Real, h::Real; rescale::Bool=true) =
    max_pair_commutator(first(ising_grid_2d(w, J, h; rescale=rescale)))

# ============================================================================
# near_commuting_chain — classical ZZ + small delta XX perturbation
# ============================================================================

"""
    near_commuting_chain(n, delta; J=1.0, periodic=true, rescale=true)
        -> (H::RacHamiltonian, s::Float64)

A 1D chain whose bonds are a classical Ising coupling plus a SMALL non-commuting
perturbation: `b = -J (Z ⊗ Z) + δ (X ⊗ X)` on each ordered pair `(i, i+1)` (plus the
wrap bond when `periodic`). At `δ = 0` every bond is diagonal in the computational
basis and the terms commute EXACTLY (the `ε = 0` oracle); for small `δ` adjacent
bonds `ε`-almost commute with `ε = O(δ)` (LINEAR), the cleanest tunable
almost-commuting instance for the rounding pipeline.

`rescale` divides the whole `H` by `s = 1/max_I ‖b_I‖` so every ‖b_I‖ ≤ 1
(main.tex:1605). Measure the realized `ε` with [`near_commuting_chain_epsilon`](@ref)
(Rule 4 — do not assume). The exactly-commuting `δ = 0` base certifies the
thm:transforming-hamiltonian `ε = 0` reduction (rounding leaves a commuting input
unchanged, max pairwise commutator 0).
"""
function near_commuting_chain(n::Integer, delta::Real; J::Real=1.0,
                              periodic::Bool=true, rescale::Bool=true)
    n ≥ 2 || throw(ArgumentError("near_commuting_chain: n=$n must be ≥ 2"))
    edges = Tuple{Int,Int}[(i, i + 1) for i in 0:n-2]
    periodic && n > 2 && push!(edges, (0, n - 1))
    Jf = Float64(J); df = Float64(delta)
    raw = [(-Jf) .* kron(_MZ, _MZ) .+ df .* kron(_MX, _MX) for _ in edges]
    return _assemble(n, edges, raw; rescale=rescale)
end

"""
    near_commuting_chain_epsilon(n, delta; J=1.0, periodic=true, rescale=true) -> Float64

The MEASURED maximum pairwise commutator of [`near_commuting_chain`](@ref) via
`max_pair_commutator` (rac_round.h:143) — the `ε` entering
thm:transforming-hamiltonian (Rule 4). `ε = 0` exactly at `δ = 0`; `ε = O(δ)` (slope
≈ 1) for small `δ`.
"""
near_commuting_chain_epsilon(n::Integer, delta::Real; J::Real=1.0,
                             periodic::Bool=true, rescale::Bool=true) =
    max_pair_commutator(first(near_commuting_chain(n, delta; J=J,
                                                   periodic=periodic, rescale=rescale)))
