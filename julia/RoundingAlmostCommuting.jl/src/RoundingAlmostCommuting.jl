"""
    RoundingAlmostCommuting

Julia bindings for the librac C/arb core realizing the rounding algorithm of
*Rounding Almost Commuting Hamiltonians* (Faisal, Natarajan, Poremba;
arXiv:2605.26096): round a 2-local qubit Hamiltonian with pairwise
`eps`-almost-commuting terms to a nearby exactly commuting one, per-term error
`216 eps^(1/6)`.

This is the tracer-bullet increment: it binds only `rac_version`, proving the
Julia -> librac.so -> FLINT/LAPACK toolchain end to end. The algorithm verbs
(pinch, snap, Pauli decomposition, the rounding pipeline, and the bound
certifiers) land as the C cores are implemented bottom-up along
paper/DEPENDENCY_GRAPH.md. Native-library lifecycle (Preferences libpath, the
dlopen'd handle, the dlsym'd symbol table, __init__ with the load-bearing libgmp
preload + RTLD_DEEPBIND) lives in src/librac.jl. NO PYTHON.
"""
module RoundingAlmostCommuting

using LinearAlgebra   # opnorm / Hermiticity checks in the value-type constructors
using Printf          # _fmtnum (show.jl): concrete-number rendering, no marketing (Rule 12)

# Native-library lifecycle: Preferences libpath, dlopen handle, dlsym'd symbol
# table, __init__. Defines librac_path, set_librac_path!, the _SYM_* Refs. __init__
# also calls _flint_init (flint_arb.jl) to bind FLINT's own ABI for the arb path.
include("librac.jl")

# The FLINT/arb marshalling layer for the CERTIFIED path: dlopen libflint + dlsym the
# arb/arf/acb_mat primitives, and the double-in/ball-out shims (_with_arb,
# _with_acb_mat) that allocate the opaque FLINT handles, populate acb_mat_t from Julia
# matrices, and extract arb_t outputs as outward-rounded CertifiedBrackets. The arb
# certifiers (ccall_arb.jl) are built on these. Defines _flint_init. bead rac-8f7.7.
include("flint_arb.jl")

# The immutable value-types mirroring the C structs the rounding pipeline returns
# (rac_round.h:95-117) plus the rigorous scalar CertifiedBracket (the arb path's
# certified balls, rac_round.h:145-159). Pure Julia; no ccall (the C-data-driven
# verbs land with the C cores). Split by concern (house Rule 10), respecting the
# inter-type field dependency: types_core (CertifiedBracket) → types (the INPUT
# types RacTerm, RacHamiltonian) → types_rounded (the OUTPUT type RacRounded,
# which references RacHamiltonian + nterms).
include("types_core.jl")
include("types.jl")
include("types_rounded.jl")

# The Section-6 APPLICATION value-types: the native mirrors of the C result structs
# the application cores return (rac_npc_t / rac_gibbs_t / rac_comham_t / rac_hamsim_t,
# plus the RacAclh reduction tuple). Pure Julia; the ccall verbs that POPULATE them
# land in ccall_apps.jl. Included AFTER types_rounded.jl (RacAclh / RacHamsim
# reference RacRounded as a field type). bead rac-8f7.8.
include("types_apps.jl")

# Compact `show(io, x)` (one line) + multi-line `show(io, ::MIME"text/plain", x)`
# (the REPL display) for EVERY value-type: RacTerm / RacHamiltonian (n,m,edge list),
# RacRounded (bound vs max_term_err vs max_pair_comm), CertifiedBracket ([lo,hi]),
# and the Section-6 application result types. Concrete numbers, no emoji (Rule 12).
# Mirror of the sibling src/show.jl. Included AFTER all the types_*.jl (it dispatches
# on every one of them). bead rac-8f7.9.
include("show.jl")

# The flat-array marshalling layer (Julia ComplexF64 matrices <-> the librac
# row-major interleaved `double _Complex` C ABI). INTERNAL helpers (not exported);
# the ccall verbs that consume them land with the C cores. bead rac-8f7.2.
include("marshal.jl")

# The low-level @ccall wrappers over the Layer-0/1 2x2 qubit toolbox: the Hermitian
# spectral primitive (rac_qubit2x2.h), PINCHING (rac_pinch.h, thm:pinch), and
# SNAPPING (rac_snap.h, the snapping lemma). Defines the INTERNAL _herm_eig_2x2 /
# _gap_2x2 / _opnorm_herm_2x2 / _commutator_norm_2x2 / _pinch_2x2 / _snap_2x2 verbs
# (the two exact-equality oracles). bead rac-8f7.4.
include("ccall_qubit.jl")

# The low-level @ccall wrappers over the Pauli-decomposition layer (rac_pauli.h):
# single-qubit Pauli-coefficient extraction (c_a = (1/2) Tr[σ^a A], FINDINGS §B1) and
# the 2x2 LOCAL Pauli decomposition (A_s^(a) = (1/2) Tr_r[(I⊗σ^a) h], eqn:A-S-Alpha
# main.tex:1457) with its EXACT recompose inverse. Defines the INTERNAL _pauli_coeff /
# _pauli_decompose / _pauli_recompose verbs (+ the component (un)packers). bead rac-8f7.5.
include("ccall_pauli.jl")

# The low-level @ccall wrappers over the HEADLINE rounding driver
# rac_round_hamiltonian_d + rac_rounded_clear + rac_round_max_pair_comm_d
# (rac_round.h:132,136,143). Defines the isbits C-struct mirrors (_CTerm/_CHam/
# _CRounded) and the INTERNAL _round_hamiltonian / _max_pair_comm verbs. bead rac-8f7.6.
include("ccall_round.jl")

# The low-level @ccall wrappers over the CERTIFIED (_arb) certifiers. Split by concern
# (house Rule 10): ccall_arb.jl wraps the round pipeline (the per-term 216 eps^{1/6}
# error ball + exact-commutation residual, rac_round.h:151,158); ccall_arb_lemmas.jl
# wraps the supporting lemma bounds (commutator-triangle, the two transitivity lemmas,
# Weyl lambda_min, partial-trace op-norm, double-extra-cheese, comm-propagates-down).
# Each returns a rigorous CertifiedBracket. Defines the INTERNAL _*_arb verbs. bead rac-8f7.7.
include("ccall_arb.jl")
include("ccall_arb_lemmas.jl")

# The high-level idiomatic API: round_hamiltonian(H, eps) -> RacRounded, the verb
# reading like thm:transforming-hamiltonian, with the keep-the-abort-out-of-Julia
# hypothesis pre-checks (mirror of AIC basin.jl). bead rac-8f7.6.
include("api.jl")

# The high-level idiomatic verbs the PROOFS are written in: pinch / snap (the two
# EXACT-equality oracles, def:pinching-operator / def:snapping-operator) and the
# Section-4 local-Pauli bijection (pauli_decompose / pauli_recompose). Split from
# api.jl for the 200-LOC house limit (Rule 10). bead rac-8f7.9.
include("api_qubit.jl")

# The low-level @ccall wrappers over the Section-6 APPLICATION cores (double path):
# the ACLH->CLH reduction (rac_aclh.h), the NP-containment decision (rac_npc.h), the
# Gibbs-sampling reduction + Capel sanity + trace norm (rac_gibbs.h), the
# e^{iHt}=prod e^{ih_i t} factorization oracle + SK gate-count (rac_comham.h), and the
# H = Ĥ + Δ decomposition + gate-complexity (rac_hamsim.h). Defines the isbits
# C-struct mirrors (_CNpc/_CGibbs/_CComham/_CHamsim) and the INTERNAL _aclh_to_clh /
# _npc_in_np / _gibbs_reduction / _comham_factorize / _hamsim_decompose verbs. Reuses
# the _CTerm/_CHam/_CRounded mirrors + marshallers from ccall_round.jl. Split for the
# 200-LOC house limit (Rule 10): ccall_apps.jl holds the shared mirrors/helpers + the
# reduction wrappers (aclh, npc); ccall_apps_sim.jl the sampling/simulation wrappers
# (gibbs, comham, hamsim), reusing the mirrors (so included AFTER it). bead rac-8f7.8.
include("ccall_apps.jl")
include("ccall_apps_sim.jl")

# The high-level idiomatic verbs over the applications, each with the
# keep-the-abort-out-of-Julia hypothesis pre-checks. Split for the 200-LOC limit:
# api_apps.jl holds the shared guards + aclh_to_clh / in_np / poly_threshold;
# api_apps_sim.jl the gibbs / comham / hamsim verbs (reusing the guards, so included
# AFTER it). bead rac-8f7.8.
include("api_apps.jl")
include("api_apps_sim.jl")

"""
    rac_version() -> String

The librac version string ("rac X.Y.Z"), via the C entry point `rac_version`.
A round-trip probe that the native library is loaded and callable.
"""
function rac_version()::String
    p = ccall(_SYM_VERSION[], Cstring, ())
    return unsafe_string(p)
end

export rac_version, librac_path, set_librac_path!
# value-types
export RacTerm, RacHamiltonian, RacRounded, CertifiedBracket
# CertifiedBracket accessors (in/minimum/maximum are Base methods, not exported)
export width, midpoint, value
# RacTerm / RacHamiltonian / RacRounded accessors
export support, matrix, nqubits, nterms, terms,
       rounded, term_errors, bound, max_term_error, max_pair_commutator
# the headline verb (api.jl, bead rac-8f7.6)
export round_hamiltonian
# the qubit-toolbox proof verbs (api.jl, bead rac-8f7.9): the two EXACT-equality
# oracles (pinch/snap) + the Section-4 local-Pauli bijection (decompose/recompose)
export pinch, snap, pauli_decompose, pauli_recompose
# the certified arb-path verbs (api.jl, bead rac-8f7.7)
export certify_term_error, certify_commutation
# the Section-6 application value-types (types_apps.jl, bead rac-8f7.8)
export RacAclh, RacNpc, RacGibbs, RacComham, RacHamsim
# the Section-6 application verbs (api_apps.jl, bead rac-8f7.8)
export aclh_to_clh, in_np, poly_threshold,
       gibbs_reduction, gibbs_continuity_check, gibbs_trace_norm,
       comham_factorize, comham_sk_gate_count,
       hamsim_decompose, hamsim_gate_complexity

end # module RoundingAlmostCommuting
