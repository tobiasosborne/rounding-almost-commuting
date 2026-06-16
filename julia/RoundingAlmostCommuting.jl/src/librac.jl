# librac.jl — librac.so discovery (Preferences), the dlopen'd handle, the dlsym'd
# symbol table for every C entry point, and __init__. Owns the native-library
# lifecycle so the main module body stays declarative. Mirrors the sibling
# ../almost-idempotent-channels/julia/.../src/libaic.jl.
#
# LIBPATH DISCOVERY: default = build/librac.so relative to the repo root. This
# package lives THREE directory levels below the repo root
# (julia/RoundingAlmostCommuting.jl/src), so the repo root is
# joinpath(@__DIR__, "..", "..", ".."). To point elsewhere call
# set_librac_path!(p) (writes LocalPreferences.toml; restart Julia to apply).
#
# SYMBOL TABLE: one Ref{Ptr{Cvoid}} per C entry point; __init__ dlsym's each. The
# ccall wrappers read the Ref and use the dlsym-handle 4-arg ccall form. The
# registry is the single source of truth for the bound C ABI: a missing/typo'd
# name fails LOUD at load (Libdl.dlsym throws), never a silent NULL that segfaults
# when its wrapper first fires (bead rac-8f7.3 contract). Mirrors the sibling
# ../almost-idempotent-channels/.../src/libaic.jl:67-84 (one const _SYM_* +
# tuple entry per entry point).
#
# Symbols land per binding-bead family, bottom-up along paper/DEPENDENCY_GRAPH.md.
# Registered so far: rac_version (tracer-bullet); the 2x2 qubit toolbox; the Pauli
# layer; the rounding pipeline. The arb certifiers and the application cores
# (Gibbs / Hamiltonian-simulation / NP-containment / ACLH->CLH) are appended by
# their own per-family binding beads, each adding one _SYM_* const + one _ALL_SYMS
# tuple entry next to the family it wraps.

using Libdl
using Preferences

const _DEFAULT_LIBRAC = let
    repo = abspath(joinpath(@__DIR__, "..", "..", ".."))   # pkg is 3 levels deep
    joinpath(repo, "build", "librac.so")
end

const LIBRAC_PATH = @load_preference("librac_path", _DEFAULT_LIBRAC)

"""
    set_librac_path!(p) -> Nothing

Persist an absolute path to `librac.so` as a package Preference
(LocalPreferences.toml). Use when the default `build/librac.so` (relative to the
repo root) does not resolve. Restart Julia to apply (baked into the precompiled
image).
"""
function set_librac_path!(p)
    @set_preferences!("librac_path" => string(p))
    @info "librac_path set to $(string(p)); restart Julia to apply."
    return nothing
end

"""
    librac_path() -> String

Absolute path to the dynamically-loaded `librac.so`. For debugging linkage.
"""
librac_path() = LIBRAC_PATH

const _LIBRAC_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)

# Tracer-bullet probe (rac.h:43).
const _SYM_VERSION = Ref{Ptr{Cvoid}}(C_NULL)

# --- 2x2 qubit toolbox (double path) ---
#   eig/gap/opnorm: rac_qubit2x2.h   pinch: rac_pinch.h   snap: rac_snap.h
#   commutator norm: rac_commutator_tri.h's 2x2 primitive.
const _SYM_2X2_HERM_EIG_D        = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_2X2_GAP_D             = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_2X2_OPNORM_HERM_D     = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_2X2_COMMUTATOR_NORM_D = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_2X2_PINCH_D           = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_2X2_SNAP_D            = Ref{Ptr{Cvoid}}(C_NULL)

# --- Pauli layer (double path), rac_pauli.h ---
const _SYM_PAULI_COEFF_D            = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_LOCAL_PAULI_DECOMPOSE_D  = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_LOCAL_PAULI_RECOMPOSE_D  = Ref{Ptr{Cvoid}}(C_NULL)

# --- rounding pipeline (double path), rac_round.h ---
#   round_hamiltonian: the headline thm:transforming-hamiltonian driver.
#   rounded_clear: frees the rac_rounded_t the driver allocates.
#   round_max_pair_comm: the post-rounding max_{I,J} ||[hat h_I, hat h_J]|| oracle.
const _SYM_ROUND_HAMILTONIAN_D   = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_ROUNDED_CLEAR         = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_ROUND_MAX_PAIR_COMM_D = Ref{Ptr{Cvoid}}(C_NULL)

# --- arb certifiers (suffix _arb; certified balls), bead rac-8f7.7 ---
#   round pipeline: per-term 216 eps^{1/6} error ball + exact-commutation residual.
#   lemma bounds: commutator-triangle, the two transitivity lemmas, Weyl lambda_min,
#   the partial-trace op-norm bound, double-extra-cheese, comm-propagates-down.
const _SYM_ROUND_TERM_ERR_ARB        = Ref{Ptr{Cvoid}}(C_NULL)  # rac_round.h:151
const _SYM_ROUND_MAX_PAIR_COMM_ARB   = Ref{Ptr{Cvoid}}(C_NULL)  # rac_round.h:158
const _SYM_COMMUTATOR_TRI_BOUND_ARB  = Ref{Ptr{Cvoid}}(C_NULL)  # rac_commutator_tri.h:94
const _SYM_TRANSITIVITY_RESIDUAL_ARB = Ref{Ptr{Cvoid}}(C_NULL)  # rac_transitivity.h:123
const _SYM_TRANS_ALMOST_BOUND_ARB    = Ref{Ptr{Cvoid}}(C_NULL)  # rac_transitivity_almost.h:134
const _SYM_LAMBDA_MIN_HERM_ARB       = Ref{Ptr{Cvoid}}(C_NULL)  # rac_weyl.h:96
const _SYM_OP_NORM_PTRACE_LHS_ARB    = Ref{Ptr{Cvoid}}(C_NULL)  # rac_op_norm_ptrace.h:92
const _SYM_OP_NORM_PTRACE_RHS_ARB    = Ref{Ptr{Cvoid}}(C_NULL)  # rac_op_norm_ptrace.h:96
const _SYM_DOUBLE_CHEESE_TERM_ARB    = Ref{Ptr{Cvoid}}(C_NULL)  # rac_double_cheese.h:160
const _SYM_COMM_PROP_NORMC_ARB       = Ref{Ptr{Cvoid}}(C_NULL)  # rac_comm_propagates.h:125

# --- Section-6 application cores (double path), bead rac-8f7.8 ---
#   aclh : the (gamma,eps)-2-ACLH -> (gamma')-2-CLH reduction (thm:aclh-to-clh-reduction)
#   npc  : the NP-containment decision (corollary:NP-Containment)
#   gibbs: the Gibbs-sampling reduction + Capel continuity sanity + trace norm
#   comham: the e^{iHt} = prod e^{ih_i t} factorization oracle + SK gate-count estimate
#   hamsim: the H = Hat-H + Delta interaction-picture decomposition + gate-complexity
const _SYM_ACLH_TO_CLH_D          = Ref{Ptr{Cvoid}}(C_NULL)  # rac_aclh.h:123
const _SYM_ACLH_ASSEMBLE_FULL_D   = Ref{Ptr{Cvoid}}(C_NULL)  # rac_aclh.h:134
const _SYM_NPC_IN_NP_D            = Ref{Ptr{Cvoid}}(C_NULL)  # rac_npc.h:126
const _SYM_NPC_POLY_THRESHOLD     = Ref{Ptr{Cvoid}}(C_NULL)  # rac_npc.h:135
const _SYM_GIBBS_REDUCTION_D      = Ref{Ptr{Cvoid}}(C_NULL)  # rac_gibbs.h:186
const _SYM_GIBBS_CONTINUITY_D     = Ref{Ptr{Cvoid}}(C_NULL)  # rac_gibbs.h:164
const _SYM_GIBBS_TRACE_NORM_D     = Ref{Ptr{Cvoid}}(C_NULL)  # rac_gibbs.h:152
const _SYM_COMHAM_FACTORIZE_D     = Ref{Ptr{Cvoid}}(C_NULL)  # rac_comham.h:167
const _SYM_COMHAM_SK_GATE_COUNT   = Ref{Ptr{Cvoid}}(C_NULL)  # rac_comham.h:180
const _SYM_HAMSIM_DECOMPOSE_D     = Ref{Ptr{Cvoid}}(C_NULL)  # rac_hamsim.h:122
const _SYM_HAMSIM_CLEAR           = Ref{Ptr{Cvoid}}(C_NULL)  # rac_hamsim.h:126
const _SYM_HAMSIM_GATE_COMPLEXITY = Ref{Ptr{Cvoid}}(C_NULL)  # rac_hamsim.h:136

# --- partition-function cores (double path), bead rac-gf8.8 (epic rac-gf8) ---
#   Z         : dense Tr e^{-beta H} via the assembled 2^n spectrum (lambda_min-shifted)
#   free_eng  : f = -(1/beta) ln Z, the same lambda_min-shifted logsumexp
#   Z_comm    : the CLASSICAL exact-Z of an exactly-commuting Hhat via the joint eigenbasis
#   Z_transfer: the O(n) chain transfer-matrix Z for an exactly-commuting 1D open chain
#   lambda_min: smallest eigenvalue of a row-major n x n Hermitian (double path; the
#               _arb companion rac_lambda_min_herm_arb is already bound above).
const _SYM_PARTITION_Z_D          = Ref{Ptr{Cvoid}}(C_NULL)  # rac_partition.h:98
const _SYM_FREE_ENERGY_D          = Ref{Ptr{Cvoid}}(C_NULL)  # rac_partition.h:105
const _SYM_PARTITION_COMMUTING_D  = Ref{Ptr{Cvoid}}(C_NULL)  # rac_partition.h:120
const _SYM_PARTITION_TRANSFER_D   = Ref{Ptr{Cvoid}}(C_NULL)  # rac_partition.h:152
const _SYM_LAMBDA_MIN_HERM_D      = Ref{Ptr{Cvoid}}(C_NULL)  # rac_weyl.h:75

# (symbol :name, the Ref to fill) — iterated by __init__. Grows as binding beads
# land; keep grouped by family so a wrapper and its registry entry stay adjacent.
const _ALL_SYMS = (
    (:rac_version,                  _SYM_VERSION),
    # 2x2 qubit toolbox
    (:rac_2x2_herm_eig_d,           _SYM_2X2_HERM_EIG_D),
    (:rac_2x2_gap_d,                _SYM_2X2_GAP_D),
    (:rac_2x2_opnorm_herm_d,        _SYM_2X2_OPNORM_HERM_D),
    (:rac_2x2_commutator_norm_d,    _SYM_2X2_COMMUTATOR_NORM_D),
    (:rac_2x2_pinch_d,              _SYM_2X2_PINCH_D),
    (:rac_2x2_snap_d,               _SYM_2X2_SNAP_D),
    # Pauli layer
    (:rac_pauli_coeff_d,            _SYM_PAULI_COEFF_D),
    (:rac_local_pauli_decompose_d,  _SYM_LOCAL_PAULI_DECOMPOSE_D),
    (:rac_local_pauli_recompose_d,  _SYM_LOCAL_PAULI_RECOMPOSE_D),
    # rounding pipeline
    (:rac_round_hamiltonian_d,      _SYM_ROUND_HAMILTONIAN_D),
    (:rac_rounded_clear,            _SYM_ROUNDED_CLEAR),
    (:rac_round_max_pair_comm_d,    _SYM_ROUND_MAX_PAIR_COMM_D),
    # arb certifiers (bead rac-8f7.7)
    (:rac_round_term_err_arb,           _SYM_ROUND_TERM_ERR_ARB),
    (:rac_round_max_pair_comm_arb,      _SYM_ROUND_MAX_PAIR_COMM_ARB),
    (:rac_commutator_tri_bound_arb,     _SYM_COMMUTATOR_TRI_BOUND_ARB),
    (:rac_transitivity_residual_arb,    _SYM_TRANSITIVITY_RESIDUAL_ARB),
    (:rac_transitivity_almost_bound_arb, _SYM_TRANS_ALMOST_BOUND_ARB),
    (:rac_lambda_min_herm_arb,          _SYM_LAMBDA_MIN_HERM_ARB),
    (:rac_op_norm_ptrace_lhs_arb,       _SYM_OP_NORM_PTRACE_LHS_ARB),
    (:rac_op_norm_ptrace_rhs_arb,       _SYM_OP_NORM_PTRACE_RHS_ARB),
    (:rac_double_cheese_term_arb,       _SYM_DOUBLE_CHEESE_TERM_ARB),
    (:rac_comm_propagates_normC_arb,    _SYM_COMM_PROP_NORMC_ARB),
    # Section-6 application cores (bead rac-8f7.8)
    (:rac_aclh_to_clh_d,                _SYM_ACLH_TO_CLH_D),
    (:rac_aclh_assemble_full_d,         _SYM_ACLH_ASSEMBLE_FULL_D),
    (:rac_npc_in_np_d,                  _SYM_NPC_IN_NP_D),
    (:rac_npc_poly_threshold,           _SYM_NPC_POLY_THRESHOLD),
    (:rac_gibbs_reduction_d,            _SYM_GIBBS_REDUCTION_D),
    (:rac_gibbs_continuity_check_d,     _SYM_GIBBS_CONTINUITY_D),
    (:rac_gibbs_trace_norm_d,           _SYM_GIBBS_TRACE_NORM_D),
    (:rac_comham_factorize_d,           _SYM_COMHAM_FACTORIZE_D),
    (:rac_comham_sk_gate_count,         _SYM_COMHAM_SK_GATE_COUNT),
    (:rac_hamsim_decompose_d,           _SYM_HAMSIM_DECOMPOSE_D),
    (:rac_hamsim_clear,                 _SYM_HAMSIM_CLEAR),
    (:rac_hamsim_gate_complexity,       _SYM_HAMSIM_GATE_COMPLEXITY),
    # partition-function cores (bead rac-gf8.8)
    (:rac_partition_Z_d,                _SYM_PARTITION_Z_D),
    (:rac_free_energy_d,                _SYM_FREE_ENERGY_D),
    (:rac_partition_commuting_d,        _SYM_PARTITION_COMMUTING_D),
    (:rac_partition_transfer_d,         _SYM_PARTITION_TRANSFER_D),
    (:rac_lambda_min_herm_d,            _SYM_LAMBDA_MIN_HERM_D),
)

function __init__()
    if !isfile(LIBRAC_PATH)
        error("RoundingAlmostCommuting: librac.so not found at \"$LIBRAC_PATH\".\n" *
              "Build it:  cmake -S . -B build && cmake --build build   (in the repo root)\n" *
              "or point at an existing build:  " *
              "RoundingAlmostCommuting.set_librac_path!(\"/abs/path/librac.so\")  (then restart Julia)")
    end
    # Pre-load the SYSTEM libgmp.so.10 with RTLD_GLOBAL before librac/libflint are
    # mapped, to work around the Julia bundled-libgmp ABI mismatch (libflint
    # resolves __gmpn_* against the wrong libgmp otherwise). Load-bearing on this
    # machine (carried verbatim from the sibling). KEEP.
    try
        Libdl.dlopen("/lib/x86_64-linux-gnu/libgmp.so.10",
                     Libdl.RTLD_NOW | Libdl.RTLD_GLOBAL)
    catch
        try
            Libdl.dlopen("libgmp.so.10", Libdl.RTLD_NOW | Libdl.RTLD_GLOBAL)
        catch
            # silently ignore on systems without a discoverable system libgmp
        end
    end
    flags = Libdl.RTLD_NOW | Libdl.RTLD_GLOBAL | Libdl.RTLD_DEEPBIND
    _LIBRAC_HANDLE[] = Libdl.dlopen(LIBRAC_PATH, flags)
    for (sym, ref) in _ALL_SYMS
        ref[] = Libdl.dlsym(_LIBRAC_HANDLE[], sym)
    end
    # The arb certifiers (bead rac-8f7.7) hand back raw FLINT handles across the ABI;
    # bind FLINT's own ABI (arb_init/_clear/_set_d, the lo/hi extractors, acb_mat_*)
    # so the Julia-side double-in/ball-out shims (flint_arb.jl) can allocate, populate,
    # and read the arb_t/acb_mat_t. libflint is already RTLD_GLOBAL via librac; dlopen
    # it explicitly so a missing symbol fails loud here, not at the first certifier call.
    _flint_init()
    return nothing
end
