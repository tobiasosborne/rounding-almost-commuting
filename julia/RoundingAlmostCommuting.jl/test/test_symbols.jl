# test_symbols.jl — the dlsym symbol-table contract (bead rac-8f7.3). Mirrors the
# sibling registry ../almost-idempotent-channels/.../src/libaic.jl:67-84 (one
# const _SYM_*::Ref{Ptr{Cvoid}} + tuple entry per C entry point), adapted to THIS
# project's bound C cores.
#
# THE CONTRACT (acceptance, bead rac-8f7.3): every C symbol a ccall wrapper
# invokes has a matching _SYM_* Ref dlsym'd in __init__; a missing symbol surfaces
# as a LOUD dlsym error at load, not a segfault; rac_version still resolves (no
# regression).
#
# Cross-checks (Rule 5/7 — every assertion checks a known value or a named error
# at the boundary; NO "runs without errors"):
#   S1  rac_version still resolves and returns a real CMake-injected string (no
#       regression from the registry expansion);
#   S2  every (sym, ref) in the registry _ALL_SYMS dlsym'd to a NON-NULL handle in
#       __init__ — the proof dlsym succeeded for each bound core;
#   S3  the registry actually COVERS the bead-named bound families (the qubit
#       toolbox, the Pauli layer, the rounding pipeline) — a registry that dropped
#       a family would silently leave a future ccall wrapper with a NULL Ref;
#   S4  every registered symbol name is genuinely defined in the loaded librac.so
#       (Libdl.dlsym against the handle does not throw) — the registry has no
#       typo'd / stale name that would fail loudly only when its wrapper first fires;
#   S5  NON-VACUITY (mutation oracle): a bogus symbol name dlsym'd against the live
#       handle throws a loud error (ErrorException), NOT a segfault — confirming the
#       __init__ loop's failure mode is the loud one the contract promises.
#
# Assumes `using RoundingAlmostCommuting, Test` from runtests.jl. Reaches the
# module-private registry (_ALL_SYMS, the _SYM_* Refs, _LIBRAC_HANDLE) via the
# module-qualified name, exactly as the sibling's tests reach underscore helpers.

using Libdl

const _RACS = RoundingAlmostCommuting

@testset "S1 rac_version still resolves (no regression)" begin
    v = rac_version()
    @test v isa String
    @test !isempty(v)
    @test startswith(v, "rac ")
    @test !occursin("0.0.0-dev", v)
    # The Ref backing rac_version is non-NULL: __init__ dlsym'd it.
    @test _RACS._SYM_VERSION[] != C_NULL
end

@testset "S2 every registry Ref dlsym'd non-NULL in __init__" begin
    @test !isempty(_RACS._ALL_SYMS)
    for (sym, ref) in _RACS._ALL_SYMS
        # __init__ assigned ref[] = dlsym(handle, sym). A NULL Ref would mean the
        # entry was never resolved — exactly the silent-NULL failure the contract
        # forbids.
        @test ref[] != C_NULL  # symbol $(sym) must be resolved
    end
end

@testset "S3 registry covers the bead-named bound families" begin
    registered = Set(first(e) for e in _RACS._ALL_SYMS)
    # The 2x2 qubit toolbox (rac_qubit2x2.h / rac_pinch.h / rac_snap.h):
    qubit = (:rac_2x2_herm_eig_d, :rac_2x2_gap_d, :rac_2x2_opnorm_herm_d,
             :rac_2x2_commutator_norm_d, :rac_2x2_pinch_d, :rac_2x2_snap_d)
    # The Pauli layer (rac_pauli.h):
    pauli = (:rac_pauli_coeff_d, :rac_local_pauli_decompose_d,
             :rac_local_pauli_recompose_d)
    # The rounding pipeline (rac_round.h):
    pipeline = (:rac_round_hamiltonian_d, :rac_rounded_clear,
                :rac_round_max_pair_comm_d)
    # The arb certifiers (bead rac-8f7.7): round pipeline + lemma bounds.
    arb = (:rac_round_term_err_arb, :rac_round_max_pair_comm_arb,
           :rac_commutator_tri_bound_arb, :rac_transitivity_residual_arb,
           :rac_transitivity_almost_bound_arb, :rac_lambda_min_herm_arb,
           :rac_op_norm_ptrace_lhs_arb, :rac_op_norm_ptrace_rhs_arb,
           :rac_double_cheese_term_arb, :rac_comm_propagates_normC_arb)
    # The Section-6 application cores (bead rac-8f7.8): aclh / npc / gibbs / comham /
    # hamsim (the double path).
    apps = (:rac_aclh_to_clh_d, :rac_aclh_assemble_full_d,
            :rac_npc_in_np_d, :rac_npc_poly_threshold,
            :rac_gibbs_reduction_d, :rac_gibbs_continuity_check_d,
            :rac_gibbs_trace_norm_d,
            :rac_comham_factorize_d, :rac_comham_sk_gate_count,
            :rac_hamsim_decompose_d, :rac_hamsim_clear,
            :rac_hamsim_gate_complexity)
    # The partition-function cores (bead rac-gf8.8): dense Z / free energy, the classical
    # commuting Z, the O(n) transfer Z, and the double-path lambda_min extractor.
    partition = (:rac_partition_Z_d, :rac_free_energy_d, :rac_partition_commuting_d,
                 :rac_partition_transfer_d, :rac_lambda_min_herm_d)
    for s in (qubit..., pauli..., pipeline..., arb..., apps..., partition...)
        @test s in registered  # family member $(s) must be in _ALL_SYMS
    end
    # And rac_version itself stays registered.
    @test :rac_version in registered
end

@testset "S4 every registered name is defined in librac.so" begin
    h = _RACS._LIBRAC_HANDLE[]
    @test h != C_NULL
    for (sym, _) in _RACS._ALL_SYMS
        # Re-dlsym against the live handle: a typo'd / stale name throws here. This
        # is the same call __init__ makes, so it cannot pass __init__ yet fail now;
        # the value is catching a registry name that was added without a matching C
        # export (would otherwise fail loudly only when the wrapper first fires).
        @test Libdl.dlsym(h, sym) != C_NULL
    end
end

@testset "S5 non-vacuity: a bogus symbol fails LOUD, not by segfault" begin
    h = _RACS._LIBRAC_HANDLE[]
    # dlsym of a name librac.so does not export must THROW (the loud failure mode
    # the __init__ loop relies on), proving the registry's resolution step is the
    # loud guard the contract promises — not a silent NULL that segfaults later.
    @test_throws ErrorException Libdl.dlsym(h, :rac_this_symbol_does_not_exist_zzz)
    # dlsym_e is the non-throwing variant: it returns C_NULL for the same name,
    # confirming the bogus name is genuinely absent (the throw above is real, not
    # an unrelated error).
    @test Libdl.dlsym_e(h, :rac_this_symbol_does_not_exist_zzz) == C_NULL
end

@testset "S6 FLINT ABI bindings dlsym'd non-NULL (bead rac-8f7.7)" begin
    # The arb certifiers hand back raw FLINT handles; _flint_init dlsym's FLINT's own
    # ABI (arb_init/_clear/_set_d, the lo/hi extractors, acb_mat_*) so flint_arb.jl can
    # allocate/populate/read them. A NULL FLINT Ref would segfault the first certifier.
    @test _RACS._LIBFLINT_HANDLE[] != C_NULL
    @test !isempty(_RACS._ALL_FLINT_SYMS)
    for (sym, ref) in _RACS._ALL_FLINT_SYMS
        @test ref[] != C_NULL  # FLINT symbol $(sym) must be resolved
        @test Libdl.dlsym(_RACS._LIBFLINT_HANDLE[], sym) != C_NULL
    end
    # the FLINT struct sizes used for the opaque buffers match the gcc probe (a wrong
    # size corrupts the heap silently — pin them).
    @test _RACS._SZ_ARB == 48
    @test _RACS._SZ_ACB == 96
    @test _RACS._SZ_ACB_MAT == 32
    @test _RACS._OFF_ACB_MAT_ROWS == 24
end
