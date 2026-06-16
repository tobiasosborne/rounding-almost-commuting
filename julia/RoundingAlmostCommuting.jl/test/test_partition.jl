# test_partition.jl — cross-check suite for the C (LAPACK) partition-function verbs
# (api_partition.jl / ccall_partition.jl, bead rac-gf8.8 of epic rac-gf8 "rounding vs PT
# vs exact"). The verbs go through librac (rac_partition.h: rac_partition_Z_d /
# rac_free_energy_d / rac_partition_commuting_d / rac_partition_transfer_d; rac_weyl.h:75
# rac_lambda_min_herm_d). Every assertion checks them against an INDEPENDENT baseline
# (CLAUDE.md Rule 5/6 — never the same code path):
#
#   P1 the dense C verbs (partition_function_c / free_energy_c / lambda_min) match the
#      pure-Julia exact diagonalization (ed.jl: partition_function / free_energy /
#      ground_energy — Julia eigvals on the Julia tensor-lift, a DIFFERENT path) AND a
#      THIRD hand-rolled log-sum-exp over the spectrum, on the worked triangle, to 1e-10;
#   P2 free_energy_commuting on a ROUNDED Hamiltonian (the classical joint-eigenbasis C
#      core, rac_partition_commuting_d) equals partition_function/free_energy via the
#      DENSE path (ed.jl AND partition_function_c) to 1e-10 — the rounded model is
#      genuinely classical (its Z is the classical sum, .cmx_scope.json OBJECTIVE 3);
#   P3 partition_function_commuting == partition_function_c on a commuting Hhat to 1e-10
#      (the dense path is the joint-eigenbasis path's documented cross-check,
#      rac_partition.h:66), and partition_function_transfer == both on a rounded CHAIN
#      (the O(n) path, rac_partition.h:138), past the dense n=4 cap (n=6);
#   P4 the keep-the-abort-out-of-Julia guards: beta <= 0, the dense n>4 cap, and (for the
#      RacHamiltonian forms) a clean ArgumentError BEFORE the C SIGABRT.
#
# GROUND TRUTH: the worked triangle (main.tex:748, fixtures.jl triangle_hamiltonian, n=3,
# within the dense 2^n<=16 cap) and the TFIM chain (rounds to the classical Ising chain
# -sJ ZZ, exactly commuting AND a 1D chain — drives the commuting/transfer paths).
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra` from runtests.jl; reuses the
# fixtures (triangle_hamiltonian / commuting_triangle) from fixtures.jl.

const _RACP = RoundingAlmostCommuting

# INDEPENDENT log-sum-exp logZ from a precomputed spectrum (the lambda_min-shifted stable
# form), a THIRD path built HERE so it reuses neither the C core nor ed.jl's logsumexp.
function _p_logZ_from_spectrum(ev, β)
    e0 = minimum(ev)
    return -β * e0 + log(sum(exp(-β * (e - e0)) for e in ev))
end

@testset "P1 dense C verbs == Julia ED == hand-rolled logZ on the triangle (1e-10)" begin
    H = triangle_hamiltonian()                       # the worked example, n=3 (<=4)
    ev = spectrum(H)                                  # ed.jl: Julia eigvals on the Julia lift
    # lambda_min: C rac_lambda_min_herm_d vs ed.jl ground_energy (eigmin) vs min spectrum.
    @test lambda_min(H) ≈ ground_energy(H) atol = 1e-10
    @test lambda_min(H) ≈ minimum(ev) atol = 1e-10
    # lambda_min on the bare assembled matrix agrees too (the AbstractMatrix method).
    M = Matrix(hamiltonian_matrix(H))
    @test lambda_min(M) ≈ minimum(ev) atol = 1e-10
    for β in (0.25, 1.0, 4.0, 12.0)
        Zc = partition_function_c(H, β)
        fc = free_energy_c(H, β)
        # C dense Z == pure-Julia ED Z (ed.jl, DIFFERENT path) == hand-rolled logsumexp.
        @test Zc ≈ partition_function(H, β) rtol = 1e-10
        @test log(Zc) ≈ _p_logZ_from_spectrum(ev, β) atol = 1e-10
        # C free energy == ED free energy, and == -(1/β) ln Z internally consistent.
        @test fc ≈ free_energy(H, β) atol = 1e-10
        @test fc ≈ -log(Zc) / β atol = 1e-10
    end
end

@testset "P2 free_energy_commuting(rounded) == dense free_energy/Z (ED + C) (1e-10)" begin
    # The triangle rounds to an EXACTLY COMMUTING Hhat; its classical joint-eigenbasis Z
    # (rac_partition_commuting_d) must equal the GENERAL dense Z (both ed.jl and the C
    # dense verb) — the rounded model is genuinely classical.
    H = triangle_hamiltonian()
    R = round_hamiltonian(H, 0.5)                     # eps in (0,1]; output exactly commuting
    Hhat = rounded(R)
    @test max_pair_commutator(Hhat) < 1e-10          # commuting precondition (or the C core aborts)
    evhat = spectrum(Hhat)
    for β in (0.5, 2.0, 6.0)
        Zcomm = partition_function_commuting(Hhat, β) # joint-eigenbasis C core
        fcomm = free_energy_commuting(Hhat, β)
        # classical Z == dense Z (ED, a DIFFERENT path) == dense Z (C dense verb).
        @test Zcomm ≈ partition_function(Hhat, β) rtol = 1e-10
        @test Zcomm ≈ partition_function_c(Hhat, β) rtol = 1e-10
        @test log(Zcomm) ≈ _p_logZ_from_spectrum(evhat, β) atol = 1e-10
        # free_energy_commuting == dense free energy (ED) == dense C free energy.
        @test fcomm ≈ free_energy(Hhat, β) atol = 1e-10
        @test fcomm ≈ free_energy_c(Hhat, β) atol = 1e-10
    end
end

@testset "P3 commuting & transfer agree with dense (rounded TFIM chain, past n=4)" begin
    # commuting_triangle: an EXACTLY commuting fixture (all Z/I, diagonal) — n=3.
    Hc = commuting_triangle()
    @test max_pair_commutator(Hc) < 1e-10
    for β in (0.5, 2.0)
        @test partition_function_commuting(Hc, β) ≈ partition_function_c(Hc, β) rtol = 1e-10
        @test free_energy_commuting(Hc, β) ≈ free_energy_c(Hc, β) atol = 1e-10
    end
    # The rounded TFIM chain is exactly commuting AND a 1D open chain -> the O(n) transfer
    # path applies and equals the dense paths for n<=4, then scales PAST the dense cap.
    H4, _ = tfim_chain(4, 1.0, 0.3; periodic=false)
    eps4 = tfim_chain_epsilon(4, 1.0, 0.3; periodic=false)
    R4 = round_hamiltonian(H4, eps4)
    Hhat4 = rounded(R4)
    @test max_pair_commutator(Hhat4) < 1e-10
    for β in (0.5, 2.0, 5.0)
        Ztr = partition_function_transfer(Hhat4, β)   # O(n) chain, NOT 2^n
        @test Ztr ≈ partition_function_c(Hhat4, β) rtol = 1e-10        # dense C
        @test Ztr ≈ partition_function_commuting(Hhat4, β) rtol = 1e-10 # joint eigenbasis
        @test Ztr ≈ partition_function(Hhat4, β) rtol = 1e-10           # pure-Julia ED
    end
    # PAST the dense cap: n=6 transfer Z is finite & positive (the dense verbs would
    # ArgumentError here); cross-checked against the pure-Julia ED, which is uncapped.
    H6, _ = tfim_chain(6, 1.0, 0.3; periodic=false)
    eps6 = tfim_chain_epsilon(6, 1.0, 0.3; periodic=false)
    Hhat6 = rounded(round_hamiltonian(H6, eps6))
    for β in (0.5, 2.0)
        Ztr6 = partition_function_transfer(Hhat6, β)
        @test Ztr6 > 0 && isfinite(Ztr6)
        @test log(Ztr6) ≈ log_partition_function(Hhat6, β) atol = 1e-8   # uncapped ED logZ
    end
end

@testset "P4 keep-the-abort-out-of-Julia guards (clean ArgumentError, no SIGABRT)" begin
    H = triangle_hamiltonian()
    # beta <= 0 throws in Julia (the C core asserts beta > 0, rac_partition.h:69).
    @test_throws ArgumentError partition_function_c(H, 0.0)
    @test_throws ArgumentError partition_function_c(H, -1.0)
    @test_throws ArgumentError free_energy_c(H, -0.5)
    @test_throws ArgumentError partition_function_commuting(commuting_triangle(), 0.0)
    @test_throws ArgumentError free_energy_commuting(commuting_triangle(), -1.0)
    @test_throws ArgumentError partition_function_transfer(H, 0.0)
    # the dense 2^n cap (rac_aclh.h:101): n=6 > 4 throws in Julia BEFORE the C abort.
    H6, _ = tfim_chain(6, 1.0, 0.3; periodic=false)
    @test_throws ArgumentError partition_function_c(H6, 1.0)
    @test_throws ArgumentError free_energy_c(H6, 1.0)
    @test_throws ArgumentError lambda_min(H6)
    # the transfer path is NOT capped (the whole point is O(n)) — n=6 must NOT throw on n.
    Hhat6 = rounded(round_hamiltonian(H6, tfim_chain_epsilon(6, 1.0, 0.3; periodic=false)))
    @test partition_function_transfer(Hhat6, 1.0) > 0
end
