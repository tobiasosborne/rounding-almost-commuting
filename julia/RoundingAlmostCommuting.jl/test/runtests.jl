# runtests.jl — the top-level test entry point (bead rac-8f7.10). Mirror of the
# sibling ../almost-idempotent-channels/.../test/runtests.jl: a smoke testset
# (native bridge + libpath), the shared deterministic fixtures (fixtures.jl), and
# the four cross-check pillars CORE / ROUND / APPS / AQUA, plus the ABI/marshalling
# infrastructure testsets the ccall layer rests on.
#
# THE FIVE PILLARS (CLAUDE.md Rule 6 — cross-checks over unit tests):
#   smoke   the Julia -> librac.so bridge + CMake-injected version (no regression);
#   infra   the value-types, flat-array marshalling, and dlsym symbol table the ccall
#           wrappers rest on (a marshalling drift is a silent corruption);
#   cores   the Layer-0/1 EXACT-equality oracles (thm:pinch, snap lemma) + Pauli
#           round-trip + transpose discriminator + the gap-or-snap boundary;
#   round   round_hamiltonian end-to-end: the concrete triangle, the EXPLICIT
#           hat_h_ij of main.tex:905-909, bound certification (empirical <= 216,
#           mutation-non-vacuous), exact post-rounding commutation, double-vs-arb@53;
#   apps    the §6 application cores (npc/gibbs/comham/hamsim) + the arb certifiers;
#   show    the high-level paper-reading verbs + the value-type rendering;
#   aqua    the Aqua structural gate (ambiguities, piracies, stale deps).
#
# Files: fixtures.jl (shared Hamiltonian constructors), test_cores.jl (qubit toolbox
# + Pauli + boundary), test_round.jl (the headline + triangle + bound cert),
# test_apps.jl (§6 applications), test_arb.jl (certifiers), test_show.jl (API + show),
# test_aqua.jl, and the infra suites (test_types / test_marshal / test_symbols).

using RoundingAlmostCommuting
using Test
using LinearAlgebra
using Random        # deterministic RNG for the random bound-certification sweeps
using Aqua          # the structural quality gate (test_aqua.jl)

include("fixtures.jl")   # shared deterministic Hamiltonian constructors

@testset "RoundingAlmostCommuting" begin
    @testset "native bridge (rac_version)" begin
        v = rac_version()
        @test v isa String
        @test !isempty(v)
        @test startswith(v, "rac ")
        @test !occursin("0.0.0-dev", v)   # CMake injected the real version
    end

    @testset "libpath discovery" begin
        @test isfile(librac_path())
    end

    @testset "infra: value-types (bead rac-8f7.1)" begin
        include("test_types.jl")
    end

    @testset "infra: marshalling (bead rac-8f7.2)" begin
        include("test_marshal.jl")
    end

    @testset "infra: symbol table (bead rac-8f7.3)" begin
        include("test_symbols.jl")
    end

    @testset "cores (qubit toolbox + Pauli + boundary)" begin
        include("test_cores.jl")
    end

    @testset "round (headline + triangle hat_h_ij + bound cert)" begin
        include("test_round.jl")
    end

    @testset "apps (npc / gibbs / comham / hamsim)" begin
        include("test_apps.jl")
    end

    @testset "models (tfim_chain / ising_grid_2d / near_commuting_chain)" begin
        include("test_models.jl")
    end

    @testset "freefermion (exact TFIM: dispersion / e(g) / finite-n / PT / gap / f)" begin
        include("test_freefermion.jl")
    end

    @testset "ed (uncapped ED: lift==C / λ_min==free-fermion / Z / rounded-classical)" begin
        include("test_ed.jl")
    end

    @testset "perturbation (PT series e_PT(g;order) / HTE f(β) from local Tr H, Tr H²)" begin
        include("test_perturbation.jl")
    end

    @testset "partition (C Z/F == ED; free_energy_commuting(rounded) == dense; transfer)" begin
        include("test_partition.jl")
    end

    @testset "arb certifiers (bead rac-8f7.7)" begin
        include("test_arb.jl")
    end

    @testset "show (high-level API + rendering)" begin
        include("test_show.jl")
    end

    @testset "Aqua" begin
        include("test_aqua.jl")
    end
end
