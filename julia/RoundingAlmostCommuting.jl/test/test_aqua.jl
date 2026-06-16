# test_aqua.jl — the Aqua.jl quality gate (bead rac-8f7.10, mirror of the sibling
# ../almost-idempotent-channels/.../test/test_aqua.jl). Aqua catches the structural
# defects unit tests miss: method ambiguities, undefined exports, stale /
# under-constrained deps, and TYPE PIRACY.
#
# THIS PACKAGE OWNS ALL ITS METHODS. Unlike the sibling (which extends
# LinearAlgebra.factorize on its own type), RoundingAlmostCommuting only adds
# methods on Base.show / Base.in / Base.minimum / Base.maximum DISPATCHING ON ITS
# OWN value-types (CertifiedBracket, RacTerm, RacHamiltonian, RacRounded, the §6
# result types) — a method "owned" by our type is NOT piracy. Aqua confirms it
# (probed clean 2026-06-16: ambiguities + piracies + stale_deps + deps_compat all OK).
#
# undocumented_names is OFF: docstrings are finalized on the EXPORTED verbs/types
# (api.jl / api_qubit.jl / api_apps.jl), but Aqua's undocumented_names also flags
# internal names; gating on it would be premature. The acceptance criterion is
# "Aqua passes with no piracies/ambiguities", which the explicit flags below cover.
#
# Assumes `using RoundingAlmostCommuting, Test` + `using Aqua`.

@testset "Aqua quality gate" begin
    Aqua.test_all(RoundingAlmostCommuting;
                  ambiguities=true,
                  unbound_args=true,
                  undefined_exports=true,
                  stale_deps=true,
                  deps_compat=true,
                  piracies=true,
                  project_extras=true,
                  undocumented_names=false)
end
