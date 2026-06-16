# docs/make.jl — the Documenter.jl build for RoundingAlmostCommuting.jl
# (bead rac-d3a.3 established the site; it mirrors the sibling
# ../almost-idempotent-channels/docs/make.jl, renamed aic -> rac).
#
# The site is built from an ISOLATED docs environment (docs/Project.toml:
# Documenter + a path-dev'd RoundingAlmostCommuting + LinearAlgebra), NOT from
# the package's own deps. Documenter is therefore not a package dependency.
#
# `doctest = true`: every `jldoctest` block is EXECUTED and its output checked.
# The Julia surface is now FULLY bound (the qubit toolbox pinch/snap, the local
# Pauli bijection, the headline round_hamiltonian, the arb-path certifiers, and
# the Section-6 application verbs), so the tutorials and how-to recipes carry
# EXECUTED `@example` blocks that call the real verbs against build/librac.so. The
# numbers rendered in those blocks are live output, not transcription. (Mirror of
# the sibling's "@example blocks are the live versions" discipline.) Loading the
# module runs its `__init__`, which `dlopen`s build/librac.so — so the C core must
# be built first (see ../BUILDING.md).
#
# Math is PLAIN KaTeX (Documenter's default mathengine) — no custom macros — so
# every page renders without a macro-config dependency.
#
# Rule 13: NO `deploydocs`, NO CI. The site must just BUILD locally
# (`julia --project=docs -e 'using Pkg; Pkg.instantiate(); include("docs/make.jl")'`).
# Loading the module runs its `__init__`, which `dlopen`s build/librac.so — so
# the C core must be built first (see ../BUILDING.md).

using Documenter
using RoundingAlmostCommuting

# Make the package's own docstrings doctestable (so any `jldoctest` in a docstring
# runs against the package namespace).
DocMeta.setdocmeta!(
    RoundingAlmostCommuting,
    :DocTestSetup,
    :(using RoundingAlmostCommuting, LinearAlgebra);
    recursive = true,
)

makedocs(
    sitename = "RoundingAlmostCommuting.jl",
    authors = "Tobias Osborne",
    modules = [RoundingAlmostCommuting],
    # Rule 13: we never deploy, and this repo has no configured git origin, so
    # Documenter cannot (and need not) auto-derive a remote for source links.
    # Disable remote source links rather than hard-coding a possibly-absent
    # origin — the site builds from any clone, with or without a remote.
    remotes = nothing,
    format = Documenter.HTML(
        prettyurls = get(ENV, "CI", nothing) == "true",
        canonical = nothing,
        edit_link = nothing,
        # No repolink: with `remotes = nothing` (no configured git origin; Rule 13
        # local-only) there is no remote to link the "GitHub" header button to.
        sidebar_sitename = true,
        collapselevel = 1,
        # We are not deploying (Rule 13), so the auto-extracted Project.toml
        # version is unavailable (the docs env is isolated). Pin the inventory
        # version explicitly to silence the two cosmetic HTMLWriter warnings.
        inventory_version = "0.1.0",
    ),
    pages = [
        "Home" => "index.md",
        "Getting started" => [
            "Installation" => "getting_started/install.md",
            "Quick start"  => "getting_started/quickstart.md",
        ],
        "Tutorials" => [
            "Overview"                  => "tutorials/index.md",
            "The pinch/snap pipeline"   => "tutorials/pipeline.md",
            "The eps = 0 oracle"        => "tutorials/eps0_oracle.md",
            "The worked triangle"       => "tutorials/triangle.md",
        ],
        "How-to guides" => [
            "Overview"                          => "howto/index.md",
            "Pinch a term into a gapped pivot"  => "howto/pinch.md",
            "Snap a near-degenerate term"       => "howto/snap.md",
            "Decide gapped vs degenerate"       => "howto/gap_or_snap.md",
            "Round a 2-local Hamiltonian"       => "howto/round.md",
            "Certify the per-term bound"        => "howto/certify_bound.md",
            "Check exact commutation"           => "howto/check_commutation.md",
            "Use the NP-containment check"      => "howto/np_containment.md",
        ],
        "Explanation" => [
            "Overview"                          => "explanation/index.md",
            "The mathematics"                   => "explanation/math_story.md",
            "Certified arithmetic"              => "explanation/certified_arithmetic.md",
            "The two small parameters"          => "explanation/two_parameters.md",
            "Architecture: C + FLINT + Julia"   => "explanation/architecture.md",
            "Design decisions and known limits" => "explanation/design_limits.md",
            "CM comparison: round vs PT vs exact" => "explanation/cm_comparison.md",
        ],
        "Reference" => [
            "Overview"          => "reference/index.md",
            "API"               => "reference/api.md",
            "Notation glossary" => "reference/notation.md",
            "Bibliography"      => "reference/bibliography.md",
        ],
    ],
    doctest = true,
    # `linkcheck` would hit the network (Rule 13: local-only); keep it off.
    # `warnonly`: do NOT fail the build on a missing-docstring cross-reference or a
    # docstring that lives only in the package (the algorithm verbs are not bound
    # yet — most of the API is forthcoming). Doctest FAILURES still error (they
    # are not in this list), so the three live docstrings remain a real gate.
    warnonly = [:missing_docs, :cross_references, :docs_block],
)

# No deploydocs — Rule 13 (no CI / no auto-deploy); the site builds locally only.
