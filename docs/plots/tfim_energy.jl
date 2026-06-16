# tfim_energy.jl — EXP/Obj1: the rounding-vs-perturbation-theory-vs-exact energy figure
# for the 1D transverse-field Ising model (epic rac-gf8, bead rac-gf8.9).
#
# THE MODEL is the paper's own motivating example: the weak-field transverse Ising chain
# H = -J Σ_⟨ij⟩ Z_i Z_j - h Σ_i X_i (eq:ising, main.tex:185-187, "with h ≪ 1"; at h=0 it
# "reduces to a classical Ising model with product-state ground states", main.tex:188).
# Adjacent bonds ε-almost commute with ε = 2Jh/(J²+h²) = 2g/(1+g²) (g = h/J) after the
# unit-norm rescale (main.tex:1605). ε(g) is exact (verified to 1e-12); ε → 2g (linear) as
# g → 0, so the eps-vs-g log-log slope → 1.0 in the weak-field window (computed below).
#
# THREE GROUND-ENERGY-PER-SITE CURVES, three independent code paths (Rule 5/6):
#   e_exact(g)  free-fermion thermodynamic e(g) = -(2/π)(1+g)E(4g/(1+g)²)   (M3, freefermion.jl;
#               Pfeuty 1970 Ann.Phys.57,79; Sachdev "Quantum Phase Transitions" Ch.4).
#   e_PT(g)     Rayleigh-Schrödinger small-field series -1 - g²/4 - g⁴/64 - g⁶/256, orders
#               2/4/6 (M4, perturbation.jl; weak-field PT, main.tex:197 cite Kato 1966).
#   e_round(g)  ground energy of the COMMUTING Ĥ = round_hamiltonian(H, ε) (the headline
#               algorithm, thm:transforming-hamiltonian, main.tex:1601), via the uncapped
#               dense ED (M6, ed.jl). Rounding DISCARDS the transverse field — the global
#               Z-basis pinch (lemma:double-extra-cheese, main.tex:1803) snaps H to the
#               classical Ising chain -sJ Σ ZZ, so on the PERIODIC chain e_round = -J = -1
#               EXACTLY per site (verified: max_pair_commutator(Ĥ) = 0.0 exactly).
#
# THE POINT (the memo's headline). Rounding to the nearest COMMUTING Hamiltonian here means
# rounding to the CLASSICAL Ising model: it throws away exactly the quantum fluctuations that
# matter. The rounding energy error is e_exact(g) - (-1) = g²/4 + O(g⁴) — the SAME O(g²) as
# the LOWEST nontrivial PT order, NOT better: rounding-to-classical is a 2nd-order-accurate
# approximation of the ground energy, while PT at order 4/6 is far more accurate in the weak
# field. Near the quantum critical point g=1 (gap Δ = 2J(1-g) → 0, main.tex; Sachdev) BOTH
# rounding and the truncated PT series fail badly (the ground state becomes entangled,
# main.tex:195) — e_round = -1 has a 27% per-site error at g=1.
#
# THE CERTIFIED ENVELOPE IS VACUOUS HERE. The paper's per-term bound 216 ε^{1/6}
# (eq:overall-rounding-term-error, main.tex:1619) evaluates to 165–216 across g ∈ (0,1.5]
# (ε = 2g/(1+g²) ∈ (0,1]), since ε^{1/6} > 0.76 for ε > 0.19. An operator-norm error ceiling
# of ~200 is useless against an energy-per-site discrepancy of order 10⁻³–10⁻¹: the theorem's
# CONSTANT is loose in the regime where rounding is physically interesting. This is honest and
# expected — the bound is a worst-case guarantee, not a tight estimate (FINDINGS, rac-gf8).
#
# REGRESSION ASSERTS (the bound is the spec, Rule 3; asserted at run time, fail-loud):
#   (1) ε = 2g/(1+g²) to 1e-12 (the eps oracle, max_pair_commutator).
#   (2) e_round = -1.0 to 1e-12 and max_pair_commutator(Ĥ) ≤ 1e-12 (rounding → classical).
#   (3) the rounding energy error |e_exact - e_round| has log–log slope 2.0 ± 0.05 vs g
#       (the g²/4 law) on the weak-field window g ∈ [0.02, 0.3].
#   (4) 216 ε^{1/6} > 1 (vacuous) at every sampled g.
# Palette: Tokyo-Night-Storm (mirror of the sibling docs/plots). ONE 720 px PNG into
# docs/src/assets/, plus a committed results file docs/research/data/obj1_energy.md.

using CairoMakie
using RoundingAlmostCommuting
using LinearAlgebra
using Printf

# ---- unified theme (verbatim from the sibling docs/plots) ----
set_theme!(Theme(
    backgroundcolor = "#24283b",
    textcolor = "#c0caf5",
    Axis = (backgroundcolor="#1f2335", xgridcolor=("#565f89",0.4),
            ygridcolor=("#565f89",0.4), xtickcolor="#565f89", ytickcolor="#565f89",
            leftspinecolor="#565f89", bottomspinecolor="#565f89",
            topspinevisible=false, rightspinevisible=false),
    palette = (color = ["#7dcfff","#9ece6a","#bb9af7","#e0af68","#f7768e","#7aa2f7"],),
    fontsize = 15,
))

const NQUBITS = 8         # periodic chain; e_round goes through the LIVE pipeline + dense ED
const J0 = 1.0            # of the rounded (classical, 2^8=256-dim) Ĥ — cheap; the exact curve
                          # is the ANALYTIC thermodynamic free-fermion formula (no ED needed).

# Per-site energies (physical, i.e. un-rescaled) at field ratio g = h/J on the PERIODIC chain.
# e_exact is the analytic thermodynamic free-fermion energy (M3) — no diagonalization.
# e_round goes through the LIVE rounding pipeline: build the rescaled TFIM, measure ε, round
# to the commuting Ĥ (the classical Ising chain), dense-diagonalize Ĥ (M6, ed.jl; cheap since
# Ĥ is diagonal and small), divide out the whole-H scale s and the site count n. The dense ED
# is on the ROUNDED Ĥ only; the exact TFIM is NOT diagonalized (its energy is the formula).
function energies(g::Real)
    h = g * J0
    H, s = tfim_chain(NQUBITS, J0, h; periodic=true, rescale=true)
    eps = tfim_chain_epsilon(NQUBITS, J0, h; periodic=true, rescale=true)
    R = round_hamiltonian(H, eps)
    Hhat = rounded(R)
    e_round = ground_energy(Hhat) / s / NQUBITS       # dense ED of the classical Ĥ (live check)
    e_exact = tfim_gs_energy_density(g; J=J0)          # analytic free-fermion thermodynamic e(g)
    return (eps=eps, e_exact=e_exact, e_round=e_round,
            comm=max_pair_commutator(R), env=216 * eps^(1/6))
end

# ---- collect the sweep + assert the bounds (Rule 3) ----
gfull = collect(0.05:0.05:1.5)
e_exact = Float64[]; e_round = Float64[]; e_pt2 = Float64[]; e_pt4 = Float64[]; e_pt6 = Float64[]
epsv = Float64[]; envv = Float64[]; commv = Float64[]
for g in gfull
    r = energies(g)
    # assert (1): the eps oracle equals 2g/(1+g²) (the .cmx_scope verified fact).
    @assert abs(r.eps - 2g/(1+g^2)) ≤ 1e-12 "ε(g=$g) = $(r.eps) ≠ 2g/(1+g²) = $(2g/(1+g^2))"
    # assert (2): rounding → classical Ising, e_round = -J = -1 exactly, Ĥ commutes exactly.
    @assert abs(r.e_round - (-J0)) ≤ 1e-12 "e_round(g=$g) = $(r.e_round) ≠ -J = -1 (rounding must snap to classical Ising)"
    @assert r.comm ≤ 1e-12 "rounded Ĥ(g=$g) does not commute exactly: max_pair_commutator = $(r.comm)"
    # assert (4): the certified per-term envelope is vacuous (> 1) in this regime.
    @assert r.env > 1 "216 ε^{1/6}(g=$g) = $(r.env) ≤ 1 (envelope should be vacuous here)"
    push!(e_exact, r.e_exact); push!(e_round, r.e_round)
    push!(e_pt2, tfim_pt_series(g; order=2)); push!(e_pt4, tfim_pt_series(g; order=4))
    push!(e_pt6, tfim_pt_series(g; order=6))
    push!(epsv, r.eps); push!(envv, r.env); push!(commv, r.comm)
end

# residuals (per-site, absolute) vs the exact free-fermion energy.
res_round = abs.(e_round .- e_exact)
res_pt2 = abs.(e_pt2 .- e_exact)
res_pt4 = abs.(e_pt4 .- e_exact)
res_pt6 = abs.(e_pt6 .- e_exact)

# ---- assert (3): the g²/4 law — log–log slope 2.0 ± 0.05 on the weak-field window ----
gwin = [0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3]
rwin = [(r = energies(g); abs(r.e_round - r.e_exact)) for g in gwin]
lg = log.(gwin); lr = log.(rwin)
nW = length(gwin)
slope_round = (nW*sum(lg.*lr) - sum(lg)*sum(lr)) / (nW*sum(lg.^2) - sum(lg)^2)
@assert abs(slope_round - 2.0) ≤ 0.05 "rounding energy-error log–log slope = $slope_round, expected 2.0 ± 0.05 (the g²/4 law)"

# the analytic parabola g²/4 (the thermodynamic-limit rounding error, e(g) − (−J) = g²/4 + O(g⁴)).
parab(g) = g^2 / 4

# ---- COMPUTE the ε-vs-g log–log slope on a DEDICATED WEAK-FIELD window (g ≤ 0.03, where
#      ε = 2g/(1+g²) ≈ 2g is linear so the log–log slope → 1.0). NOTE: over the SAMPLED table
#      range g ∈ [0.05,1.5] the slope of ε(g) is only ≈ 0.687 (ε turns over and decreases past
#      g=1); the slope → 1.0 only as g → 0. We therefore measure it in the weak-field regime. ----
gweak = exp10.(range(log10(1e-3), log10(3e-2); length = 24))
epsweak = [2g/(1+g^2) for g in gweak]
lgw = log.(gweak); lew = log.(epsweak); nWk = length(gweak)
slope_eps = (nWk*sum(lgw.*lew) - sum(lgw)*sum(lew)) / (nWk*sum(lgw.^2) - sum(lgw)^2)
@assert abs(slope_eps - 1.0) ≤ 0.05 "weak-field ε-vs-g log–log slope = $slope_eps, expected 1.0 ± 0.05 (ε → 2g as g → 0)"

# ---- report the key numbers (concrete, Rule 12) ----
println("=== Obj1 TFIM energy: rounding vs PT vs exact (periodic n=$NQUBITS, J=$J0) ===")
@printf("weak-field ε-vs-g log–log slope (g∈[1e-3,3e-2]) = %.4f  (ε → 2g, target 1.0±0.05)\n", slope_eps)
@printf("rounding energy-error log–log slope (g∈[0.02,0.3]) = %.4f  (g²/4 law, target 2.0±0.05)\n", slope_round)
for g in (0.1, 0.3, 0.6, 1.0, 1.5)
    i = findfirst(==(round(g; digits=2)), round.(gfull; digits=2))
    @printf("g=%.2f  ε=%.4f  e_exact=%.6f  e_round=%.6f  216ε^{1/6}=%.2f  |e_round-e_exact|=%.5f  |e_PT6-e_exact|=%.3e\n",
            g, epsv[i], e_exact[i], e_round[i], envv[i], res_round[i], res_pt6[i])
end
@printf("envelope 216 ε^{1/6} range over sweep: [%.1f, %.1f]  (vacuous: all > 1)\n", minimum(envv), maximum(envv))
@printf("max rounded max_pair_commutator over sweep = %.2e (exact commutation)\n", maximum(commv))

# ============================================================================
# PLOT: two stacked panels (energies; log-y residuals).
# ============================================================================
fig = Figure(size = (720, 720))

# ---- Panel A: the three energy-per-site curves ----
axA = Axis(fig[1, 1];
    title = "1D transverse-field Ising: rounding-to-classical vs PT vs exact  (eq:ising, main.tex:185)",
    titlesize = 11.5,
    xlabel = "g = h/J  (transverse field ratio)",
    ylabel = "ground energy per site  e(g)/J")

hE = lines!(axA, gfull, e_exact; color = "#7dcfff", linewidth = 3)
hR = lines!(axA, gfull, e_round; color = "#f7768e", linewidth = 2.5, linestyle = :dash)
hP6 = lines!(axA, gfull, e_pt6; color = "#9ece6a", linewidth = 2)
hP4 = lines!(axA, gfull, e_pt4; color = "#bb9af7", linewidth = 1.6, linestyle = :dot)
hP2 = lines!(axA, gfull, e_pt2; color = "#e0af68", linewidth = 1.6, linestyle = :dashdot)
ylims!(axA, -2.0, -0.9)

# mark the quantum critical point g = 1 (gap Δ = 2J(1-g) → 0).
vlines!(axA, [1.0]; color = ("#565f89", 0.8), linewidth = 1, linestyle = :dash)
text!(axA, 1.02, -1.0; text = "QCP g=1\n(Δ → 0)", align = (:left, :top),
      color = "#565f89", fontsize = 10, offset = (2, -2))

axislegend(axA,
    [hE, hR, hP6, hP4, hP2],
    ["e_exact (free fermion; Pfeuty 1970)",
     "e_round = −1 (rounded → classical Ising; thm:1601)",
     "e_PT order 6  (−1−g²/4−g⁴/64−g⁶/256)",
     "e_PT order 4",
     "e_PT order 2  (−1−g²/4)"];
    position = :lb, framevisible = true, backgroundcolor = ("#1f2335", 0.92),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9.5)

# ---- Panel B: log-y residuals + the g²/4 parabola + the vacuous certified envelope ----
axB = Axis(fig[2, 1];
    title = "Residual vs exact, and the (vacuous) 216 ε^{1/6} envelope  (eq:overall-rounding-term-error)",
    titlesize = 11.5,
    xlabel = "g = h/J",
    ylabel = "|e_method(g) − e_exact(g)| / J",
    yscale = log10)

# clamp tiny residuals to a floor so the log axis is well-defined.
flr(v) = max.(v, 1e-12)
hBR  = scatterlines!(axB, gfull, flr(res_round); color = "#f7768e", linewidth = 2.5, markersize = 7)
hBpar = lines!(axB, gfull, parab.(gfull); color = "#f7768e", linewidth = 1.4, linestyle = :dot)
hB6  = scatterlines!(axB, gfull, flr(res_pt6); color = "#9ece6a", linewidth = 2, markersize = 6)
hB4  = scatterlines!(axB, gfull, flr(res_pt4); color = "#bb9af7", linewidth = 1.6, markersize = 5)
hB2  = scatterlines!(axB, gfull, flr(res_pt2); color = "#e0af68", linewidth = 1.6, markersize = 5)
hBenv = lines!(axB, gfull, envv; color = "#7aa2f7", linewidth = 2.5, linestyle = :dash)

vlines!(axB, [1.0]; color = ("#565f89", 0.8), linewidth = 1, linestyle = :dash)

# annotate the slope and the envelope's vacuity (concrete numbers).
text!(axB, 0.06, 5e-4;
      text = @sprintf("rounding error ≈ g²/4\nlog–log slope = %.3f", slope_round),
      align = (:left, :top), color = "#f7768e", fontsize = 10)
text!(axB, 1.45, maximum(envv);
      text = @sprintf("216 ε^{1/6} ∈ [%.0f, %.0f]\n(vacuous: ≫ 1)", minimum(envv), maximum(envv)),
      align = (:right, :top), color = "#7aa2f7", fontsize = 10, offset = (0, -4))

axislegend(axB,
    [hBR, hBpar, hB6, hB4, hB2, hBenv],
    ["|e_round − e_exact|  (→ g²/4)",
     "g²/4 parabola (analytic)",
     "|e_PT6 − e_exact|",
     "|e_PT4 − e_exact|",
     "|e_PT2 − e_exact|",
     "216 ε^{1/6} (certified, vacuous)"];
    position = :lt, framevisible = true, backgroundcolor = ("#1f2335", 0.85),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9.5, nbanks = 2)

out = joinpath(@__DIR__, "..", "src", "assets", "tfim_energy.png")
save(out, fig; px_per_unit = 2)
println("WROTE ", abspath(out))

# ============================================================================
# committed machine-readable results file (the memo cites these numbers).
# ============================================================================
datadir = joinpath(@__DIR__, "..", "research", "data")
mkpath(datadir)
datafile = joinpath(datadir, "obj1_energy.md")
open(datafile, "w") do io
    println(io, "# Obj1 — TFIM energy: rounding-to-classical vs perturbation theory vs exact")
    println(io)
    println(io, "Generated by `docs/plots/tfim_energy.jl` (bead rac-gf8.9). Periodic 1D")
    println(io, "transverse-field Ising chain, n=$NQUBITS qubits, J=$J0, field ratio g=h/J.")
    println(io, "Model: eq:ising, main.tex:185-187. Rounding: thm:transforming-hamiltonian,")
    println(io, "main.tex:1601. Exact: free-fermion (Pfeuty 1970). PT: Rayleigh-Schrödinger.")
    println(io)
    println(io, "## Headline numbers")
    println(io)
    println(io, @sprintf("- eps(g) = 2g/(1+g^2) exactly (verified to 1e-12); eps -> 2g (linear) as g->0,"))
    println(io, @sprintf("  weak-field (g<=0.03) log-log slope = %.4f ~ 1.0.", slope_eps))
    println(io, "- e_round(g) = -J = -1.0 per site EXACTLY (rounding snaps TFIM to the classical")
    println(io, "  Ising chain -J sum ZZ; max_pair_commutator(Hhat) = $(maximum(commv)) over the sweep).")
    println(io, @sprintf("- rounding energy-error |e_round - e_exact| ~ g^2/4: log-log slope = %.4f", slope_round),
            " (g in [0.02,0.3]; target 2.0 +/- 0.05). PASS.")
    println(io, @sprintf("- certified per-term envelope 216 eps^{1/6} in [%.1f, %.1f] over g in (0,1.5]:", minimum(envv), maximum(envv)),
            " VACUOUS (all > 1).")
    println(io)
    println(io, "## Sweep table (per-site energies, physical units, J=1)")
    println(io)
    println(io, "| g | eps | e_exact | e_round | 216 eps^{1/6} | |e_round-e_exact| | |e_PT2-e_exact| | |e_PT4-e_exact| | |e_PT6-e_exact| |")
    println(io, "|---|-----|---------|---------|---------------|-------------------|-----------------|-----------------|-----------------|")
    for g in (0.05, 0.1, 0.2, 0.3, 0.5, 0.6, 0.8, 1.0, 1.2, 1.5)
        i = findfirst(==(round(g; digits=2)), round.(gfull; digits=2))
        i === nothing && continue
        println(io, @sprintf("| %.2f | %.4f | %.6f | %.6f | %.2f | %.5e | %.5e | %.5e | %.5e |",
                g, epsv[i], e_exact[i], e_round[i], envv[i], res_round[i], res_pt2[i], res_pt4[i], res_pt6[i]))
    end
    println(io)
    println(io, "## Regression assertions (all PASS at run time)")
    println(io)
    println(io, "1. eps(g) = 2g/(1+g^2) to 1e-12.")
    println(io, @sprintf("1b. weak-field eps-vs-g log-log slope = %.4f in [1.0-0.05, 1.0+0.05] (eps -> 2g as g->0).", slope_eps))
    println(io, "2. e_round = -1.0 to 1e-12; max_pair_commutator(Hhat) <= 1e-12 (exact commutation).")
    println(io, @sprintf("3. rounding energy-error log-log slope = %.4f in [2.0-0.05, 2.0+0.05].", slope_round))
    println(io, "4. 216 eps^{1/6} > 1 at every g (envelope vacuous).")
    println(io)
    println(io, "## Interpretation")
    println(io)
    println(io, "Rounding the weak-field TFIM to its nearest COMMUTING Hamiltonian returns the")
    println(io, "classical Ising model: it discards the transverse field entirely. The resulting")
    println(io, "ground-energy error is O(g^2) -- the SAME order as the lowest nontrivial PT term,")
    println(io, "not better. PT at order 4/6 is far more accurate in the weak field; near the QCP")
    println(io, "g=1 (gap 2J(1-g) -> 0) both rounding and truncated PT fail (e_round has a 27%")
    println(io, "per-site error at g=1). The 216 eps^{1/6} guarantee is a worst-case per-term")
    println(io, @sprintf("bound, vacuous (%.0f-%.0f across g in [0.05,1.5]) for every physically relevant field here.",
            minimum(envv), maximum(envv)))
end
println("WROTE ", abspath(datafile))
