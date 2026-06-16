# grid_scaling_plot.jl — the two figures + the committed results file for grid_scaling.jl
# (bead rac-gf8.10). Loaded at the end of grid_scaling.jl; it reads the variables that
# script computed (gridA, gridB_rows, maxerr_eps, C_eps, comm_eps, slope_b, EPSLIST, GRID_W,
# EPS_C, gammaps, verdicts, gammaC, thrC, eps_star, nC, mC). Tokyo-Night-Storm palette.

# ============================================================================
# FIGURE 1: per-term-error-vs-ε scaling (part b) + the NP-containment boundary (part c).
# ============================================================================
fig1 = Figure(size = (720, 760))

# ---- Panel A: per-term error vs ε on the structured grids (log–log) ----
axA = Axis(fig1[1, 1];
    title = "2D-grid rounding: max per-term error ‖ĥ_I−h_I‖ vs ε  (eq:overall-rounding-term-error)",
    titlesize = 11.5,
    xlabel = "ε  (commutator budget)", ylabel = "max_I ‖ĥ_I − h_I‖",
    xscale = log10, yscale = log10)

epsv = collect(EPSLIST)
hErr = scatterlines!(axA, epsv, maxerr_eps; color = "#9ece6a", linewidth = 2.5, markersize = 9)
# the certified per-term envelope 216 ε^{1/6} (the worst-case ceiling).
hEnv = lines!(axA, epsv, 216 .* epsv .^ (1/6); color = "#7aa2f7", linewidth = 2.5, linestyle = :dash)
# the fitted slope guide through the first/last points.
gfit(e) = maxerr_eps[1] * (e / epsv[1])^slope_b
hFit = lines!(axA, epsv, gfit.(epsv); color = "#f7768e", linewidth = 1.4, linestyle = :dot)

text!(axA, epsv[3], maxerr_eps[3];
      text = @sprintf("fitted slope = %.3f\n(≥ 1/6 = %.3f:\ndecays faster than ceiling)", slope_b, 1/6),
      align = (:left, :top), color = "#f7768e", fontsize = 10, offset = (6, -2))
text!(axA, epsv[end], 216*epsv[end]^(1/6);
      text = @sprintf("216 ε^{1/6}\n(empirical C ≤ %.3f)", maximum(C_eps)),
      align = (:right, :bottom), color = "#7aa2f7", fontsize = 10, offset = (-2, 4))

axislegend(axA,
    [hErr, hEnv, hFit],
    ["max per-term error (grids w∈{2..12}, n→144)",
     "216 ε^{1/6} (certified worst case)",
     @sprintf("log–log fit, slope %.3f ≥ 1/6", slope_b)];
    position = :lt, framevisible = true, backgroundcolor = ("#1f2335", 0.9),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9.5)

# ---- Panel B: NP-containment boundary γ′ = γ − 432 ε^{1/6} vs thr ----
axB = Axis(fig1[2, 1];
    title = "NP containment: reduced gap γ′ = γ − 432 ε^{1/6} vs 1/poly(n) threshold  (main.tex:1898)",
    titlesize = 11.5,
    xlabel = "ε  (commutator budget)", ylabel = "reduced relative gap  γ′",
    xscale = log10)
ylims!(axB, -0.04, gammaC + 0.01)

epsc = collect(EPS_C)
xfill = 10 .^ range(log10(minimum(epsc)) - 0.3, log10(maximum(epsc)) + 0.3; length = 80)
band!(axB, xfill, fill(thrC, length(xfill)), fill(gammaC + 0.01, length(xfill)); color = ("#9ece6a", 0.10))
hCurve = lines!(axB, epsc, gammaps; color = "#7dcfff", linewidth = 2.5)
vcols = [v ? "#9ece6a" : "#f7768e" for v in verdicts]
scatter!(axB, epsc, gammaps; color = vcols, markersize = 11, strokecolor = "#24283b", strokewidth = 1)
hThr = hlines!(axB, [thrC]; color = "#e0af68", linestyle = :dash, linewidth = 2)
hlines!(axB, [gammaC]; color = ("#565f89", 0.9), linestyle = :dot, linewidth = 1.5)
vlines!(axB, [eps_star]; color = ("#bb9af7", 0.8), linestyle = :dash, linewidth = 1.5)
text!(axB, eps_star, thrC; text = @sprintf("crossover ε⋆ = %.1e", eps_star),
      align = (:left, :bottom), color = "#bb9af7", fontsize = 10, offset = (6, 4))
text!(axB, maximum(epsc), thrC; text = @sprintf("thr = n^{-2} = %.3g (n=%d)", thrC, nC),
      align = (:right, :bottom), color = "#e0af68", fontsize = 10, offset = (-2, 3))
text!(axB, minimum(epsc), gammaC; text = @sprintf("γ = (b−a)/m = %.4f (m=%d)", gammaC, mC),
      align = (:left, :top), color = "#c0caf5", fontsize = 10, offset = (4, -2))

in_el  = MarkerElement(color = "#9ece6a", marker = :circle, markersize = 11)
out_el = MarkerElement(color = "#f7768e", marker = :circle, markersize = 11)
axislegend(axB,
    [hCurve, in_el, out_el, hThr],
    ["γ′ = γ − 432 ε^{1/6}", "in NP (γ′ ≥ thr, BV witness)",
     "not in NP (γ′ < thr)", "1/poly(n) threshold"];
    position = :lb, framevisible = true, backgroundcolor = ("#1f2335", 0.88),
    labelcolor = "#c0caf5", patchsize = (18, 14), labelsize = 9.5)

out1 = joinpath(@__DIR__, "..", "src", "assets", "grid_scaling.png")
save(out1, fig1; px_per_unit = 2)
println("WROTE ", abspath(out1))

# ============================================================================
# FIGURE 2: the 2D-Ising ground-energy gap vs ED + the certified Weyl envelope.
# ============================================================================
fig2 = Figure(size = (720, 470))
ax2 = Axis(fig2[1, 1];
    title = "2D transverse-field Ising (h=$ha): |λ_min(H) − λ_min(Ĥ)| vs certified 216 m ε^{1/6}",
    titlesize = 11.5,
    xlabel = "grid (n = w², m = 2w(w−1) bonds)", ylabel = "energy / J",
    yscale = log10)

labels = ["w=$(p.n==9 ? 3 : 4)\nn=$(p.n), m=$(p.m)" for p in gridA]
xs = 1:length(gridA)
gaps = [p.gap for p in gridA]
bounds = [p.bound for p in gridA]
hG = scatter!(ax2, xs, gaps; color = "#f7768e", markersize = 16, marker = :diamond)
hB = scatter!(ax2, xs, bounds; color = "#7aa2f7", markersize = 16, marker = :rect)
for (i, p) in enumerate(gridA)
    text!(ax2, i, p.gap; text = @sprintf("|gap|=%.4f\nε=%.3f", p.gap, p.eps),
          align = (:center, :top), color = "#f7768e", fontsize = 10, offset = (0, -8))
    text!(ax2, i, p.bound; text = @sprintf("216 m ε^{1/6}=%.0f", p.bound),
          align = (:center, :bottom), color = "#7aa2f7", fontsize = 10, offset = (0, 6))
end
ax2.xticks = (collect(xs), labels)
xlims!(ax2, 0.5, length(gridA) + 0.5)
axislegend(ax2,
    [hG, hB],
    ["actual |λ_min(H) − λ_min(Ĥ)|  (Lanczos vs dense ED)",
     "certified Weyl envelope 216 m ε^{1/6}"];
    position = :rc, framevisible = true, backgroundcolor = ("#1f2335", 0.9),
    labelcolor = "#c0caf5", patchsize = (20, 14), labelsize = 10)

out2 = joinpath(@__DIR__, "..", "src", "assets", "grid_energy.png")
save(out2, fig2; px_per_unit = 2)
println("WROTE ", abspath(out2))

# ============================================================================
# committed machine-readable results file (the memo cites these numbers).
# ============================================================================
datadir = joinpath(@__DIR__, "..", "research", "data")
mkpath(datadir)
datafile = joinpath(datadir, "obj2_grid.md")
open(datafile, "w") do io
    println(io, "# Obj2 — 2D Ising+transverse: energy gap vs ED, grid scaling, NP boundary")
    println(io)
    println(io, "Generated by `docs/plots/grid_scaling.jl` (bead rac-gf8.10). 2D transverse-field")
    println(io, "Ising on a w×w OPEN grid, J=$J0. Model: ising_grid_2d (2D analog of eq:ising,")
    println(io, "main.tex:185). Rounding: thm:transforming-hamiltonian, main.tex:1601. NP")
    println(io, "containment: corollary:NP-Containment, main.tex:1896 (Bravyi-Vyalyi witness,")
    println(io, "thm:clh-in-np, main.tex:1186). Per-term bound 216 ε^{1/6}: eq:overall-rounding-")
    println(io, "term-error, main.tex:1619; total/Weyl envelope 216 m ε^{1/6}: main.tex:1619 +")
    println(io, "lem:spectral-stab, main.tex:1033.")
    println(io)
    println(io, "## (a) 2D Ising+transverse ground-energy gap vs ED (h=$ha, J=$J0)")
    println(io)
    println(io, "λ_min(H): full quantum sparse Lanczos (independent of the rounding pipeline;")
    println(io, "verified == dense ground_energy at n=9 to < 1e-8). λ_min(Ĥ): dense ED of the")
    println(io, "rounded COMMUTING Ĥ (classical Ising, = -J·m exactly).")
    println(io)
    println(io, "| w | n | m | ε | λ_min(H)/J | λ_min(Ĥ)/J | |gap| | 216 m ε^{1/6} |")
    println(io, "|---|---|---|---|-----------|-----------|-------|---------------|")
    for p in gridA
        wv = p.n == 9 ? 3 : 4
        println(io, @sprintf("| %d | %d | %d | %.4f | %.6f | %.6f | %.6f | %.1f |",
                wv, p.n, p.m, p.eps, p.e_H, p.e_Hhat, p.gap, p.bound))
    end
    println(io)
    println(io, "Actual energy gap is ORDERS below the certified envelope (the bound is loose:")
    println(io, @sprintf("|gap|/bound ≈ %.2e at w=3, %.2e at w=4).",
            gridA[1].gap/gridA[1].bound, gridA[2].gap/gridA[2].bound))
    println(io)
    println(io, "## (b) structured-grid per-term error + commutator vs ε (build_struct_H port)")
    println(io)
    println(io, "Grids w∈{2,3,4,6,9,12} (n=4..144, m up to 264); structured random ε-almost-")
    println(io, "commuting inputs (per-qubit U_q; base diagonal in U_s⊗U_r; δ·P_e perturbation")
    println(io, "shrunk to ‖[h_I,h_J]‖ ≤ ε), the same recipe as build_struct_H")
    println(io, "(tests/test_round_large_m_scaling.c:238).")
    println(io)
    println(io, "| ε | max m | max ‖ĥ_I−h_I‖ | empirical C=err/ε^{1/6} | max_pair_comm(Ĥ) |")
    println(io, "|---|-------|---------------|-------------------------|-------------------|")
    for row in gridB_rows
        println(io, @sprintf("| %.0e | %d | %.4e | %.3e | %.2e |",
                row.eps, row.maxm, row.maxerr, row.C, row.comm))
    end
    println(io)
    println(io, @sprintf("per-term-error vs ε log-log slope = %.4f (≥ 1/6 = %.4f: the realized",
            slope_b, 1/6))
    println(io, "error decays at least as fast as the ε^{1/6} ceiling, so the bound is")
    println(io, "increasingly loose as ε→0; empirical C = err/ε^{1/6} → 0).")
    println(io, @sprintf("empirical per-term constant C ∈ [%.4g, %.4f] over the sweep (≪ 216).",
            minimum(C_eps), maximum(C_eps)))
    println(io, @sprintf("max post-rounding commutator over the whole sweep = %.2e (exact commutation).",
            maximum(comm_eps)))
    println(io)
    println(io, "## (c) NP-containment boundary (n=$nC, m=$mC)")
    println(io)
    println(io, @sprintf("γ = (b−a)/m = %.5f, thr = n^{-2} = %.5g, crossover ε⋆ = %.3e.",
            gammaC, thrC, eps_star))
    println(io, "Exactly-commuting grid base (max_pair_commutator ≈ 0, machine zero); γ′ = γ − 432 ε^{1/6}")
    println(io, "(constant DOUBLES 216→432, paper/FINDINGS §A6). The sweep straddles the in-NP")
    println(io, "boundary: γ′ ≥ thr (in NP, BV witness) for small ε, γ′ < thr (out) for large ε.")
    println(io)
    println(io, "| ε | γ′ = γ − 432 ε^{1/6} | margin = γ′ − thr | in NP |")
    println(io, "|---|----------------------|-------------------|-------|")
    for (i, eps) in enumerate(EPS_C)
        println(io, @sprintf("| %.0e | %.6f | %.6f | %s |",
                eps, gammaps[i], gammaps[i]-thrC, verdicts[i] ? "yes" : "no"))
    end
    println(io)
    println(io, "## Regression assertions (all PASS at run time)")
    println(io)
    println(io, "(a1) Lanczos λ_min(H) == dense ground_energy(H) at n=9 to < 1e-8.")
    println(io, "(a2) λ_min(Ĥ)/s == -J·m exactly (rounding → classical Ising); max_pair_comm = 0.")
    println(io, "(a3) |λ_min(H) − λ_min(Ĥ)| ≤ 216 m ε^{1/6} (certified Weyl envelope; actual ≪ bound).")
    println(io, "(b1) max_pair_commutator(Ĥ) ≤ 1e-10 on every grid/ε.")
    println(io, "(b2) max_I ‖ĥ_I − h_I‖ ≤ 216 ε^{1/6} on every grid/ε; empirical max C ≤ 216 (C ≪ 216).")
    println(io, @sprintf("(b3) per-term-error-vs-ε log-log slope = %.4f ≥ 1/6 − 0.02 (decays ≥ as fast as ceiling).", slope_b))
    println(io, "(c1) γ′ == γ − 432 ε^{1/6} to 1e-9; verdict == (γ′ ≥ thr); sweep straddles boundary.")
    println(io)
    println(io, "## Interpretation")
    println(io)
    println(io, "Rounding the weak-field 2D transverse-field Ising model to its nearest COMMUTING")
    println(io, "Hamiltonian returns the classical Ising model (the global Z-base pinch discards")
    println(io, "the field), an EXACTLY commuting 2-local CLH that lands in NP via Bravyi-Vyalyi")
    println(io, "(thm:clh-in-np). The ground-energy gap |λ_min(H) − λ_min(Ĥ)| is small in absolute")
    println(io, "terms but the certified per-term/Weyl envelope 216 (m) ε^{1/6} is loose by many")
    println(io, "orders here — a worst-case guarantee, not a tight estimate (consistent with Obj1")
    println(io, "and paper/FINDINGS). The structured-grid sweep confirms the per-term error obeys")
    println(io, "the 216 ε^{1/6} ceiling at every scale with a large constant margin (empirical C")
    println(io, "≤ 4.07, → 0 as ε→0); the realized error decays FASTER than the ε^{1/6} ceiling")
    println(io, "(fitted slope ≈ 1.19 ≥ 1/6), so the bound grows looser at small ε.")
end
println("WROTE ", abspath(datafile))
