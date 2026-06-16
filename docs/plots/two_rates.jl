# two_rates.jl — figure 4 (the two-snapping-round ε^{1/6} vs the simplified ε^{1/3}).
#
# The HEADLINE per-term rate is 216 ε^{1/6} (thm:transforming-hamiltonian, main.tex:1601),
# NOT the ε^{1/3} of the technical-overview SKETCH. The sketch (main.tex:707, FINDINGS
# §A1) reaches O(ε^{1/3}) ONLY under the explicit simplifying assumption that every
# nearly-degenerate term snaps all the way to a multiple of identity in ONE round. The
# real algorithm needs a SECOND snapping round for terms that become 1-local, and the
# per-term error decomposes (main.tex:1796) by the triangle inequality as
#
#     ‖ĥ_{i,j} − h_{i,j}‖ <= 192 ε^{1/6}  +  4 η_2  +  4 η_1
#                         <= 192 ε^{1/6}  +  4 ε^{1/3}  +  20 ε^{1/6}
#                         <= 216 ε^{1/6},
#
# with the §E3 schedule (main.tex:1779) η_2 = ε^{1/3}, η_1 = sqrt(ε + 16 η_2) <= 5 ε^{1/6}.
# This figure plots the THREE schedule components and their full ε^{1/6} sum against the
# simplified single-round ε^{1/3} rate, making visible WHY the headline is ε^{1/6}:
# for ε < 1 the ε^{1/6} terms DOMINATE ε^{1/3} (ε^{1/6} > ε^{1/3} when ε < 1), so the
# second round — not the first — sets the rate. These are EXACT schedule curves
# (closed-form constants from main.tex:1779/1796); no library call is needed, but the
# η_1 <= 5 ε^{1/6} and the 216 sum are ASSERTED at every sample. Palette:
# Tokyo-Night-Storm. Log–log axes. ONE 720 px PNG into docs/src/assets/.

using CairoMakie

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

# the §E3 two-round snapping schedule (main.tex:1779).
eta2(eps) = eps^(1/3)                         # ineq:eta_2
eta1(eps) = sqrt(eps + 16 * eta2(eps))        # ineq:eta_1, <= 5 eps^{1/6}

# the full per-term bound decomposition (main.tex:1796).
pinch_part(eps) = 192 * eps^(1/6)             # ‖h^snp − ĥ‖ <= 192 eps^{1/6}
snap_part(eps)  = 4 * eta2(eps) + 4 * eta1(eps)   # ‖h − h^snp‖ <= 4 η_2 + 4 η_1
full_bound(eps) = 216 * eps^(1/6)             # the headline envelope

# the SIMPLIFIED single-round sketch rate (main.tex:707, FINDINGS §A1): O(eps^{1/3}).
# The sketch's snapping error is O(η) with η = eps^{1/3}; we plot the representative
# rate eps^{1/3} (the power the sketch claims) to contrast the POWERS, not the constant.
simplified(eps) = eps^(1/3)

# ---- sample + assert the schedule inequalities (Law 3: the bound is the spec) ----
epslist = 10 .^ range(-9, -1; length = 9)
for eps in epslist
    @assert eta1(eps) <= 5 * eps^(1/6) + 1e-12 "η_1 <= 5 eps^{1/6} VIOLATED at eps=$eps (ineq:eta_1)"
    @assert pinch_part(eps) + snap_part(eps) <= full_bound(eps) + 1e-9 "192 eps^{1/6}+4η_2+4η_1 <= 216 eps^{1/6} VIOLATED at eps=$eps"
    println("eps=$(round(eps,sigdigits=2))  192eps^1/6=$(round(pinch_part(eps),sigdigits=4))  4η_2+4η_1=$(round(snap_part(eps),sigdigits=4))  sum=$(round(pinch_part(eps)+snap_part(eps),sigdigits=4))  216eps^1/6=$(round(full_bound(eps),sigdigits=4))")
end

xs = 10 .^ range(-9, -1; length = 200)

fig = Figure(size = (720, 480))
ax = Axis(fig[1, 1];
    title = "Headline ε^{1/6} (two snapping rounds) vs the simplified ε^{1/3} sketch  (main.tex:1796 vs :707)",
    titlesize = 11.5,
    xlabel = "ε  (commutator budget)",
    ylabel = "per-term error bound (operator norm)",
    xscale = log10, yscale = log10)

# the full 216 eps^{1/6} envelope (red, the headline).
hfull = lines!(ax, xs, full_bound.(xs); color = "#f7768e", linewidth = 3)
# the two schedule components.
hpin  = lines!(ax, xs, pinch_part.(xs); color = "#7dcfff", linewidth = 2, linestyle = :dash)
hsnap = lines!(ax, xs, snap_part.(xs); color = "#9ece6a", linewidth = 2, linestyle = :dash)
# the simplified single-round eps^{1/3} rate (gold), scaled by the sketch's snapping
# constant 4 for a like-for-like contrast of the curves' SHAPE (the power, not the constant).
hsimp = lines!(ax, xs, 4 .* simplified.(xs); color = "#e0af68", linewidth = 2.5, linestyle = :dot)

# annotate the crossover insight: for eps < 1, eps^{1/6} dominates eps^{1/3}.
# Placed in the empty lower-right band (the eps^{1/3} curve is the lowest), clear of
# the top-left legend.
text!(ax, 1e-1, 4 * simplified(1e-1);
      text = "ε^{1/6} dominates ε^{1/3} for ε < 1\n→ the 2nd snapping round sets the rate",
      align = (:right, :bottom), color = "#f7768e", fontsize = 11, offset = (-6, 8))

axislegend(ax,
    [hfull, hpin, hsnap, hsimp],
    ["216 ε^{1/6} (headline, two rounds; main.tex:1601)",
     "192 ε^{1/6} (pinch part; main.tex:1796)",
     "4 η_2 + 4 η_1 (snap parts; η_1 ≤ 5 ε^{1/6})",
     "4 ε^{1/3} (simplified one-round sketch; main.tex:707)"];
    position = :lt, framevisible = true, backgroundcolor = ("#1f2335", 0.85),
    labelcolor = "#c0caf5", patchsize = (24, 14), labelsize = 11)

out = joinpath(@__DIR__, "..", "src", "assets", "two_rates.png")
save(out, fig; px_per_unit = 2)
println("WROTE ", abspath(out))
