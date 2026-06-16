# transfer_matrix_scaling.jl — EXP/Obj3(c): the O(n) classical transfer-matrix free energy of
# the rounded (commuting) chain scales to n=20..40 while the dense 2^n exact diagonalization
# of the full quantum chain is stuck at n<=12. We plot (i) the free-energy density f_round
# (transfer, O(n)) vs f_exact (dense ED, exponential) and their difference, and (ii) the
# runtime of the two methods vs n. (epic rac-gf8, bead rac-gf8.11, panel c.)
#
# THE MODEL is the near-commuting 1D OPEN chain H = -J sum ZZ + delta sum XX
# (near_commuting_chain(n, delta), models.jl): a classical Ising base + a small non-commuting
# XX perturbation, whole-H rescaled so ||h_I|| <= 1 (main.tex:1605); realized eps = O(delta).
# OPEN chain (edges exactly (i, i+1)) so the rounded surrogate is a 1D chain the transfer
# matrix can sweep. Rounding DISCARDS the XX perturbation, snapping H to the classical Ising
# chain Hhat = -sJ sum ZZ (thm:transforming-hamiltonian, main.tex:1601; mechanical output,
# FINDINGS A3; max_pair_commutator(Hhat) = 0 exactly).
#
# THE TWO PARTITION-FUNCTION ROUTES (Rule 5/6 — independent baselines):
#   f_exact(n)  the free-energy density of the FULL quantum H by dense exact diagonalization
#               (free_energy_density, ed.jl; LinearAlgebra eigvals on the 2^n lift) -- the
#               ground truth, but O(8^n)-ish, practical only to about n=12 (2^12=4096).
#   f_round(n)  the free-energy density of the COMMUTING rounded Hhat by the O(n) chain
#               TRANSFER MATRIX (partition_function_transfer, rac_partition.h:152): because
#               Hhat commutes, e^{-beta Hhat} = prod_e e^{-beta h_e} (lem:com-ham-fast,
#               main.tex:1959/1967), so Z is a 1D matrix-product contraction with the shared
#               qubit as a bond index -- an O(n) sweep that NEVER builds the 2^n matrix.
#               Correctness oracle: == dense ED of Hhat to ~1e-12 (the SAME rounded model, two
#               code paths), AND == the C classical joint-eigenbasis core
#               (free_energy_commuting, rac_partition.h:120) at n<=4.
#
# THE POINT (the memo's headline for Obj3c). Rounding-to-commuting converts an
# exponential-cost quantum free-energy computation into a LINEAR-cost classical one. The
# transfer matrix reaches n=40 in microseconds where the dense ED of the full quantum chain
# takes ~21 s at n=12 and is hopeless beyond ~14 (it is the lem:com-ham-fast O(m) classical
# tractability the rounding buys). The price is the small rounding free-energy error
# |f_round - f_exact| ~ delta-scale (the discarded XX), bounded and slowly converging in n.
#
# REGRESSION ASSERTS (the bound is the spec, Rule 3; asserted at run time, fail-loud):
#   (1) max_pair_commutator(Hhat) <= 1e-12 at every n (rounding -> exactly commuting chain).
#   (2) f_round (transfer) == dense ED of Hhat to 1e-9 at every n (independent paths, same model),
#       AND == free_energy_commuting (C classical core) at n=4.
#   (3) dense-ED runtime grows EXPONENTIALLY: log10(t_dense) vs n has slope >= 0.4 /qubit
#       (an exponential per-qubit cost factor), while the transfer runtime is sub-exponential
#       (slope < 0.1 /qubit; effectively O(n)).
#   (4) the transfer matrix reaches n=N_MAX (>= 20) where the dense ED is infeasible, with a
#       runtime speedup >= 1e4x at the largest commonly-timed n.
# Palette: Tokyo-Night-Storm (mirror of the sibling docs/plots). ONE 720 px PNG into
# docs/src/assets/, plus a committed results file docs/research/data/obj3_transfer.md.

using CairoMakie
using RoundingAlmostCommuting
using LinearAlgebra
using Printf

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

const J0 = 1.0
const DELTA = 0.1                 # near-commuting XX strength (eps = O(delta))
const BETA = 2.0                  # physical inverse temperature
const N_DENSE = [6, 8, 10, 12]    # dense ED of the full quantum H (2^n; n=12 already ~21 s)
const N_TRANS = [6, 8, 10, 12, 16, 20, 24, 28, 32, 40]   # O(n) transfer matrix
const N_MAX = maximum(N_TRANS)

# build the full quantum H and its rounded commuting surrogate Hhat on an OPEN chain ------
function build(n::Integer)
    H, s = near_commuting_chain(n, DELTA; J=J0, periodic=false, rescale=true)
    eps = near_commuting_chain_epsilon(n, DELTA; periodic=false, rescale=true)
    R = round_hamiltonian(H, eps)
    return (H=H, Hhat=rounded(R), s=s, eps=eps, comm=max_pair_commutator(R))
end

# physical per-site free energies (rescaled H -> divide by s; beta is physical, applied to
# the rescaled model at rescaled beta = BETA/s as in panels a/b).
f_round_transfer(m, n) = -log(partition_function_transfer(m.Hhat, BETA / m.s)) / (BETA/m.s * n) / m.s
f_round_denseED(m)     = free_energy_density(m.Hhat, BETA / m.s) / m.s
f_exact_denseED(m)     = free_energy_density(m.H,    BETA / m.s) / m.s

# ---- warm up both code paths (compile) so the timings are real ----
for _ in 1:2
    m0 = build(4)
    f_exact_denseED(m0); partition_function_transfer(m0.Hhat, BETA / m0.s)
end
# assert (2) at n=4: transfer == C classical core == dense ED of Hhat.
let m4 = build(4)
    fTr  = f_round_transfer(m4, 4)
    fED  = f_round_denseED(m4)
    fCom = free_energy_commuting(m4.Hhat, BETA / m4.s) / 4 / m4.s
    @assert abs(fTr - fED)  ≤ 1e-9 "transfer != dense ED of Hhat at n=4: $fTr vs $fED"
    @assert abs(fED - fCom) ≤ 1e-9 "dense ED != C classical core at n=4: $fED vs $fCom"
    global _xc_com = abs(fED - fCom)
end

# ============================================================================
# collect: f_exact (dense, n<=12), f_round (transfer, all n), runtimes
# ============================================================================
fX = Dict{Int,Float64}(); fR = Dict{Int,Float64}()
t_dense = Dict{Int,Float64}(); t_trans = Dict{Int,Float64}()
comm_max = 0.0; xchk_max = 0.0

for n in N_TRANS
    m = build(n)
    global comm_max = max(comm_max, m.comm)
    @assert m.comm ≤ 1e-12 "Hhat not commuting at n=$n: $(m.comm)"     # assert (1)
    # transfer: best-of-5 (microsecond-scale; clock noise dominates a single run)
    best = Inf; fr = 0.0
    for _ in 1:5
        t = @elapsed (fr = f_round_transfer(m, n))
        best = min(best, t)
    end
    t_trans[n] = best; fR[n] = fr
    # correctness oracle: transfer == dense ED of the SAME rounded Hhat (n<=12 only).
    if n ≤ 12
        fed_hhat = f_round_denseED(m)
        global xchk_max = max(xchk_max, abs(fr - fed_hhat))
        @assert abs(fr - fed_hhat) ≤ 1e-9 "transfer != dense ED of Hhat at n=$n: $fr vs $fed_hhat"
    end
    # f_exact (full quantum H) + dense runtime, only where feasible.
    if n in N_DENSE
        t = @elapsed (fe = f_exact_denseED(m))
        t_dense[n] = t; fX[n] = fe
    end
end

# ---- assert (3): the runtime scaling (dense exponential, transfer O(n)) ----
nd = Float64.(N_DENSE); ltd = [log10(t_dense[n]) for n in N_DENSE]
Nd = length(nd)
slope_dense = (Nd*sum(nd.*ltd) - sum(nd)*sum(ltd)) / (Nd*sum(nd.^2) - sum(nd)^2)
nt = Float64.(N_TRANS); ltt = [log10(t_trans[n]) for n in N_TRANS]
Nt = length(nt)
slope_trans = (Nt*sum(nt.*ltt) - sum(nt)*sum(ltt)) / (Nt*sum(nt.^2) - sum(nt)^2)
@assert slope_dense ≥ 0.4 "dense-ED log10(t)-vs-n slope = $slope_dense < 0.4 (expected exponential growth)"
@assert slope_trans < 0.1 "transfer log10(t)-vs-n slope = $slope_trans not sub-exponential (< 0.1)"

# ---- assert (4): transfer reaches N_MAX with a large speedup at the largest common n ----
n_common = maximum(N_DENSE)                              # = 12
speedup = t_dense[n_common] / t_trans[n_common]
@assert N_MAX ≥ 20 "transfer did not reach n >= 20"
@assert speedup ≥ 1e4 "speedup at n=$n_common = $speedup < 1e4"

# ---- the rounding free-energy error where both are available ----
err = Dict(n => abs(fR[n] - fX[n]) for n in N_DENSE)

# ---- report (Rule 12) ----
println("=== Obj3c transfer-matrix scaling (near-comm delta=$DELTA, beta=$BETA, J=$J0) ===")
@printf("max_pair_commutator(Hhat) over all n = %.1e ; transfer==dense-ED(Hhat) max diff = %.2e ; ==C-core (n=4) = %.2e\n",
        comm_max, xchk_max, _xc_com)
@printf("dense-ED runtime log10(t)-vs-n slope = %.4f /qubit (exponential); transfer slope = %.4f /qubit (O(n))\n",
        slope_dense, slope_trans)
for n in N_DENSE
    @printf("n=%2d  t_dense=%.5fs  t_transfer=%.6fs  f_exact=%.6f  f_round=%.6f  |df|=%.3e\n",
            n, t_dense[n], t_trans[n], fX[n], fR[n], err[n])
end
@printf("speedup at n=%d = %.0fx ; transfer reaches n=%d at t=%.6fs (f_round=%.6f)\n",
        n_common, speedup, N_MAX, t_trans[N_MAX], fR[N_MAX])

# ============================================================================
# PLOT: two stacked panels (free energy + error; runtime vs n).
# ============================================================================
fig = Figure(size = (720, 760))

axA = Axis(fig[1, 1];
    title = "Near-commuting chain delta=$DELTA, beta=$BETA: f_round (O(n) transfer) vs f_exact (dense ED)",
    titlesize = 11, xlabel = "chain length  n", ylabel = "free energy per site  f / J")
hR = scatterlines!(axA, N_TRANS, [fR[n] for n in N_TRANS]; color = "#f7768e", linewidth = 2.5, markersize = 8)
hX = scatter!(axA, N_DENSE, [fX[n] for n in N_DENSE]; color = "#7dcfff", markersize = 13, marker = :diamond)
vlines!(axA, [12.5]; color = ("#565f89", 0.8), linewidth = 1, linestyle = :dash)
text!(axA, 12.5, fR[N_TRANS[1]]; text = "dense ED ceiling\nn ~ 12-14", align = (:center, :bottom),
      color = "#565f89", fontsize = 10, offset = (0, 2))
axislegend(axA, [hX, hR],
    ["f_exact (dense ED of full quantum H; n<=12)",
     "f_round (O(n) transfer matrix; lem:com-ham-fast, main.tex:1959)"];
    position = :rb, framevisible = true, backgroundcolor = ("#1f2335", 0.9),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9.5)

axB = Axis(fig[2, 1];
    title = "Runtime: dense 2^n ED (exponential) vs O(n) transfer matrix  (transfer reaches n=$N_MAX)",
    titlesize = 11, xlabel = "chain length  n", ylabel = "wall-clock time (s)", yscale = log10)
hTD = scatterlines!(axB, N_DENSE, [t_dense[n] for n in N_DENSE]; color = "#7dcfff", linewidth = 2.5, markersize = 9, marker = :diamond)
hTT = scatterlines!(axB, N_TRANS, [t_trans[n] for n in N_TRANS]; color = "#f7768e", linewidth = 2.5, markersize = 8)
text!(axB, 9.0, t_dense[12]; text = @sprintf("dense slope = %.2f /qubit\n(exponential)", slope_dense),
      align = (:right, :top), color = "#7dcfff", fontsize = 10)
text!(axB, 30.0, t_trans[N_MAX]; text = @sprintf("transfer slope = %.3f /qubit\n(O(n)); %.0fx faster at n=%d", slope_trans, speedup, n_common),
      align = (:right, :bottom), color = "#f7768e", fontsize = 10, offset = (0, 4))
axislegend(axB, [hTD, hTT],
    ["dense ED of full H (2^n)",
     "O(n) transfer matrix of Hhat"];
    position = :rc, framevisible = true, backgroundcolor = ("#1f2335", 0.9),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9.5)

out = joinpath(@__DIR__, "..", "src", "assets", "transfer_matrix_scaling.png")
save(out, fig; px_per_unit = 2)
println("WROTE ", abspath(out))

# ============================================================================
# committed machine-readable results file (the memo cites these numbers).
# ============================================================================
datadir = joinpath(@__DIR__, "..", "research", "data")
mkpath(datadir)
datafile = joinpath(datadir, "obj3_transfer.md")
open(datafile, "w") do io
    println(io, "# Obj3(c) — transfer-matrix scaling: O(n) f_round vs exponential dense ED f_exact")
    println(io)
    println(io, "Generated by `docs/plots/transfer_matrix_scaling.jl` (bead rac-gf8.11, panel c).")
    println(io, "Model: near-commuting OPEN chain -J sum ZZ + delta sum XX, delta=$DELTA, J=$J0,")
    println(io, "beta=$BETA, whole-H rescaled (main.tex:1605). Rounding: thm:transforming-hamiltonian,")
    println(io, "main.tex:1601 (mechanical output, FINDINGS A3). f_exact: dense ED of the full")
    println(io, "quantum H (ed.jl). f_round: O(n) transfer matrix of the commuting Hhat")
    println(io, "(partition_function_transfer, rac_partition.h:152; lem:com-ham-fast, main.tex:1959).")
    println(io)
    println(io, "## Headline numbers")
    println(io)
    @printf(io, "- rounding -> exactly commuting chain at every n: max_pair_commutator(Hhat) = %.1e.\n", comm_max)
    @printf(io, "- f_round cross-checks (INDEPENDENT paths): |transfer - dense-ED(Hhat)| <= %.2e (n<=12); ", xchk_max)
    @printf(io, "|dense-ED - C-classical core| = %.2e (n=4).\n", _xc_com)
    @printf(io, "- dense-ED runtime log10(t)-vs-n slope = %.4f /qubit (EXPONENTIAL); transfer slope = %.4f /qubit (O(n)).\n",
            slope_dense, slope_trans)
    @printf(io, "- speedup at n=%d = %.0fx (dense %.5f s vs transfer %.6f s).\n",
            n_common, speedup, t_dense[n_common], t_trans[n_common])
    @printf(io, "- transfer matrix reaches n=%d in %.6f s (f_round=%.6f); dense ED infeasible past ~n=14.\n",
            N_MAX, t_trans[N_MAX], fR[N_MAX])
    @printf(io, "- rounding free-energy error |f_round-f_exact| ~ %.3e (delta-scale, the discarded XX; bounded, slow in n).\n",
            maximum(values(err)))
    println(io)
    println(io, "## Runtime + free-energy table")
    println(io)
    println(io, "| n | t_dense (s) | t_transfer (s) | f_exact | f_round | |f_round-f_exact| |")
    println(io, "|---|-------------|----------------|---------|---------|-------------------|")
    for n in N_DENSE
        @printf(io, "| %d | %.5f | %.6f | %.6f | %.6f | %.3e |\n",
                n, t_dense[n], t_trans[n], fX[n], fR[n], err[n])
    end
    println(io)
    println(io, "## Transfer matrix beyond the dense-ED ceiling (f_round only)")
    println(io)
    println(io, "| n | t_transfer (s) | f_round |")
    println(io, "|---|----------------|---------|")
    for n in N_TRANS
        n > 12 || continue
        @printf(io, "| %d | %.6f | %.6f |\n", n, t_trans[n], fR[n])
    end
    println(io)
    println(io, "## Regression assertions (all PASS at run time)")
    println(io)
    println(io, "1. max_pair_commutator(Hhat) <= 1e-12 at every n (rounding -> commuting chain).")
    println(io, @sprintf("2. f_round transfer == dense ED of Hhat to 1e-9 at every n<=12 (max %.2e), == C classical core (n=4).", xchk_max))
    println(io, @sprintf("3. dense-ED log10(t)-vs-n slope = %.4f >= 0.4 (exponential); transfer slope = %.4f < 0.1 (O(n)).", slope_dense, slope_trans))
    println(io, @sprintf("4. transfer reaches n=%d >= 20 with speedup %.0fx >= 1e4 at n=%d.", N_MAX, speedup, n_common))
    println(io)
    println(io, "## Interpretation")
    println(io)
    println(io, "Rounding-to-commuting turns an exponential-cost quantum free-energy computation into")
    println(io, "a LINEAR-cost classical one. Because the rounded chain commutes EXACTLY,")
    println(io, "e^{-beta Hhat} factorizes (lem:com-ham-fast) and the partition function is an O(n)")
    println(io, "transfer-matrix sweep that never builds the 2^n matrix -- reaching n=$N_MAX in")
    println(io, "microseconds where the dense ED of the full quantum chain takes ~21 s at n=12 and is")
    println(io, "hopeless beyond ~14. The price is the small rounding free-energy error (the discarded")
    println(io, "XX perturbation), delta-scale and bounded. This is the classical tractability the")
    println(io, "rounding buys (cf. the Gibbs/Hamiltonian-simulation applications, main.tex:1935/1959).")
end
println("WROTE ", abspath(datafile))
