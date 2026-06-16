# show.jl — compact `show(io, x)` (one line, used in arrays / interpolation) and
# multi-line `show(io, ::MIME"text/plain", x)` (the REPL display) for every value
# type. Mirror of the sibling
# ../almost-idempotent-channels/julia/.../src/show.jl: a shared _fmtnum helper, a
# compact one-liner per type, a labelled multi-line block per type, with the
# CERTIFICATION numbers (bound vs realized error, the exact-commutation residual,
# the certified bracket [lo, hi]) front and centre.
#
# Unicode is restricted to the glyphs the project already uses in comments and docs
# (Ĥ Δ ⊗ σ ≤ ‖ ε λ ∈ →); no emoji, no marketing (Rule 12). Numbers are concrete:
# "max term err 2.1e-02 ≤ bound 6.85e+01 (216 eps^{1/6})", never "very accurate".
# Dispatches on EVERY value-type, so this file is included AFTER all the types_*.jl.

# ----- number formatting helper (shared with the sibling show.jl) -----

# Format a scalar for display: tiny/huge magnitudes in scientific notation,
# mid-range with a few decimals, exact 0 as "0.0". The headline bound 216 eps^{1/6}
# is O(10..100), per-term errors are O(1e-2), commutation residuals are O(1e-12),
# so all three bands are exercised.
function _fmtnum(x::Real)
    x == 0 && return "0.0"
    isnan(x) && return "NaN"
    isinf(x) && return x > 0 ? "Inf" : "-Inf"
    ax = abs(x)
    if ax < 1e-3 || ax ≥ 1e5
        return Printf.@sprintf("%.2e", x)            # 2.1e-12, 1.23e+05
    elseif ax < 1
        return Printf.@sprintf("%.4f", x)            # 0.0210, 0.2700
    elseif ax < 1e3
        return Printf.@sprintf("%.2f", x)            # 1.00, 68.49
    else
        return Printf.@sprintf("%.4g", x)
    end
end

# ----- CertifiedBracket (the arb-path certified ball [lo, hi]) -----

# compact: "[0.0190, 0.0210]"  or with a point estimate "[0.0190, 0.0200, 0.0210]"
function Base.show(io::IO, b::CertifiedBracket)
    if b.value === nothing
        print(io, "[", _fmtnum(b.lo), ", ", _fmtnum(b.hi), "]")
    else
        print(io, "[", _fmtnum(b.lo), ", ", _fmtnum(b.value), ", ", _fmtnum(b.hi), "]")
    end
end

function Base.show(io::IO, ::MIME"text/plain", b::CertifiedBracket)
    head = isempty(b.label) ? "CertifiedBracket" : "CertifiedBracket  $(b.label)"
    println(io, head)
    print(io, "  ", _fmtnum(b.lo), "  ≤  x  ≤  ", _fmtnum(b.hi),
          "        (width ", _fmtnum(width(b)), ")")
    if b.value !== nothing
        print(io, "\n  value = ", _fmtnum(b.value))
    end
end

# ----- RacTerm (a single 2-local term on the ordered pair (s, r)) -----

# compact: "RacTerm(0→1, ‖h‖=0.50)"
Base.show(io::IO, t::RacTerm) =
    print(io, "RacTerm(", t.s, "→", t.r, ", ‖h‖=", _fmtnum(opnorm(t.h)), ")")

function Base.show(io::IO, ::MIME"text/plain", t::RacTerm)
    println(io, "RacTerm  h_{", t.s, ",", t.r, "}  on qubits (", t.s, ", ", t.r,
            ")   (4×4 Hermitian, |i_s i_r> basis, s = high bit)")
    print(io, "  ‖h‖ = ", _fmtnum(opnorm(t.h)),
          "   (≤ 1, the unit-norm hypothesis ‖h_I‖ ≤ 1)")
end

# ----- RacHamiltonian (H = Σ_{(s,r)∈E} h_{s,r}) -----

# compact: "RacHamiltonian(n=3, m=2)"
Base.show(io::IO, H::RacHamiltonian) =
    print(io, "RacHamiltonian(n=", H.n, ", m=", H.m, ")")

function Base.show(io::IO, ::MIME"text/plain", H::RacHamiltonian)
    println(io, "RacHamiltonian  H = Σ_{(s,r)∈E} h_{s,r}")
    println(io, "  qubits n = ", H.n, ",  terms m = ", H.m)
    # The edge list (the support graph E). Right-justify s and r so the columns
    # line up; cap the listing so a large m does not flood the REPL.
    es = [(t.s, t.r) for t in H.terms]
    edstr = join(("(" * string(s) * "," * string(r) * ")" for (s, r) in es), " ")
    if H.m ≤ 12
        print(io, "  edges E = ", isempty(edstr) ? "(none)" : edstr)
    else
        head = join(("(" * string(s) * "," * string(r) * ")" for (s, r) in es[1:12]), " ")
        print(io, "  edges E = ", head, " … (", H.m - 12, " more)")
    end
end

# ----- RacRounded (the rounded Ĥ + the Law-3 certification numbers) -----
#
# THE SHOWCASE. The header carries the headline guarantee; the body puts the
# realized max-term error NEXT TO its spec bound = 216 eps^{1/6} (the
# eq:overall-rounding-term-error certificate) and the exact-commutation residual
# max_{I,J} ‖[ĥ_I, ĥ_J]‖ (eq:exact-commutation, ≈ 0). A "✓"/"✗" is avoided
# (Rule 12 — no glyphs the docs do not use); we print "ok"/"OVER" instead.

# compact: "RacRounded(m=2, max_err=0.0210 ≤ bound=68.49)"
Base.show(io::IO, R::RacRounded) =
    print(io, "RacRounded(m=", R.Hhat.m, ", max_err=", _fmtnum(R.max_term_err),
          " ≤ bound=", _fmtnum(R.bound), ")")

function Base.show(io::IO, ::MIME"text/plain", R::RacRounded)
    println(io, "RacRounded  Ĥ = Σ ĥ_{s,r}   (exactly commuting, thm:transforming-hamiltonian)")
    println(io, "  qubits n = ", R.Hhat.n, ",  terms m = ", R.Hhat.m)
    # bound vs realized max-term error (eq:overall-rounding-term-error).
    ok = R.max_term_err ≤ R.bound + 1e-9
    println(io, "  max term err = ", _fmtnum(R.max_term_err),
            "  ≤  bound = ", _fmtnum(R.bound), "  (216 eps^{1/6})   [",
            ok ? "ok" : "OVER", "]")
    # exact-commutation residual (eq:exact-commutation, ≈ 0).
    print(io, "  max pair comm = ", _fmtnum(R.max_pair_comm),
          "   (max_{I,J} ‖[ĥ_I, ĥ_J]‖, ≈ 0)")
end

# ----- the Section-6 application result types -----

# RacAclh — the (gamma,eps)-2-ACLH → (gamma')-2-CLH reduction.
Base.show(io::IO, A::RacAclh) =
    print(io, "RacAclh(gammap=", _fmtnum(A.gammap), ", shift=", _fmtnum(A.shift), ")")

function Base.show(io::IO, ::MIME"text/plain", A::RacAclh)
    println(io, "RacAclh  (γ,ε)-2-ACLH → (γ')-2-CLH   (thm:aclh-to-clh-reduction)")
    println(io, "  thresholds  a = ", _fmtnum(A.a), " → a' = ", _fmtnum(A.ap),
            ",   b = ", _fmtnum(A.b), " → b' = ", _fmtnum(A.bp))
    println(io, "  reduced gap γ' = ", _fmtnum(A.gammap), "   (γ − 432 eps^{1/6})")
    print(io, "  λ_min shift = ", _fmtnum(A.shift), "   (≤ 216 m eps^{1/6})")
end

# RacNpc — the NP-containment verdict.
Base.show(io::IO, v::RacNpc) =
    print(io, "RacNpc(in_np=", v.in_np, ", margin=", _fmtnum(v.margin), ")")

function Base.show(io::IO, ::MIME"text/plain", v::RacNpc)
    println(io, "RacNpc  NP-containment verdict   (corollary:NP-Containment)")
    println(io, "  in NP: ", v.in_np ? "yes" : "no",
            "   (γ' = ", _fmtnum(v.gammap), " ≥ thr = ", _fmtnum(v.thr), ")")
    println(io, "  margin γ' − thr = ", _fmtnum(v.margin),
            "   (≥ 0 iff in NP)")
    print(io, "  max pair comm = ", _fmtnum(v.max_pair_comm), "   (witness exact-commutation, ≈ 0)")
end

# RacGibbs — the Gibbs-sampling reduction verdict.
Base.show(io::IO, G::RacGibbs) =
    print(io, "RacGibbs(param_ok=", G.param_ok, ", total_err=", _fmtnum(G.total_err),
          " ≤ δ=", _fmtnum(G.delta), ")")

function Base.show(io::IO, ::MIME"text/plain", G::RacGibbs)
    println(io, "RacGibbs  Gibbs-sampling reduction   (thm:gibbs-reduction)")
    println(io, "  params ok: ", G.param_ok ? "yes" : "no",
            "   (216 m eps^{1/6} ≤ ln(1+δ/2)/2β)")
    println(io, "  ‖H − Ĥ‖ = ", _fmtnum(G.rounding_err), "  ≤  ", _fmtnum(G.round_bound),
            "   (216 m eps^{1/6})")
    println(io, "  trace dist ‖ρ_β(H) − ρ_β(Ĥ)‖₁ = ", _fmtnum(G.gibbs_dist),
            "  ≤  Capel rhs ", _fmtnum(G.capel_rhs))
    print(io, "  total err = ", _fmtnum(G.total_err), "  ≤  δ = ", _fmtnum(G.delta))
end

# RacComham — the e^{iHt} = Π e^{ih_i t} factorization oracle.
Base.show(io::IO, C::RacComham) =
    print(io, "RacComham(commuting=", C.commuting, ", residual=", _fmtnum(C.residual), ")")

function Base.show(io::IO, ::MIME"text/plain", C::RacComham)
    println(io, "RacComham  e^{iHt} = Π_i e^{i h_i t} oracle   (lem:com-ham-fast, t = ",
            _fmtnum(C.t), ")")
    println(io, "  commuting: ", C.commuting ? "yes" : "no",
            "   (max_{i,j} ‖[h_i, h_j]‖ = ", _fmtnum(C.max_pair_comm), ")")
    print(io, "  residual ‖e^{iHt} − Π e^{ih_i t}‖ = ", _fmtnum(C.residual),
          "   (≈ 0 iff commuting)")
end

# RacHamsim — the H = Ĥ + Δ interaction-picture decomposition.
Base.show(io::IO, S::RacHamsim) =
    print(io, "RacHamsim(α_B=", _fmtnum(S.alpha_B), " ≤ ", _fmtnum(S.bound_B), ")")

function Base.show(io::IO, ::MIME"text/plain", S::RacHamsim)
    println(io, "RacHamsim  H = Ĥ + Δ   (sketch:ham-sim; m = ", S.Hhat.Hhat.m, " terms)")
    println(io, "  α_A = ‖Ĥ‖ = ", _fmtnum(S.alpha_A), "  ≤  ", _fmtnum(S.bound_A),
            "   (m(1+216 eps^{1/6}))")
    println(io, "  α_B = ‖Δ‖ = ‖H − Ĥ‖ = ", _fmtnum(S.alpha_B), "  ≤  ", _fmtnum(S.bound_B),
            "   (216 m eps^{1/6}; the norm the speedup scales in)")
    print(io, "  decomp residual ‖H − (Ĥ + Δ)‖ = ", _fmtnum(S.decomp_resid), "   (≈ 0)")
end
