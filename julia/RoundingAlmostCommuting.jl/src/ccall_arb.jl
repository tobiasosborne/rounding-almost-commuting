# ccall_arb.jl — the CERTIFIED (_arb) ccall wrappers for the ROUND PIPELINE: the point
# of the FLINT path. The lemma-bound certifiers live in the sibling ccall_arb_lemmas.jl
# (house Rule 10, <=200 LOC). Each returns a rigorous CertifiedBracket [lo, hi]
# (outward-rounded, flint_arb.jl) enclosing the certified quantity. INTERNAL
# (underscore-prefixed, NOT exported); api.jl builds the public certify_* verbs on top.
# bead rac-8f7.7.
#
# WHAT THIS BINDS (paper/src/main.tex, arXiv:2605.26096).
#   _round_term_err_arb        rac_round.h:151  — per-term ||hat_h_idx - h_idx|| ball
#                              AND the 216 eps^{1/6} bound ball (eq:overall-rounding-
#                              term-error, main.tex:1619). The headline certificate.
#   _round_max_pair_comm_arb   rac_round.h:158  — exact-commutation residual ball
#                              max_{I,J} ||[hat_h_I, hat_h_J]|| (eq:exact-commutation,
#                              main.tex:1615) — the lemma's exact-ZERO residual.
#
# RIGOR. Every ball is FLOOR/CEIL outward-rounded (flint_arb.jl _arb_lohi), so the
# returned CertifiedBracket CONTAINS the true value: lo <= true <= hi. The primary
# cross-check (test_arb.jl) is double vs arb@prec=53: the double-path value lies
# INSIDE the certified bracket. rac_round_term_err_arb internally asserts the paper
# inequality err <= 216 eps^{1/6} and SIGABRT's on a violation (Julia cannot catch a C
# abort) — we default to prec=_ARB_PREC_DEFAULT (128) for slack, with prec=53 exercised
# in the tests as the well-slacked double cross-check.
#
# The round certifiers take the rac_rounded_t / rac_hamiltonian_t C STRUCTS (the same
# _CTerm/_CHam/_CRounded isbits mirrors as the double driver, ccall_round.jl), reading
# out->Hhat.terms[idx].h and H->terms[idx].h (the flat row-major h[16]). The lemma
# certifiers (ccall_arb_lemmas.jl) instead take acb_mat_t built logically from Julia
# matrices via flint_arb.jl _with_acb_mat.

# ----- the round pipeline certifiers (rac_round.h:151,158) -----------------------

# _round_term_err_arb(R::RacRounded, H::RacHamiltonian, idx; eps, prec)
#   -> (err::CertifiedBracket, bound::CertifiedBracket)
# Certified per-term error ||hat_h_idx - h_idx|| (err) against 216 eps^{1/6} (bound),
# 1-based `idx`. Rebuilds the rac_rounded_t (only Hhat is read by the certifier) and
# the input rac_hamiltonian_t from the _CTerm/_CHam/_CRounded mirrors (ccall_round.jl);
# rac_round_term_err_arb reads out->Hhat.terms[idx].h and H->terms[idx].h (the flat
# row-major h[16]) so we reuse the EXACT same struct marshalling as the double driver.
# Two arb_t outputs (err, bound) so we drive both arbs explicitly (not via the single
# -ball _with_arb). The C side asserts err <= bound (rac_round_arb.c:60) — run at prec
# (128 by default) for slack; a too-tight ball overshooting the bound would SIGABRT.
function _round_term_err_arb(R::RacRounded, H::RacHamiltonian, idx::Integer;
                             eps::Real, prec::Int = _ARB_PREC_DEFAULT)
    Hhat = rounded(R)
    m = nterms(H)
    (1 ≤ idx ≤ m) || throw(ArgumentError("_round_term_err_arb: idx=$idx out of 1:$m"))
    nterms(Hhat) == m || throw(ArgumentError(
        "_round_term_err_arb: rounded m=$(nterms(Hhat)) != input m=$m"))
    cin  = _hamiltonian_cterms(H)        # input H terms (flat row-major h[16])
    cout = _hamiltonian_cterms(Hhat)     # rounded Hhat terms
    n = nqubits(H)
    errbuf = _arb_new(); bndbuf = _arb_new()
    return GC.@preserve cin cout errbuf bndbuf begin
        Hin = Ref(_CHam(Cint(n), Cint(m), pointer(cin)))
        out = Ref(_CRounded(_CHam(Cint(nqubits(Hhat)), Cint(m), pointer(cout)),
                            Ptr{Cdouble}(C_NULL), 0.0, 0.0, 0.0))
        ep = pointer(errbuf); bp = pointer(bndbuf)
        _arb_init(ep); _arb_init(bp)
        try
            GC.@preserve Hin out ccall(_SYM_ROUND_TERM_ERR_ARB[], Cvoid,
                  (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{_CRounded}, Ptr{_CHam},
                   Cint, Cdouble, Clong),
                  ep, bp, out, Hin, Cint(idx - 1), Float64(eps), Clong(prec))
            elo, ehi = _arb_lohi(ep, prec)
            blo, bhi = _arb_lohi(bp, prec)
            (CertifiedBracket(elo, ehi; label = "‖ĥ_I − h_I‖"),
             CertifiedBracket(blo, bhi; label = "216 eps^{1/6}"))
        finally
            _arb_clear(ep); _arb_clear(bp)
        end
    end
end

# _round_max_pair_comm_arb(Hhat::RacHamiltonian; prec) -> CertifiedBracket
#   Certified exact-commutation residual max_{I,J} ||[hat_h_I, hat_h_J]|| (~0).
function _round_max_pair_comm_arb(Hhat::RacHamiltonian; prec::Int = _ARB_PREC_DEFAULT)
    ct = _hamiltonian_cterms(Hhat)
    lo, hi = GC.@preserve ct begin
        ham = Ref(_CHam(Cint(nqubits(Hhat)), Cint(nterms(Hhat)), pointer(ct)))
        GC.@preserve ham _with_arb(prec) do resp
            ccall(_SYM_ROUND_MAX_PAIR_COMM_ARB[], Cvoid, (Ptr{Cvoid}, Ptr{_CHam}, Clong),
                  resp, ham, Clong(prec))
        end
    end
    return CertifiedBracket(lo, hi; label = "‖[ĥ_I,ĥ_J]‖")
end
