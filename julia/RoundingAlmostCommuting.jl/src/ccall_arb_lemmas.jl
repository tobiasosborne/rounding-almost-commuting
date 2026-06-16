# ccall_arb_lemmas.jl — the CERTIFIED (_arb) ccall wrappers for the SUPPORTING LEMMA
# bounds (acb_mat_t inputs, arb_t outputs), split from ccall_arb.jl (the round-pipeline
# certifiers) to keep each file under the 200-LOC house limit (Rule 10). Built on the
# flint_arb.jl FLINT marshalling (_with_acb_mat, _with_arb, the scalar _arb_* helpers).
# Each returns a rigorous outward-rounded CertifiedBracket. INTERNAL (NOT exported).
# bead rac-8f7.7.
#
# WHAT THIS BINDS (paper/src/main.tex, arXiv:2605.26096):
#   _commutator_tri_bound_arb  rac_commutator_tri.h:94 — 2||A-B||||C|| + ||[B,C]||
#                              (lem:transitivity-of-almost, main.tex:1002).
#   _transitivity_residual_arb rac_transitivity.h:123 — ||[A,C]|| through a gapped
#                              pivot B (lem:transitivity, main.tex:1373; ~0).
#   _transitivity_almost_bound_arb rac_transitivity_almost.h:134 — the robust bound
#                              (2 eps/xi)(||A||+||C||+eps/xi) (lem:transitivity-almost,
#                              main.tex:1409).
#   _lambda_min_herm_arb       rac_weyl.h:96 — lambda_min(H) ball (the extractor under
#                              fact:weyl-corollary, main.tex:1042).
#   _op_norm_ptrace_lhs/rhs_arb rac_op_norm_ptrace.h:92,96 — ||M|| and (1/2)||Tr_2 M||
#                              (fact:op-norm-ptrace, main.tex:1056; lhs >= rhs).
#   _double_cheese_term_arb    rac_double_cheese.h:160 — ||h'-h|| and the bound
#                              4(kappa_i/eta_i + kappa_j/eta_j) (lemma:double-extra-
#                              cheese, main.tex:1815).
#   _comm_propagates_normC_arb rac_comm_propagates.h:125 — ||C|| = ||[h_sr,h_sq]||
#                              (thm:comm-propagates-down, main.tex:1534).
#
# acb_mat LAYOUT (flint_arb.jl). The rac arb cores index acb_mat_entry(M,i,j)
# LOGICALLY (entry (i,j) = matrix element), so _with_acb_mat builds the acb_mat from
# the Julia matrix A[i+1,j+1] -> entry (i,j) — NOT the flat row-major double-path
# layout. For the 4x4 two-qubit terms the |i_s i_r> ordering (qubit s = high bit) is
# already baked into the 4x4 Julia matrix the value-types carry.

# _commutator_tri_bound_arb(A, B, C; prec) -> CertifiedBracket
#   2||A-B||||C|| + ||[B,C]|| (lem:transitivity-of-almost, main.tex:1002). A,B,C are
# arbitrary 2x2 complex matrices (NOT necessarily Hermitian — general op-norm).
function _commutator_tri_bound_arb(A::AbstractMatrix, B::AbstractMatrix,
                                   C::AbstractMatrix; prec::Int = _ARB_PREC_DEFAULT)
    lo, hi = _with_acb_mat(A) do Ap
        _with_acb_mat(B) do Bp
            _with_acb_mat(C) do Cp
                _with_arb(prec) do outp
                    ccall(_SYM_COMMUTATOR_TRI_BOUND_ARB[], Cvoid,
                          (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Clong),
                          outp, Ap, Bp, Cp, Clong(prec))
                end
            end
        end
    end
    return CertifiedBracket(lo, hi; label = "2‖A−B‖‖C‖+‖[B,C]‖")
end

# _transitivity_residual_arb(A, B, C; prec) -> CertifiedBracket
#   ||[A,C]|| through a GAPPED Hermitian pivot B (lem:transitivity, main.tex:1373).
# The C side asserts B Hermitian, Delta(B) provably > RAC_TRANS_GAP_TOL, and
# ||[A,B]||,||[B,C]|| not provably above ctol — supply a setup that satisfies these.
function _transitivity_residual_arb(A::AbstractMatrix, B::AbstractMatrix,
                                    C::AbstractMatrix; prec::Int = _ARB_PREC_DEFAULT)
    lo, hi = _with_acb_mat(A) do Ap
        _with_acb_mat(B) do Bp
            _with_acb_mat(C) do Cp
                _with_arb(prec) do outp
                    ccall(_SYM_TRANSITIVITY_RESIDUAL_ARB[], Cvoid,
                          (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Clong),
                          outp, Ap, Bp, Cp, Clong(prec))
                end
            end
        end
    end
    return CertifiedBracket(lo, hi; label = "‖[A,C]‖")
end

# _transitivity_almost_bound_arb(A, B, C, eps, xi; prec) -> CertifiedBracket
#   (2 eps/xi)(||A||+||C||+eps/xi) (lem:transitivity-almost, main.tex:1409). eps, xi
# are arb_t scalars; the C side asserts Delta(B) provably > xi and the hypotheses.
function _transitivity_almost_bound_arb(A::AbstractMatrix, B::AbstractMatrix,
                                        C::AbstractMatrix, eps::Real, xi::Real;
                                        prec::Int = _ARB_PREC_DEFAULT)
    epsbuf = _arb_new(); xibuf = _arb_new()
    return GC.@preserve epsbuf xibuf begin
        epsp = pointer(epsbuf); xip = pointer(xibuf)
        _arb_init(epsp); _arb_init(xip)
        _arb_set_d(epsp, eps); _arb_set_d(xip, xi)
        try
            lo, hi = _with_acb_mat(A) do Ap
                _with_acb_mat(B) do Bp
                    _with_acb_mat(C) do Cp
                        _with_arb(prec) do outp
                            ccall(_SYM_TRANS_ALMOST_BOUND_ARB[], Cvoid,
                                  (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid},
                                   Ptr{Cvoid}, Ptr{Cvoid}, Clong),
                                  outp, Ap, Bp, Cp, epsp, xip, Clong(prec))
                        end
                    end
                end
            end
            CertifiedBracket(lo, hi; label = "(2eps/xi)(‖A‖+‖C‖+eps/xi)")
        finally
            _arb_clear(epsp); _arb_clear(xip)
        end
    end
end

# _lambda_min_herm_arb(H; prec) -> CertifiedBracket
#   lambda_min(H) of an n x n Hermitian H (fact:weyl-corollary extractor, rac_weyl.h:96).
function _lambda_min_herm_arb(H::AbstractMatrix; prec::Int = _ARB_PREC_DEFAULT)
    lo, hi = _with_acb_mat(H) do Hp
        _with_arb(prec) do outp
            ccall(_SYM_LAMBDA_MIN_HERM_ARB[], Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Clong),
                  outp, Hp, Clong(prec))
        end
    end
    return CertifiedBracket(lo, hi; label = "λ_min(H)")
end

# _op_norm_ptrace_lhs_arb / _rhs_arb(M; prec) -> CertifiedBracket
#   lhs = ||M|| and rhs = (1/2)||Tr_2 M|| of a 4x4 Hermitian M (fact:op-norm-ptrace,
# main.tex:1056). The fact certifies lhs >= rhs; the test asserts lo(lhs) >= hi(rhs)
# (rigorous) when M is generic.
function _op_norm_ptrace_lhs_arb(M::AbstractMatrix; prec::Int = _ARB_PREC_DEFAULT)
    lo, hi = _with_acb_mat(M) do Mp
        _with_arb(prec) do outp
            ccall(_SYM_OP_NORM_PTRACE_LHS_ARB[], Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Clong),
                  outp, Mp, Clong(prec))
        end
    end
    return CertifiedBracket(lo, hi; label = "‖M‖")
end

function _op_norm_ptrace_rhs_arb(M::AbstractMatrix; prec::Int = _ARB_PREC_DEFAULT)
    lo, hi = _with_acb_mat(M) do Mp
        _with_arb(prec) do outp
            ccall(_SYM_OP_NORM_PTRACE_RHS_ARB[], Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Clong),
                  outp, Mp, Clong(prec))
        end
    end
    return CertifiedBracket(lo, hi; label = "(1/2)‖Tr_2 M‖")
end

# _double_cheese_term_arb(h, Ri, Rj, eta_i, eta_j; prec)
#   -> (err::CertifiedBracket, bound::CertifiedBracket)
# Certified ||h'-h|| (err) and 4(kappa_i/eta_i + kappa_j/eta_j) (bound) for the
# double-pinched 4x4 term h (lemma:double-extra-cheese property 2, main.tex:1815).
# Ri, Rj are 2x2 gapped pivots or `nothing` (identity factor -> NULL acb_mat). The C
# side asserts err <= bound — run at prec for slack.
function _double_cheese_term_arb(h::AbstractMatrix, Ri, Rj, eta_i::Real, eta_j::Real;
                                 prec::Int = _ARB_PREC_DEFAULT)
    errbuf = _arb_new(); bndbuf = _arb_new()
    # NULL acb_mat for an identity-superoperator factor (Ri/Rj === nothing).
    _run(hp, Rip, Rjp) = GC.@preserve errbuf bndbuf begin
        ep = pointer(errbuf); bp = pointer(bndbuf)
        _arb_init(ep); _arb_init(bp)
        try
            ccall(_SYM_DOUBLE_CHEESE_TERM_ARB[], Cvoid,
                  (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid},
                   Cdouble, Cdouble, Clong),
                  ep, bp, hp, Rip, Rjp, Float64(eta_i), Float64(eta_j), Clong(prec))
            elo, ehi = _arb_lohi(ep, prec)
            blo, bhi = _arb_lohi(bp, prec)
            (CertifiedBracket(elo, ehi; label = "‖h'−h‖"),
             CertifiedBracket(blo, bhi; label = "4(κ_i/η_i+κ_j/η_j)"))
        finally
            _arb_clear(ep); _arb_clear(bp)
        end
    end
    # Build the matrices, threading NULL for nothing pivots.
    return _with_acb_mat(h) do hp
        _maybe_acb_mat(Ri) do Rip
            _maybe_acb_mat(Rj) do Rjp
                _run(hp, Rip, Rjp)
            end
        end
    end
end

# _comm_propagates_normC_arb(hsr, hsq; prec) -> CertifiedBracket
#   ||C|| = ||[h_sr, h_sq]|| (thm:comm-propagates-down, main.tex:1534), 4x4 Hermitian.
function _comm_propagates_normC_arb(hsr::AbstractMatrix, hsq::AbstractMatrix;
                                    prec::Int = _ARB_PREC_DEFAULT)
    lo, hi = _with_acb_mat(hsr) do srp
        _with_acb_mat(hsq) do sqp
            _with_arb(prec) do outp
                ccall(_SYM_COMM_PROP_NORMC_ARB[], Cvoid,
                      (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}, Clong),
                      outp, srp, sqp, Clong(prec))
            end
        end
    end
    return CertifiedBracket(lo, hi; label = "‖[h_sr,h_sq]‖")
end

# Run `f(matp)` with an acb_mat built from M, or with a NULL pointer if M === nothing
# (the identity-superoperator factor of double-extra-cheese). Lets a single call site
# pass either a 2x2 pivot or the identity.
function _maybe_acb_mat(f, M)
    M === nothing && return f(Ptr{Cvoid}(C_NULL))
    return _with_acb_mat(f, M)
end
