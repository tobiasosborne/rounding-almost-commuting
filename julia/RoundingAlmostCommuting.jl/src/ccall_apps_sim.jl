# ccall_apps_sim.jl — the low-level @ccall wrappers over the SAMPLING/SIMULATION
# application cores (double path), split from ccall_apps.jl to keep each file under the
# 200-LOC house limit (Rule 10): the Gibbs-sampling reduction + Capel sanity + trace
# norm (rac_gibbs.h, thm:gibbs-reduction main.tex:1935), the e^{iHt}=prod e^{ih_i t}
# factorization oracle + SK gate-count (rac_comham.h, lem:com-ham-fast main.tex:1959),
# and the H = Ĥ + Δ interaction-picture decomposition + gate-complexity (rac_hamsim.h,
# sketch:ham-sim main.tex:1975). INTERNAL (underscore-prefixed, NOT exported); the
# public verbs (api_apps.jl) are built on top. Included AFTER ccall_apps.jl, which
# defines the shared isbits mirrors (_CGibbs/_CComham/_CHamsim) and the _with_cham /
# _unmarshal_rounded helpers this file reuses. bead rac-8f7.8.

# ===========================================================================
# Gibbs reduction (rac_gibbs.h, thm:gibbs-reduction main.tex:1935)
# ===========================================================================

# _gibbs_reduction(H, eps, beta, delta) -> RacGibbs
#   Calls rac_gibbs_reduction_d (round H -> Ĥ, measure ‖H-Ĥ‖ and the trace-norm
# distance, sanity-check Capel, evaluate eq:paramrters) and copies rac_gibbs_t out.
# The internal rounded instance is freed C-side before return.
function _gibbs_reduction(H::RacHamiltonian, eps::Float64, beta::Float64,
                          delta::Float64)::RacGibbs
    out = Ref{_CGibbs}()
    _with_cham(H) do ham_ref
        ccall(_SYM_GIBBS_REDUCTION_D[], Cint,
              (Ptr{_CGibbs}, Ptr{_CHam}, Cdouble, Cdouble, Cdouble),
              out, ham_ref, eps, beta, delta)
    end
    c = out[]
    return RacGibbs(c.param_ok != 0, Float64(c.rounding_err), Float64(c.round_bound),
                    Float64(c.capel_rhs), Float64(c.gibbs_dist), Float64(c.total_err),
                    Float64(c.delta))
end

# _gibbs_continuity_check(H, Hhat, beta) -> Float64
#   The Capel continuity SANITY-CHECK (rac_gibbs.h:164): asserts
# ‖ρ_β(H)-ρ_β(Ĥ)‖₁ <= e^{2 beta ‖H-Ĥ‖} - 1 and returns the nonnegative margin
# rhs - dist. Two distinct rac_hamiltonian_t pointers (kept alive simultaneously).
function _gibbs_continuity_check(H::RacHamiltonian, Hhat::RacHamiltonian,
                                 beta::Float64)::Float64
    return _with_cham(H) do h_ref
        _with_cham(Hhat) do hhat_ref
            ccall(_SYM_GIBBS_CONTINUITY_D[], Cdouble,
                  (Ptr{_CHam}, Ptr{_CHam}, Cdouble), h_ref, hhat_ref, beta)
        end
    end
end

# _gibbs_trace_norm(A) -> Float64
#   The trace norm ‖A‖₁ = sum_k |mu_k(A)| of a dim x dim HERMITIAN A (rac_gibbs.h:152),
# the metric of the Gibbs task. A is row-major-flattened to the interleaved ABI.
function _gibbs_trace_norm(A::AbstractMatrix{<:Number})::Float64
    dim = size(A, 1)
    size(A) == (dim, dim) || throw(ArgumentError(
        "_gibbs_trace_norm: A is $(size(A)), expected square (rac_gibbs.h:152)"))
    flat = _flatten_rc(Matrix{ComplexF64}(A), dim, dim)
    return GC.@preserve flat ccall(_SYM_GIBBS_TRACE_NORM_D[], Cdouble,
                                   (Ptr{ComplexF64}, Cint), flat, Cint(dim))
end

# ===========================================================================
# Commuting-Hamiltonian factorization (rac_comham.h, lem:com-ham-fast main.tex:1959)
# ===========================================================================

# _comham_factorize(H, t; require_commuting, comm_tol, res_tol)
#       -> (out::RacComham, prod::Matrix{ComplexF64})
#   Calls rac_comham_factorize_d: builds e^{iHt} (full) and prod_i e^{i h_i t},
# measures the residual ‖e^{iHt}-prod‖ and the input max_pair_comm, and (when
# require_commuting) ASSERTS the input commutes + the factorization is exact. Writes
# the 2^n x 2^n PRODUCT unitary into a caller-allocated buffer (the simulated
# time-evolution), unflattened to a Julia matrix.
function _comham_factorize(H::RacHamiltonian, t::Float64;
                           require_commuting::Bool=false,
                           comm_tol::Float64=1e-10, res_tol::Float64=1e-9)
    dim = 1 << nqubits(H)
    prod = Vector{ComplexF64}(undef, dim * dim)
    out = Ref{_CComham}()
    _with_cham(H) do ham_ref
        GC.@preserve prod ccall(_SYM_COMHAM_FACTORIZE_D[], Cdouble,
              (Ptr{_CComham}, Ptr{ComplexF64}, Ptr{_CHam}, Cdouble, Cint,
               Cdouble, Cdouble),
              out, prod, ham_ref, t, Cint(require_commuting ? 1 : 0),
              comm_tol, res_tol)
    end
    c = out[]
    rc = RacComham(Float64(c.residual), Float64(c.max_pair_comm),
                   c.commuting != 0, Float64(c.t))
    return rc, _unflatten_rc(prod, dim, dim)
end

# _comham_sk_gate_count(m, delta, t) -> Float64 (rac_comham.h:180), the EXTERNAL
# Solovay-Kitaev gate-count estimate (documented, NOT a certification of SK).
_comham_sk_gate_count(m::Integer, delta::Real, t::Real)::Float64 =
    ccall(_SYM_COMHAM_SK_GATE_COUNT[], Cdouble, (Cint, Cdouble, Cdouble),
          Cint(m), Float64(delta), Float64(t))

# ===========================================================================
# Interaction-picture decomposition (rac_hamsim.h, sketch:ham-sim main.tex:1975)
# ===========================================================================

# _hamsim_decompose(H, eps) -> RacHamsim
#   Calls rac_hamsim_decompose_d, which fills a caller-provided rac_hamsim_t *out
# (malloc'd out.Hhat via round + out.Delta.terms) and asserts the two operator-norm
# bounds + the decomposition residual; returns alpha_B. Unmarshals out.Hhat (the
# commuting "fast" part) and out.Delta (the "slow" part) into native Julia, then frees
# the C buffers via rac_hamsim_clear (try/finally — an unmarshal error still frees).
function _hamsim_decompose(H::RacHamiltonian, eps::Float64)::RacHamsim
    out_ref = Ref(_zero_chamsim())
    return _with_cham(H) do ham_ref
        ccall(_SYM_HAMSIM_DECOMPOSE_D[], Cdouble,
              (Ptr{_CHamsim}, Ptr{_CHam}, Cdouble), out_ref, ham_ref, eps)
        try
            c = out_ref[]
            Hhat = _unmarshal_rounded(c.Hhat; eps=eps)
            md = Int(c.Delta.m)
            dterms = unsafe_wrap(Array, c.Delta.terms, md; own=false)
            # Delta_I = h_I - hat_h_I has per-term norm <= 216 eps^{1/6}
            # (eq:overall-rounding-term-error, main.tex:1619) — well within the
            # eps-scaled ceiling 1 + 216 eps^{1/6} the same nrm_atol enforces.
            Delta = _cterms_hamiltonian(Vector{_CTerm}(dterms), Int(c.Delta.n); eps=eps)
            RacHamsim(Hhat, Delta, Float64(c.alpha_A), Float64(c.alpha_B),
                      Float64(c.bound_B), Float64(c.bound_A), Float64(c.decomp_resid))
        finally
            ccall(_SYM_HAMSIM_CLEAR[], Cvoid, (Ptr{_CHamsim},), out_ref)
        end
    end
end

# _hamsim_gate_complexity(m, T_block, eps, t) -> Float64 (rac_hamsim.h:136), the
# EXTERNAL Low-Wiebe gate-complexity estimate ~O(m(T_block+m) eps^{1/6} t).
_hamsim_gate_complexity(m::Integer, T_block::Integer, eps::Real, t::Real)::Float64 =
    ccall(_SYM_HAMSIM_GATE_COMPLEXITY[], Cdouble, (Cint, Cint, Cdouble, Cdouble),
          Cint(m), Cint(T_block), Float64(eps), Float64(t))
