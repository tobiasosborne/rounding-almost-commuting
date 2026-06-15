"""
    RoundingAlmostCommuting

Julia bindings for the librac C/arb core realizing the rounding algorithm of
*Rounding Almost Commuting Hamiltonians* (Faisal, Natarajan, Poremba;
arXiv:2605.26096): round a 2-local qubit Hamiltonian with pairwise
`eps`-almost-commuting terms to a nearby exactly commuting one, per-term error
`216 eps^(1/6)`.

This is the tracer-bullet increment: it binds only `rac_version`, proving the
Julia -> librac.so -> FLINT/LAPACK toolchain end to end. The algorithm verbs
(pinch, snap, Pauli decomposition, the rounding pipeline, and the bound
certifiers) land as the C cores are implemented bottom-up along
paper/DEPENDENCY_GRAPH.md. Native-library lifecycle (Preferences libpath, the
dlopen'd handle, the dlsym'd symbol table, __init__ with the load-bearing libgmp
preload + RTLD_DEEPBIND) lives in src/librac.jl. NO PYTHON.
"""
module RoundingAlmostCommuting

# Native-library lifecycle: Preferences libpath, dlopen handle, dlsym'd symbol
# table, __init__. Defines librac_path, set_librac_path!, the _SYM_* Refs.
include("librac.jl")

"""
    rac_version() -> String

The librac version string ("rac X.Y.Z"), via the C entry point `rac_version`.
A round-trip probe that the native library is loaded and callable.
"""
function rac_version()::String
    p = ccall(_SYM_VERSION[], Cstring, ())
    return unsafe_string(p)
end

export rac_version, librac_path, set_librac_path!

end # module RoundingAlmostCommuting
