# librac.jl — librac.so discovery (Preferences), the dlopen'd handle, the dlsym'd
# symbol table for every C entry point, and __init__. Owns the native-library
# lifecycle so the main module body stays declarative. Mirrors the sibling
# ../almost-idempotent-channels/julia/.../src/libaic.jl.
#
# LIBPATH DISCOVERY: default = build/librac.so relative to the repo root. This
# package lives THREE directory levels below the repo root
# (julia/RoundingAlmostCommuting.jl/src), so the repo root is
# joinpath(@__DIR__, "..", "..", ".."). To point elsewhere call
# set_librac_path!(p) (writes LocalPreferences.toml; restart Julia to apply).
#
# SYMBOL TABLE: one Ref{Ptr{Cvoid}} per C entry point; __init__ dlsym's each. The
# ccall wrappers read the Ref and use the dlsym-handle 4-arg ccall form. Only
# rac_version is wrapped this increment.

using Libdl
using Preferences

const _DEFAULT_LIBRAC = let
    repo = abspath(joinpath(@__DIR__, "..", "..", ".."))   # pkg is 3 levels deep
    joinpath(repo, "build", "librac.so")
end

const LIBRAC_PATH = @load_preference("librac_path", _DEFAULT_LIBRAC)

"""
    set_librac_path!(p) -> Nothing

Persist an absolute path to `librac.so` as a package Preference
(LocalPreferences.toml). Use when the default `build/librac.so` (relative to the
repo root) does not resolve. Restart Julia to apply (baked into the precompiled
image).
"""
function set_librac_path!(p)
    @set_preferences!("librac_path" => string(p))
    @info "librac_path set to $(string(p)); restart Julia to apply."
    return nothing
end

"""
    librac_path() -> String

Absolute path to the dynamically-loaded `librac.so`. For debugging linkage.
"""
librac_path() = LIBRAC_PATH

const _LIBRAC_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)
const _SYM_VERSION   = Ref{Ptr{Cvoid}}(C_NULL)

const _ALL_SYMS = (
    (:rac_version, _SYM_VERSION),
)

function __init__()
    if !isfile(LIBRAC_PATH)
        error("RoundingAlmostCommuting: librac.so not found at \"$LIBRAC_PATH\".\n" *
              "Build it:  cmake -S . -B build && cmake --build build   (in the repo root)\n" *
              "or point at an existing build:  " *
              "RoundingAlmostCommuting.set_librac_path!(\"/abs/path/librac.so\")  (then restart Julia)")
    end
    # Pre-load the SYSTEM libgmp.so.10 with RTLD_GLOBAL before librac/libflint are
    # mapped, to work around the Julia bundled-libgmp ABI mismatch (libflint
    # resolves __gmpn_* against the wrong libgmp otherwise). Load-bearing on this
    # machine (carried verbatim from the sibling). KEEP.
    try
        Libdl.dlopen("/lib/x86_64-linux-gnu/libgmp.so.10",
                     Libdl.RTLD_NOW | Libdl.RTLD_GLOBAL)
    catch
        try
            Libdl.dlopen("libgmp.so.10", Libdl.RTLD_NOW | Libdl.RTLD_GLOBAL)
        catch
            # silently ignore on systems without a discoverable system libgmp
        end
    end
    flags = Libdl.RTLD_NOW | Libdl.RTLD_GLOBAL | Libdl.RTLD_DEEPBIND
    _LIBRAC_HANDLE[] = Libdl.dlopen(LIBRAC_PATH, flags)
    for (sym, ref) in _ALL_SYMS
        ref[] = Libdl.dlsym(_LIBRAC_HANDLE[], sym)
    end
    return nothing
end
