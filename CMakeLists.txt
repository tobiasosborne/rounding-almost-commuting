# CMakeLists.txt — librac C core for arXiv:2605.26096 (Rounding Almost Commuting
# Hamiltonians). Mirrors the sibling ../almost-idempotent-channels build, scoped
# to the FIRST increment: library targets + CTest wiring ONLY. No
# install()/export()/pkg-config and no -fvisibility=hidden yet (later
# increments, exactly as the sibling staged it). House style (CLAUDE.md Rules
# 11/12): literate, no marketing; every non-obvious choice commented to its
# reason. The two load-bearing choices are (a) the LAPACKE + explicit-libflint
# link (gotchas below) and (b) the single-compile OBJECT library so the laptop
# does not compile each src twice (once for .so, once for .a).

cmake_minimum_required(VERSION 3.24)
project(RAC VERSION 0.1.0 LANGUAGES C)

# Strict C11, no GNU extensions.
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# RelWithDebInfo (-O2 -g) default for single-config generators.
get_property(_is_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(NOT CMAKE_BUILD_TYPE AND NOT _is_multi_config)
  set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING
      "Build type (RelWithDebInfo => -O2 -g)" FORCE)
endif()

# Rule 4 (fail-loud): the library relies on assert() for its invariants
# (Hermiticity, ||h||<=1, 0<eps<=1, the gapped precondition before a pinch).
# CMake's optimized build types inject -DNDEBUG, which compiles assert() OUT and
# would SILENTLY disable every fail-loud guard. Strip -DNDEBUG from every config
# so asserts stay LIVE regardless of -DCMAKE_BUILD_TYPE. Done before
# add_subdirectory(tests) so the override propagates into that scope.
foreach(_cfg "" _DEBUG _RELEASE _RELWITHDEBINFO _MINSIZEREL)
  string(REGEX REPLACE "[-/]D *NDEBUG" "" CMAKE_C_FLAGS${_cfg}
         "${CMAKE_C_FLAGS${_cfg}}")
endforeach()

# --- Dependencies -----------------------------------------------------------
# FLINT (>=3.0) carries the certified arb/acb path (arb is INSIDE FLINT 3.x, no
# separate libarb). LAPACKE is the C interface to LAPACK that the double path
# (closed-form 2x2 validated against LAPACKE_zheev) will call.
find_package(PkgConfig REQUIRED)
pkg_check_modules(FLINT   REQUIRED IMPORTED_TARGET flint>=3.0)
pkg_check_modules(LAPACKE REQUIRED IMPORTED_TARGET lapacke)
find_package(LAPACK REQUIRED)   # LAPACK::LAPACK (Fortran LAPACK, not LAPACKE)
find_package(BLAS   REQUIRED)   # BLAS::BLAS

# GOTCHA 1 (the LAPACKE link): `pkg-config --libs lapacke` yields only
# `-llapacke` — it does NOT pull in -llapack/-lblas, and find_package(LAPACK)
# gives Fortran LAPACK but NOT the C-interface LAPACKE. So the final link needs
# ALL of: flint + lapacke + lapack + blas + m.
#
# GOTCHA 2 (the missing -lflint): on Debian/Ubuntu the installed flint.pc has
#   Libs: -L${libdir} -lgmp -lmpfr
# — it OMITS -lflint itself. So PkgConfig::FLINT contributes the include dir +
# -lgmp -lmpfr but NOT libflint. Resolve the actual shared object by hand and
# link it explicitly.
find_library(FLINT_LIBRARY NAMES flint REQUIRED)
message(STATUS "RAC: using libflint at ${FLINT_LIBRARY}")

# Common usage requirements (m = C99 complex/real math: cabs/fabs/conj).
set(RAC_DEP_LIBS
    PkgConfig::FLINT
    ${FLINT_LIBRARY}
    PkgConfig::LAPACKE
    LAPACK::LAPACK
    BLAS::BLAS
    m)

# GNUInstallDirs defines CMAKE_INSTALL_{LIBDIR,INCLUDEDIR,BINDIR} (e.g. lib,
# include, bin). Included HERE — before the target_include_directories blocks
# below — because the $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}> arm needs
# the variable set at configure time (the substitution happens when the
# target_include_directories command runs, not lazily inside the genex).
# Mirrors ../almost-idempotent-channels/CMakeLists.txt:95-100.
include(GNUInstallDirs)

# Strict warnings on the library compile (CLAUDE.md "Build & test"). NO -Werror.
set(RAC_WARN_FLAGS -Wall -Wextra -Wpedantic -Wshadow -Wstrict-prototypes)

# --- Library (single-compile via OBJECT library) ----------------------------
# The OBJECT library compiles each src/*.c exactly once; both librac.so and
# librac.a are assembled from $<TARGET_OBJECTS:rac_objs>. GLOB with
# CONFIGURE_DEPENDS re-globs on rebuild so a new src/ file is picked up.
file(GLOB RAC_SRCS CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/src/*.c)

add_library(rac_objs OBJECT ${RAC_SRCS})
set_target_properties(rac_objs PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_compile_options(rac_objs PRIVATE ${RAC_WARN_FLAGS})
# Version single-sourcing: inject project(RAC VERSION) into rac.c -> rac_version().
target_compile_definitions(rac_objs PRIVATE
    RAC_VERSION_STRING="rac ${PROJECT_VERSION}")
target_include_directories(rac_objs PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
target_link_libraries(rac_objs PUBLIC ${RAC_DEP_LIBS})

# Shared librac.so and static librac.a, both from the SAME objects.
add_library(rac        SHARED $<TARGET_OBJECTS:rac_objs>)
add_library(rac_static STATIC $<TARGET_OBJECTS:rac_objs>)
set_target_properties(rac_static PROPERTIES OUTPUT_NAME rac)  # -> librac.a
set_target_properties(rac PROPERTIES
    VERSION   ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR})

# PUBLIC usage requirements on BOTH real libraries. The BUILD_INTERFACE dir
# serves the in-tree build (tests, Julia ccall); the INSTALL_INTERFACE dir tells
# the EXPORTED targets where the installed headers land (<prefix>/include —
# GNUInstallDirs above set CMAKE_INSTALL_INCLUDEDIR). Mirrors
# ../almost-idempotent-channels/CMakeLists.txt:149-155.
foreach(_lib rac rac_static)
  target_include_directories(${_lib} PUBLIC
      $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
      $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
  target_link_libraries(${_lib} PUBLIC ${RAC_DEP_LIBS})
endforeach()

# --- Export header INFRA (generated now, not yet used) ----------------------
# Generate rac_export.h so the RAC_EXPORT/RAC_NO_EXPORT macros exist for a later
# visibility increment. We do NOT set CMAKE_C_VISIBILITY_PRESET this increment,
# so default visibility => librac.so exports all symbols (tests + Julia ccall
# keep full symbol access). The bead spells the path as include/rac/rac_export.h
# (relative => CMAKE_CURRENT_BINARY_DIR); written here in absolute form so the
# install(FILES ...) below has an unambiguous source path. Mirrors
# ../almost-idempotent-channels/CMakeLists.txt:162-165.
include(GenerateExportHeader)
generate_export_header(rac
    BASE_NAME RAC
    EXPORT_FILE_NAME ${CMAKE_CURRENT_BINARY_DIR}/include/rac/rac_export.h)

# --- Install / Export (bead rac-3d1.2) --------------------------------------
# Make the build consumable via modern CMake find_package(RAC CONFIG) exposing
# RAC::rac / RAC::rac_static. Headers go under <includedir>/rac/. GNUInstallDirs
# (included above) supplies the destination dirs. No visibility/RAC_EXPORT work
# here — that is a later increment; at default visibility the .so still exports
# every symbol. (pkg-config + RACConfig.cmake helpers are also a later
# increment; AIC staged them separately — see
# ../almost-idempotent-channels/CMakeLists.txt:205-227.)

# Install the libraries into the EXPORT set RACTargets. The shared librac.so* is
# a LIBRARY artifact, the static librac.a an ARCHIVE; RUNTIME is for DLLs on
# Windows (harmless here). Mirrors
# ../almost-idempotent-channels/CMakeLists.txt:177-180.
install(TARGETS rac rac_static EXPORT RACTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

# Public headers: install include/rac/ but EXCLUDE *_internal.h. RAC's single
# internal header (rac_round_internal.h) currently lives in src/, not
# include/rac/, so the EXCLUDE matches nothing today — kept for future-proofing
# parity with the sibling, so a header ever moved into include/rac/ does not
# silently leak onto the installed public surface. FILES_MATCHING first
# whitelists *.h, then the PATTERN ... EXCLUDE drops any *_internal.h. Mirrors
# ../almost-idempotent-channels/CMakeLists.txt:186-188.
install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/include/rac
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    FILES_MATCHING PATTERN "*.h" PATTERN "*_internal.h" EXCLUDE)

# The generated export header lives in the build tree (not include/rac/), so it
# is installed separately alongside the source headers. Mirrors
# ../almost-idempotent-channels/CMakeLists.txt:192-193.
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/include/rac/rac_export.h
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/rac)

# Export the imported-target description (RACTargets.cmake): the RAC::rac /
# RAC::rac_static targets with their include dirs (INSTALL_INTERFACE) and the
# baked-in link interface (including the absolute ${FLINT_LIBRARY} path — that
# absolute system path is what fixes the missing -lflint for CMake consumers,
# the flint.pc trap; see GOTCHA 2 above). Mirrors
# ../almost-idempotent-channels/CMakeLists.txt:200-203.
install(EXPORT RACTargets
    FILE RACTargets.cmake
    NAMESPACE RAC::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/RAC)

# Generate + install the package config so find_package(RAC CONFIG) works. The
# .in re-finds the deps (PkgConfig::FLINT etc.) the consumer needs in scope.
# Mirrors ../almost-idempotent-channels/CMakeLists.txt:207-218.
include(CMakePackageConfigHelpers)
configure_package_config_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/cmake/RACConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/RACConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/RAC)
write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/RACConfigVersion.cmake
    VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
install(FILES
    ${CMAKE_CURRENT_BINARY_DIR}/RACConfig.cmake
    ${CMAKE_CURRENT_BINARY_DIR}/RACConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/RAC)

# pkg-config file (bead rac-3d1.4). The .in spells out the full private dep
# chain in Libs.private (NOT via Requires: flint) because Debian's flint.pc
# omits -lflint — see the trap note in cmake/rac.pc.in and GOTCHA 2. Mirrors
# ../almost-idempotent-channels/CMakeLists.txt:223-227.
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/cmake/rac.pc.in
    ${CMAKE_CURRENT_BINARY_DIR}/rac.pc @ONLY)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/rac.pc
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)

# --- Tests / CTest ----------------------------------------------------------
include(CTest)                  # defines BUILD_TESTING (default ON)
option(RAC_BUILD_TESTS "Build the RAC test suite" ON)
if(BUILD_TESTING AND RAC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

# --- Benchmarks (bead rac-3md.2) --------------------------------------------
# OFF by default so the laptop `cmake`/`ctest` path never compiles or registers
# a bench (CLAUDE.md Rule 8: fast feedback; the benches are an opt-in audition
# slate, CLAUDE.md Law 4). `make bench` (Makefile) reconfigures with this ON.
# Guarded add_subdirectory keeps the default tree bench-free. Mirrors
# ../almost-idempotent-channels/CMakeLists.txt option(AIC_BUILD_BENCH ...).
option(RAC_BUILD_BENCH "Build the benchmarks" OFF)
if(RAC_BUILD_BENCH)
  add_subdirectory(bench)
endif()
