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

foreach(_lib rac rac_static)
  target_include_directories(${_lib} PUBLIC
      $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
  target_link_libraries(${_lib} PUBLIC ${RAC_DEP_LIBS})
endforeach()

# --- Tests / CTest ----------------------------------------------------------
include(CTest)                  # defines BUILD_TESTING (default ON)
option(RAC_BUILD_TESTS "Build the RAC test suite" ON)
if(BUILD_TESTING AND RAC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
