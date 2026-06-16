# tests/CMakeLists.txt — CTest wiring for the librac C core. Each tests/test_*.c
# becomes one executable + one add_test; CTest runs them in parallel and never
# auto-executes a stray probe (only the test_*.c pattern is registered). Every
# test gets a TIMEOUT so a non-converging point fails loud (CLAUDE.md Rule 4)
# instead of hanging the gate.
#
# Tests link the STATIC library (librac.a) so they retain full internal-symbol
# access once a later increment turns on -fvisibility=hidden. The static lib
# carries the flint+lapacke+lapack+blas+m link line and the include dirs as
# PUBLIC usage requirements, so tests inherit them.

set(RAC_WARN_FLAGS -Wall -Wextra -Wpedantic -Wshadow -Wstrict-prototypes)

# `slow` set: the arb-heavy / large-n drivers that should stay out of the
# sub-second `ctest -L fast` laptop gate. test_round_large_m_scaling sweeps
# structured 1D-chain / 2D-grid families to m ~ 264 terms (O(m^2) pairwise
# commutator scans, many small eigensolves), so it runs seconds, not sub-second.
set(RAC_SLOW_TESTS
    test_round_large_m_scaling
    test_partition_transfer)   # sweeps 1D chains to n ~ 8000 for the O(n) timing demo

# --- Shared non-driver test helpers -----------------------------------------
# tests/rac_*.c are NOT test drivers (no main()) — they are the shared
# adversarial-instance corpus (rac_adversarial.c, bead rac-a6m.1). Archive them
# once into a static support lib that every test links, mirroring the sibling's
# aic_testsupport. The glob matches `rac_*.c` (helpers), never `test_*.c`
# (drivers); CONFIGURE_DEPENDS picks up new helpers on rebuild.
file(GLOB RAC_TEST_HELPERS CONFIGURE_DEPENDS
     ${CMAKE_CURRENT_SOURCE_DIR}/rac_*.c)
add_library(rac_testsupport STATIC ${RAC_TEST_HELPERS})
target_compile_options(rac_testsupport PRIVATE ${RAC_WARN_FLAGS})
# -Itests so the helpers see rac_adversarial.h; rac_static carries the project
# include dirs + the flint/lapacke/lapack/blas/m link line as PUBLIC usage reqs.
target_include_directories(rac_testsupport PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(rac_testsupport PUBLIC rac_static)

file(GLOB RAC_TEST_SRCS CONFIGURE_DEPENDS
     ${CMAKE_CURRENT_SOURCE_DIR}/test_*.c)

foreach(_src ${RAC_TEST_SRCS})
  get_filename_component(_name ${_src} NAME_WE)
  add_executable(${_name} ${_src})
  target_compile_options(${_name} PRIVATE ${RAC_WARN_FLAGS})
  target_include_directories(${_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(${_name} PRIVATE rac_static rac_testsupport)

  add_test(NAME ${_name} COMMAND ${_name})

  # TIMEOUT on EVERY test (fail-loud kill of the hang class). fast: 120 s (all
  # sub-second); slow: 600 s (heavy arb drivers run long but must not hang).
  if(${_name} IN_LIST RAC_SLOW_TESTS)
    set_tests_properties(${_name} PROPERTIES TIMEOUT 600 LABELS "slow")
  else()
    set_tests_properties(${_name} PROPERTIES TIMEOUT 120 LABELS "fast")
  endif()
endforeach()
