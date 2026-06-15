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
# sub-second `ctest -L fast` laptop gate. Empty for now (only the smoke test
# exists); populate as Layer 0+ certification drivers land.
set(RAC_SLOW_TESTS )

file(GLOB RAC_TEST_SRCS CONFIGURE_DEPENDS
     ${CMAKE_CURRENT_SOURCE_DIR}/test_*.c)

foreach(_src ${RAC_TEST_SRCS})
  get_filename_component(_name ${_src} NAME_WE)
  add_executable(${_name} ${_src})
  target_compile_options(${_name} PRIVATE ${RAC_WARN_FLAGS})
  target_include_directories(${_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(${_name} PRIVATE rac_static)

  add_test(NAME ${_name} COMMAND ${_name})

  # TIMEOUT on EVERY test (fail-loud kill of the hang class). fast: 120 s (all
  # sub-second); slow: 600 s (heavy arb drivers run long but must not hang).
  if(${_name} IN_LIST RAC_SLOW_TESTS)
    set_tests_properties(${_name} PROPERTIES TIMEOUT 600 LABELS "slow")
  else()
    set_tests_properties(${_name} PROPERTIES TIMEOUT 120 LABELS "fast")
  endif()
endforeach()
