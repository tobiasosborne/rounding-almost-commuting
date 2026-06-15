# Makefile — thin convenience wrapper over the CMake build.
#
# CMakeLists.txt is the CANONICAL build; this only forwards to cmake/ctest so the
# documented `make` / `make test` muscle-memory works. Generator: the cmake
# DEFAULT (Unix Makefiles) — we do NOT force Ninja (the sibling hit a clock-skew
# "manifest dirty" Ninja failure; the Make generator is robust against it).

BUILD ?= build
JOBS  ?= $(shell nproc 2>/dev/null || echo 2)

.PHONY: all configure test test-fast clean

configure:
	cmake -S . -B $(BUILD)

all: configure
	cmake --build $(BUILD) -j $(JOBS)

# Full suite: every test, parallel, print the log of any failure. Each test has
# a CTest TIMEOUT (fail-loud, no hangs).
test: all
	ctest --test-dir $(BUILD) --output-on-failure -j $(JOBS)

# Sub-second laptop gate: only the `fast`-labelled tests.
test-fast: all
	ctest --test-dir $(BUILD) -L fast --output-on-failure -j $(JOBS)

clean:
	rm -rf $(BUILD)
