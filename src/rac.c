/* rac.c — library identity. The version string is single-sourced from CMake
 * (project(RAC VERSION) -> -DRAC_VERSION_STRING="rac X.Y.Z"); a build that does
 * not define it (a non-CMake compile) gets a LOUD "0.0.0-dev" sentinel rather
 * than a plausible-but-wrong number. Mirrors the sibling src/aic.c convention.
 *
 * This is the only content of the tracer-bullet increment; the algorithm cores
 * (Layer 0 of paper/DEPENDENCY_GRAPH.md: the 2x2 Hermitian spectral primitive,
 * pinch/snap, Pauli decomposition) land next, each in its own <=200 LOC file.
 */
#include "rac/rac.h"

#ifndef RAC_VERSION_STRING
#define RAC_VERSION_STRING "rac 0.0.0-dev"
#endif

const char *rac_version(void)
{
    return RAC_VERSION_STRING;
}
