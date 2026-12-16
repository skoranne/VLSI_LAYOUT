// metal_fill.hpp -- density-driven, DRC-, LVS- and timing-aware dummy metal fill (SKY130 BEOL).
//
// C API (MAGPARSER `exec metalfill`, stand-alone `db_metalfill`):
//   int mfill_run(const char* in_path, const char* opts);
// opts is a space-separated key=value list (see metal_fill.cpp / docs/metalfill/README.md).
// Returns 0 when the fill was written and every self-check passed, the number of failed
// self-checks (> 0) otherwise, -1 on an input / argument error.
#pragma once
#include <cstdint>

#ifdef __cplusplus
extern "C" {
#endif
int mfill_run(const char* in_path, const char* opts);
/* Fortran binding (same arguments, C strings) */
int fmfill_run(const char* in_path, const char* opts);
#ifdef __cplusplus
}
#endif
