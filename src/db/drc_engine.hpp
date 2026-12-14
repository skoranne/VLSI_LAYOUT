#pragma once
// sky130 periphery BEOL DRC engine (rules of the open_pdks sky130A_mr.drc deck).
// Checks: drc_checks.hpp/.cpp (behaviour: SPEC_edge_checks.md); rule table: DRC_SKY130.md.
//
// C API (MAGPARSER `exec drc`, db_drc):
//   h = drc_create(dbu_um)                      dbu_um = micrometres per database unit (0.001)
//   drc_add_boxes(h, "met1", xyxy, n)           n boxes x1,y1,x2,y2 (dbu); layer names: li1 licon mcon
//                                               met1 via met2 via2 met3 via3 met4 via4 met5 areaid_ce
//   total = drc_run(h, "markers=x.oas csv=x.csv only=m1.2,m1.6 threads=16 quiet=0")
//   drc_destroy(h)
// drc_run prints one `DRC rule=<id> count=<n> ...` line per rule and a `DRC total=` line and returns
// the total number of violations (< 0 on error).
#include <cstdint>

extern "C" {
void* drc_create(double dbu_um);
void drc_add_boxes(void* h, const char* layer, const int32_t* xyxy, int64_t n);
// one rectilinear polygon (npts points x,y; closed or open ring); kept as one raw input shape
void drc_add_polygon(void* h, const char* layer, const int32_t* xy, int64_t npts);
// read every sky130 BEOL layer (li1..met5, licon, areaid:ce) of a GDSII/OASIS file, flattened
// (layoutdb); sets the dbu from the file; returns the number of shapes (< 0 on error)
int64_t drc_load_file(void* h, const char* path);
int64_t drc_run(void* h, const char* opts);
void drc_destroy(void* h);
// Fortran-friendly wrappers (handle passed as int64)
int64_t fdrc_create(double dbu_um);
void fdrc_add_boxes(int64_t h, const char* layer, const int32_t* xyxy, int64_t n);
void fdrc_add_polygon(int64_t h, const char* layer, const int32_t* xy, int64_t npts);
int64_t fdrc_load_file(int64_t h, const char* path);
int64_t fdrc_run(int64_t h, const char* opts);
void fdrc_destroy(int64_t h);
}
