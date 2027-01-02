// viewer_project.hpp -- JSON and DuckDB multifile project specification loader for MAGVIEWER.
//
// Supports opening multiple layout files (e.g. a hierarchical DEF2OASIS design data lake together
// with a separate SKY130 dummy metal-fill OASIS file) as a unified project view from either:
//   1. JSON project manifest (.json), parsed via nlohmann/json; or
//   2. DuckDB database (.duckdb / .db), queried read-only via dynamically loaded libduckdb C API
//      (with CLI `duckdb -readonly -json` fallback when libduckdb is not in the library path).
#pragma once

#ifdef __cplusplus
extern "C" {
#endif

// Returns 1 if `path` has a multifile project extension (.json, .duckdb, .db), else 0.
int viewer_project_is_project_path(const char* path);

// Loads a JSON or DuckDB project file into the project table.
// Returns the number of project file entries (>= 1) on success, or <= 0 on error (message in `err`).
int viewer_project_load(const char* path,
                        char* title_out, int title_len,
                        char* backend_out, int backend_len,
                        char* err_out, int err_len);

// Number of entries currently loaded.
int viewer_project_count(void);

// Retrieves 0-based project entry `idx`. Returns 0 on success, -1 if out of range.
// flatten_out: -1 = viewer default, 0 = cell view, 1 = flatten hierarchy.
// visible_out: 1 = visible initially, 0 = hidden initially.
int viewer_project_entry(int idx,
                         char* path_out, int path_len,
                         char* alias_out, int alias_len,
                         char* role_out, int role_len,
                         char* cell_out, int cell_len,
                         int* flatten_out,
                         int* visible_out,
                         double* offset_x_um_out,
                         double* offset_y_um_out);

void viewer_project_clear(void);

#ifdef __cplusplus
}
#endif
