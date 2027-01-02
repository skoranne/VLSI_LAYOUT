// viewer_project.cpp -- JSON and DuckDB multifile project specification loader for MAGVIEWER.
#include "viewer_project.hpp"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using json = nlohmann::json;

struct ProjectEntry {
    std::string path;
    std::string alias;
    std::string role;
    std::string cell;
    int flatten = -1;       // -1 = viewer default, 0 = cell view, 1 = flatten
    int visible = 1;
    double offset_x_um = 0.0;
    double offset_y_um = 0.0;
};

static std::vector<ProjectEntry> g_entries;
static std::string g_title;
static std::string g_backend;

static void copy_cstr(const std::string& src, char* dst, int dst_len) {
    if (!dst || dst_len <= 0) return;
    size_t n = std::min<size_t>(src.size(), (size_t)(dst_len - 1));
    if (n > 0) std::memcpy(dst, src.data(), n);
    dst[n] = '\0';
}

static std::string lower_ext(const std::string& p) {
    auto dot = p.find_last_of('.');
    auto slash = p.find_last_of("/\\");
    if (dot == std::string::npos || (slash != std::string::npos && dot < slash)) return "";
    std::string e = p.substr(dot + 1);
    for (char& c : e) c = (char)std::tolower((unsigned char)c);
    return e;
}

static std::string parent_dir(const std::string& p) {
    auto slash = p.find_last_of("/\\");
    if (slash == std::string::npos) return ".";
    if (slash == 0) return "/";
    return p.substr(0, slash);
}

static std::string basename_stem(const std::string& p) {
    auto slash = p.find_last_of("/\\");
    std::string b = (slash == std::string::npos) ? p : p.substr(slash + 1);
    auto dot = b.find_last_of('.');
    if (dot != std::string::npos && dot > 0) b = b.substr(0, dot);
    return b;
}

static std::string resolve_path(const std::string& raw, const std::string& base_dir) {
    if (raw.empty()) return raw;
    if (raw[0] == '/') return raw;
    if (raw.size() >= 2 && raw[0] == '~' && raw[1] == '/') {
        const char* home = std::getenv("HOME");
        if (home && home[0]) return std::string(home) + raw.substr(1);
    }
    return base_dir + "/" + raw;
}

static bool parse_bool_or_int(const json& v, int& out) {
    if (v.is_null()) return false;
    if (v.is_boolean()) { out = v.get<bool>() ? 1 : 0; return true; }
    if (v.is_number_integer()) { out = v.get<int>() != 0 ? 1 : 0; return true; }
    if (v.is_string()) {
        std::string s = v.get<std::string>();
        for (char& c : s) c = (char)std::tolower((unsigned char)c);
        if (s == "true" || s == "1" || s == "yes") { out = 1; return true; }
        if (s == "false" || s == "0" || s == "no") { out = 0; return true; }
    }
    return false;
}

static double parse_double_val(const json& v, double def_val) {
    if (v.is_number()) return v.get<double>();
    if (v.is_string()) {
        const std::string s = v.get<std::string>();
        if (!s.empty()) return std::atof(s.c_str());
    }
    return def_val;
}

static std::string get_str_ci(const json& obj, std::initializer_list<const char*> keys) {
    for (const char* k : keys) {
        for (auto it = obj.begin(); it != obj.end(); ++it) {
            std::string ik = it.key();
            for (char& c : ik) c = (char)std::tolower((unsigned char)c);
            if (ik == k && !it.value().is_null()) {
                if (it.value().is_string()) return it.value().get<std::string>();
            }
        }
    }
    return "";
}

static const json* find_ci(const json& obj, std::initializer_list<const char*> keys) {
    for (const char* k : keys) {
        for (auto it = obj.begin(); it != obj.end(); ++it) {
            std::string ik = it.key();
            for (char& c : ik) c = (char)std::tolower((unsigned char)c);
            if (ik == k && !it.value().is_null()) return &(*it);
        }
    }
    return nullptr;
}

static bool parse_one_entry(const json& item, const std::string& base_dir, size_t idx,
                            ProjectEntry& out, std::string& err) {
    if (item.is_string()) {
        out.path = resolve_path(item.get<std::string>(), base_dir);
    } else if (item.is_object()) {
        out.path = resolve_path(get_str_ci(item, {"path", "file", "filename", "uri", "oasis", "layout"}), base_dir);
        out.role = get_str_ci(item, {"role", "kind", "type", "purpose"});
        out.alias = get_str_ci(item, {"alias", "tag", "label", "name"});
        out.cell = get_str_ci(item, {"cell", "top_cell", "top", "view_cell"});
        if (const json* jf = find_ci(item, {"flatten", "flat", "use_hier"})) {
            int fv = 0;
            if (parse_bool_or_int(*jf, fv)) out.flatten = fv;
        }
        if (const json* jv = find_ci(item, {"visible", "show", "enabled"})) {
            int vv = 1;
            if (parse_bool_or_int(*jv, vv)) out.visible = vv;
        }
        if (const json* jx = find_ci(item, {"offset_x_um", "dx_um", "x_um"})) {
            out.offset_x_um = parse_double_val(*jx, 0.0);
        }
        if (const json* jy = find_ci(item, {"offset_y_um", "dy_um", "y_um"})) {
            out.offset_y_um = parse_double_val(*jy, 0.0);
        }
    } else {
        err = "project entry must be an object or path string";
        return false;
    }

    if (out.path.empty()) {
        err = "project entry is missing 'path'";
        return false;
    }
    if (out.role.empty()) {
        std::string lp = out.path;
        for (char& c : lp) c = (char)std::tolower((unsigned char)c);
        if (idx == 0 && lp.find("fill") == std::string::npos) out.role = "design";
        else if (lp.find("fill") != std::string::npos) out.role = "fill";
        else out.role = (idx == 0) ? "design" : "overlay";
    }
    if (out.alias.empty()) {
        out.alias = out.role;
    }
    // Secondary overlay files (e.g. metal fill OASIS) default to flat overlay onto the primary view.
    if (out.flatten < 0 && idx > 0) out.flatten = 1;
    return true;
}

static bool load_json_project(const std::string& path, std::string& err) {
    std::ifstream ifs(path);
    if (!ifs) {
        err = "cannot open JSON project file: " + path;
        return false;
    }
    json root;
    try {
        ifs >> root;
    } catch (const std::exception& e) {
        err = std::string("JSON parse error: ") + e.what();
        return false;
    }
    const std::string base = parent_dir(path);
    const json* arr = nullptr;
    if (root.is_array()) {
        arr = &root;
    } else if (root.is_object()) {
        g_title = get_str_ci(root, {"title", "project", "name", "description"});
        arr = find_ci(root, {"files", "project_files", "layouts", "layers", "entries"});
    }
    if (!arr || !arr->is_array() || arr->empty()) {
        err = "JSON project has no 'files' array";
        return false;
    }
    for (size_t i = 0; i < arr->size(); ++i) {
        ProjectEntry e;
        if (!parse_one_entry((*arr)[i], base, i, e, err)) return false;
        g_entries.push_back(std::move(e));
    }
    if (g_title.empty()) g_title = basename_stem(path);
    g_backend = "JSON (nlohmann/json)";
    return true;
}

// ---------------------------------------------------------------------------
// Minimal DuckDB C API bindings resolved via dlopen/dlsym
// ---------------------------------------------------------------------------
using idx_t = uint64_t;
enum duckdb_state_e { DuckDBSuccess = 0, DuckDBError = 1 };
struct _duckdb_database { void* internal_ptr; };
struct _duckdb_connection { void* internal_ptr; };
struct _duckdb_config { void* internal_ptr; };
using duckdb_database_t = _duckdb_database*;
using duckdb_connection_t = _duckdb_connection*;
using duckdb_config_t = _duckdb_config*;

struct duckdb_result_t {
    idx_t deprecated_column_count;
    idx_t deprecated_row_count;
    idx_t deprecated_rows_changed;
    void* deprecated_columns;
    char* deprecated_error_message;
    void* internal_data;
};

struct DuckAPI {
    void* handle = nullptr;
    const char* (*library_version)() = nullptr;
    int (*create_config)(duckdb_config_t*) = nullptr;
    int (*set_config)(duckdb_config_t, const char*, const char*) = nullptr;
    void (*destroy_config)(duckdb_config_t*) = nullptr;
    int (*open_ext)(const char*, duckdb_database_t*, duckdb_config_t, char**) = nullptr;
    void (*close)(duckdb_database_t*) = nullptr;
    int (*connect)(duckdb_database_t, duckdb_connection_t*) = nullptr;
    void (*disconnect)(duckdb_connection_t*) = nullptr;
    int (*query)(duckdb_connection_t, const char*, duckdb_result_t*) = nullptr;
    void (*destroy_result)(duckdb_result_t*) = nullptr;
    const char* (*result_error)(duckdb_result_t*) = nullptr;
    idx_t (*row_count)(duckdb_result_t*) = nullptr;
    char* (*value_varchar)(duckdb_result_t*, idx_t, idx_t) = nullptr;
    void (*free_mem)(void*) = nullptr;

    bool load() {
        if (handle) return true;
        std::vector<std::string> cands;
        if (const char* ev = std::getenv("DUCKDB_LIB")) {
            if (ev[0]) cands.emplace_back(ev);
        }
        cands.emplace_back("/usr/local/opt/duckdb/lib/libduckdb.dylib");
        cands.emplace_back("/opt/homebrew/opt/duckdb/lib/libduckdb.dylib");
        cands.emplace_back("libduckdb.dylib");
        cands.emplace_back("libduckdb.so");
        for (const auto& p : cands) {
            handle = dlopen(p.c_str(), RTLD_LAZY | RTLD_LOCAL);
            if (handle) break;
        }
        if (!handle) return false;

        auto sym = [&](const char* nm) -> void* { return dlsym(handle, nm); };
        library_version = (decltype(library_version))sym("duckdb_library_version");
        create_config   = (decltype(create_config))sym("duckdb_create_config");
        set_config      = (decltype(set_config))sym("duckdb_set_config");
        destroy_config  = (decltype(destroy_config))sym("duckdb_destroy_config");
        open_ext        = (decltype(open_ext))sym("duckdb_open_ext");
        close           = (decltype(close))sym("duckdb_close");
        connect         = (decltype(connect))sym("duckdb_connect");
        disconnect      = (decltype(disconnect))sym("duckdb_disconnect");
        query           = (decltype(query))sym("duckdb_query");
        destroy_result  = (decltype(destroy_result))sym("duckdb_destroy_result");
        result_error    = (decltype(result_error))sym("duckdb_result_error");
        row_count       = (decltype(row_count))sym("duckdb_row_count");
        value_varchar   = (decltype(value_varchar))sym("duckdb_value_varchar");
        free_mem        = (decltype(free_mem))sym("duckdb_free");

        if (!create_config || !set_config || !destroy_config || !open_ext || !close ||
            !connect || !disconnect || !query || !destroy_result || !row_count ||
            !value_varchar || !free_mem) {
            dlclose(handle);
            handle = nullptr;
            return false;
        }
        return true;
    }
};

static DuckAPI g_duck;

static bool load_duckdb_via_capi(const std::string& path, std::string& err) {
    if (!g_duck.load()) return false;

    duckdb_config_t cfg = nullptr;
    if (g_duck.create_config(&cfg) == DuckDBSuccess) {
        g_duck.set_config(cfg, "access_mode", "READ_ONLY");
    }
    duckdb_database_t db = nullptr;
    char* open_err = nullptr;
    int st = g_duck.open_ext(path.c_str(), &db, cfg, &open_err);
    if (cfg) g_duck.destroy_config(&cfg);
    if (st != DuckDBSuccess || !db) {
        err = std::string("DuckDB open failed: ") + (open_err ? open_err : "unknown error");
        if (open_err) g_duck.free_mem(open_err);
        return false;
    }
    if (open_err) g_duck.free_mem(open_err);

    duckdb_connection_t conn = nullptr;
    if (g_duck.connect(db, &conn) != DuckDBSuccess || !conn) {
        g_duck.close(&db);
        err = "DuckDB connect failed";
        return false;
    }

    // Optional project_meta table
    {
        duckdb_result_t mres{};
        if (g_duck.query(conn,
                         "SELECT CAST(value AS VARCHAR) FROM project_meta "
                         "WHERE lower(key) IN ('title', 'name', 'project') LIMIT 1;",
                         &mres) == DuckDBSuccess) {
            if (g_duck.row_count(&mres) > 0) {
                char* s = g_duck.value_varchar(&mres, 0, 0);
                if (s) { g_title = s; g_duck.free_mem(s); }
            }
        }
        g_duck.destroy_result(&mres);
    }

    const char* table_queries[] = {
        "SELECT CAST(to_json(t) AS VARCHAR) FROM project_files t;",
        "SELECT CAST(to_json(t) AS VARCHAR) FROM files t;",
        "SELECT CAST(to_json(t) AS VARCHAR) FROM layouts t;"
    };
    bool ok = false;
    std::string last_qerr;
    const std::string base = parent_dir(path);
    for (const char* sql : table_queries) {
        duckdb_result_t res{};
        if (g_duck.query(conn, sql, &res) == DuckDBSuccess) {
            idx_t nr = g_duck.row_count(&res);
            for (idx_t r = 0; r < nr; ++r) {
                char* js = g_duck.value_varchar(&res, 0, r);
                if (!js) continue;
                std::string row_str(js);
                g_duck.free_mem(js);
                try {
                    json jrow = json::parse(row_str);
                    ProjectEntry e;
                    if (!parse_one_entry(jrow, base, g_entries.size(), e, err)) {
                        g_duck.destroy_result(&res);
                        g_duck.disconnect(&conn);
                        g_duck.close(&db);
                        return false;
                    }
                    g_entries.push_back(std::move(e));
                } catch (const std::exception& ex) {
                    err = std::string("DuckDB row JSON parse error: ") + ex.what();
                    g_duck.destroy_result(&res);
                    g_duck.disconnect(&conn);
                    g_duck.close(&db);
                    return false;
                }
            }
            g_duck.destroy_result(&res);
            ok = !g_entries.empty();
            if (ok) break;
        } else {
            if (g_duck.result_error) {
                const char* re = g_duck.result_error(&res);
                if (re) last_qerr = re;
            }
            g_duck.destroy_result(&res);
        }
    }

    g_duck.disconnect(&conn);
    g_duck.close(&db);
    if (!ok) {
        err = "DuckDB project has no non-empty project_files/files/layouts table" +
              (last_qerr.empty() ? "" : (": " + last_qerr));
        return false;
    }
    if (g_title.empty()) g_title = basename_stem(path);
    std::string ver = g_duck.library_version ? g_duck.library_version() : "";
    g_backend = ver.empty() ? "DuckDB C API" : ("DuckDB C API " + ver);
    return true;
}

static bool load_duckdb_via_cli(const std::string& path, std::string& err) {
    const char* bins[] = {"/usr/local/opt/duckdb/bin/duckdb", "/opt/homebrew/opt/duckdb/bin/duckdb", "duckdb"};
    std::string sq_path;
    for (char c : path) {
        if (c == '\'') sq_path += "'\\''";
        else sq_path += c;
    }
    const std::string base = parent_dir(path);
    for (const char* b : bins) {
        std::string cmd = std::string(b) + " -readonly -json '" + sq_path +
                          "' \"SELECT * FROM project_files;\" 2>/dev/null";
        FILE* fp = popen(cmd.c_str(), "r");
        if (!fp) continue;
        std::string out;
        char buf[4096];
        while (size_t n = std::fread(buf, 1, sizeof(buf), fp)) out.append(buf, n);
        int rc = pclose(fp);
        if (rc == 0 && !out.empty()) {
            try {
                json arr = json::parse(out);
                if (arr.is_array() && !arr.empty()) {
                    for (size_t i = 0; i < arr.size(); ++i) {
                        ProjectEntry e;
                        if (!parse_one_entry(arr[i], base, i, e, err)) return false;
                        g_entries.push_back(std::move(e));
                    }
                    if (g_title.empty()) g_title = basename_stem(path);
                    g_backend = "DuckDB CLI (-readonly -json)";
                    return true;
                }
            } catch (...) {}
        }
    }
    if (err.empty()) err = "cannot open DuckDB project (neither libduckdb nor duckdb CLI succeeded)";
    return false;
}

} // namespace

extern "C" {

int viewer_project_is_project_path(const char* path) {
    if (!path || !path[0]) return 0;
    std::string e = lower_ext(path);
    return (e == "json" || e == "duckdb" || e == "db") ? 1 : 0;
}

void viewer_project_clear(void) {
    g_entries.clear();
    g_title.clear();
    g_backend.clear();
}

int viewer_project_load(const char* path,
                        char* title_out, int title_len,
                        char* backend_out, int backend_len,
                        char* err_out, int err_len) {
    viewer_project_clear();
    copy_cstr("", title_out, title_len);
    copy_cstr("", backend_out, backend_len);
    copy_cstr("", err_out, err_len);
    if (!path || !path[0]) {
        copy_cstr("empty project path", err_out, err_len);
        return -1;
    }
    std::string p(path);
    std::string e = lower_ext(p);
    std::string err;
    bool ok = false;
    if (e == "json") {
        ok = load_json_project(p, err);
    } else if (e == "duckdb" || e == "db") {
        ok = load_duckdb_via_capi(p, err);
        if (!ok && g_entries.empty()) {
            std::string cli_err;
            if (load_duckdb_via_cli(p, cli_err)) {
                ok = true;
                err.clear();
            } else if (err.empty()) {
                err = cli_err;
            }
        }
    } else {
        err = "unsupported project extension: ." + e;
    }
    if (!ok || g_entries.empty()) {
        viewer_project_clear();
        copy_cstr(err.empty() ? "failed to load project" : err, err_out, err_len);
        return -1;
    }
    copy_cstr(g_title, title_out, title_len);
    copy_cstr(g_backend, backend_out, backend_len);
    return (int)g_entries.size();
}

int viewer_project_count(void) {
    return (int)g_entries.size();
}

int viewer_project_entry(int idx,
                         char* path_out, int path_len,
                         char* alias_out, int alias_len,
                         char* role_out, int role_len,
                         char* cell_out, int cell_len,
                         int* flatten_out,
                         int* visible_out,
                         double* offset_x_um_out,
                         double* offset_y_um_out) {
    if (idx < 0 || (size_t)idx >= g_entries.size()) return -1;
    const ProjectEntry& e = g_entries[(size_t)idx];
    copy_cstr(e.path, path_out, path_len);
    copy_cstr(e.alias, alias_out, alias_len);
    copy_cstr(e.role, role_out, role_len);
    copy_cstr(e.cell, cell_out, cell_len);
    if (flatten_out) *flatten_out = e.flatten;
    if (visible_out) *visible_out = e.visible;
    if (offset_x_um_out) *offset_x_um_out = e.offset_x_um;
    if (offset_y_um_out) *offset_y_um_out = e.offset_y_um;
    return 0;
}

} // extern "C"
