#pragma once
// Resource limits and the C API exception barrier of the layout DB.
//
// * Every extern "C" entry point wraps its body in LDB_API_TRY ... LDB_API_CATCH(...), so no
//   C++ exception (std::bad_alloc, std::length_error, a ParseError that escaped, a limit error)
//   can cross into C/Fortran/Julia, where it would call std::terminate. The failure value is
//   returned, the message goes to errbuf (when the function has one) and to the thread-local
//   last error (ldb_last_error()).
// * Limits (environment variables, read once per call site):
//     LDB_MAX_DEPTH   hierarchy depth of every recursive walk (default 1000)
//     LDB_MAX_SHAPES  shapes one OASIS/GDSII load may create, repetitions expanded
//                     (default: half the physical memory / 48 bytes per box, at least 1e8)
//   A walk or load that exceeds a limit stops with LdbLimitError and a clean error message.
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <new>
#include <stdexcept>
#include <string>
#include <unistd.h>

struct LdbLimitError : std::runtime_error {
    explicit LdbLimitError(const std::string& m) : std::runtime_error(m) {}
};

namespace ldb_limits {

inline uint64_t env_u64(const char* name, uint64_t def) {
    const char* v = std::getenv(name);
    if (!v || !*v) return def;
    char* end = nullptr;
    unsigned long long x = std::strtoull(v, &end, 10);
    return (end && end != v && x > 0) ? (uint64_t)x : def;
}

inline int max_depth() { return (int)env_u64("LDB_MAX_DEPTH", 1000); }

inline uint64_t max_shapes() {
    uint64_t def = 100000000ull;
    long pages = sysconf(_SC_PHYS_PAGES), psz = sysconf(_SC_PAGESIZE);
    if (pages > 0 && psz > 0) {
        const uint64_t half = (uint64_t)pages / 2 * (uint64_t)psz;
        if (half / 48 > def) def = half / 48;
    }
    return env_u64("LDB_MAX_SHAPES", def);
}

// Flat-expansion budget (LDB_MAX_FLAT): the largest number of flat placements + shapes a flat
// walk may produce. 0 (the default) = unlimited: flat streaming of 1e10+ shapes is a real use.
// The estimate is computed in O(cells + instances) before the walk (ldb_check_flat_work), so a
// few-hundred-byte DAG that flattens to 2^40 shapes is rejected at once when a budget is set.
inline uint64_t max_flat() {
    const char* v = std::getenv("LDB_MAX_FLAT");
    if (!v || !*v) return 0;
    return std::strtoull(v, nullptr, 10);
}

// Throws LdbLimitError when a recursive walk is `depth` levels deep and the cap is reached.
inline void check_depth(size_t depth, const char* who, const std::string& cell) {
    static const int cap = max_depth();
    if (depth >= (size_t)cap)
        throw LdbLimitError(std::string(who) + ": hierarchy deeper than " + std::to_string(cap) +
                            " levels at cell '" + cell + "' (cycle or bomb; raise LDB_MAX_DEPTH)");
}

}  // namespace ldb_limits

// Thread-local last error of the C API (layoutdb.cpp); ldb_last_error() returns it.
void ldb_set_last_error(const char* msg);

// Classify the in-flight exception (call only inside a catch block); fills errbuf/last error.
inline void ldb_capi_fail(const char* fn, char* eb, size_t ebn) noexcept {
    char msg[512];
    try { throw; }
    catch (const std::bad_alloc&) { snprintf(msg, sizeof msg, "%s: out of memory", fn); }
    catch (const std::exception& e) { snprintf(msg, sizeof msg, "%s: %s", fn, e.what()); }
    catch (...) { snprintf(msg, sizeof msg, "%s: unknown C++ exception", fn); }
    ldb_set_last_error(msg);
    if (eb && ebn) snprintf(eb, ebn, "%s", msg);
}

#define LDB_API_TRY try {
#define LDB_API_CATCH(ret) } catch (...) { ldb_capi_fail(__func__, nullptr, 0); return ret; }
#define LDB_API_CATCH_EB(ret, eb, ebn) } catch (...) { ldb_capi_fail(__func__, (eb), (ebn) > 0 ? (size_t)(ebn) : 0); return ret; }
#define LDB_API_CATCH_VOID } catch (...) { ldb_capi_fail(__func__, nullptr, 0); }
