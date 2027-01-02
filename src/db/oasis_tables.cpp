// oasis_tables.cpp: open an OASIS file by its name tables only (no geometry decode).
//
// Reads START (unit, offset-flag), the table offsets (in START or END), and then only the
// CELLNAME table (with the standard properties S_CELL_OFFSET and S_BOUNDING_BOX attached to
// each CELLNAME), the PROPNAME table (when property names are given by reference), the
// LAYERNAME table and the file properties after START (S_TOP_CELL). A table may sit inside a
// CBLOCK; that CBLOCK alone is inflated. The cost is independent of the geometry size, so a
// strict-mode file of any size opens in milliseconds; this is what the viewer uses for its
// first frame, layer names and cell bounding boxes.
#include "layoutdb.h"
#include "ldb_guard.hpp"
#include "oasis_codec.hpp"
#include <zlib.h>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <functional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

using oasis_codec::Reader;
using oasis_codec::ParseError;

namespace {

struct LayerName { std::string name; uint64_t l_lo, l_hi, d_lo, d_hi; bool text; };
struct CellInfo {
    std::string name; uint64_t refnum = 0;
    int64_t offset = -1;                         // S_CELL_OFFSET, -1 if absent
    int bbox_flags = -1;                         // S_BOUNDING_BOX flags, -1 if absent
    int64_t x = 0, y = 0, w = 0, h = 0;
};
struct PropVal { int type; uint64_t u; int64_t i; std::string s; };

}

struct ldb_oas_info {
    std::string path, top, error;
    double unit = 0, open_ms = 0;
    int offset_flag = 0;
    uint64_t table_flag[6] = {}, table_off[6] = {};
    uint64_t file_size = 0;
    std::vector<LayerName> layers;
    std::vector<CellInfo> cells;
    std::unordered_map<uint64_t, std::string> propnames;   // refnum -> name (O(1) lookup, typically < 64 entries)
    std::unordered_map<uint64_t, std::string> propstrings; // only refs actually used by file properties!
    std::vector<std::pair<std::string, std::vector<std::string>>> fileprops;   // file properties: name, values as text
    int verified = -1;                                         // ldb_oas_info_verify result
};

namespace {

void read_interval(Reader& s, uint64_t& lo, uint64_t& hi) {
    const uint64_t inf = ~0ull;
    switch (s.uint_()) {
    case 0: lo = 0; hi = inf; break;
    case 1: lo = 0; hi = s.uint_(); break;
    case 2: lo = s.uint_(); hi = inf; break;
    case 3: lo = hi = s.uint_(); break;
    case 4: lo = s.uint_(); hi = s.uint_(); break;
    default: s.fail("invalid interval type");
    }
}

// PROPERTY record body (after the record id). Returns the name ("" when given by an unknown
// reference) and the values. Keeps the modal name/values for record 29.
// When `wanted_ps` is non-null, unresolved PROPSTRING references (types 13..15) are recorded in it
// instead of requiring the whole PROPSTRING table (tens of millions of strings in a data lake) up front.
struct PropModal { std::string name; std::vector<PropVal> vals; };
void read_property(Reader& s, ldb_oas_info* I, PropModal& m, std::unordered_set<uint64_t>* wanted_ps = nullptr) {
    uint8_t info = s.u8();
    if (info & 0x04) {
        if (info & 0x02) {
            uint64_t r = s.uint_();
            auto it = I->propnames.find(r);
            m.name = (it != I->propnames.end()) ? it->second : std::string();
        } else m.name = s.str();
    }
    if (!(info & 0x08)) {
        uint64_t count = info >> 4; if (count == 15) count = s.uint_();
        m.vals.clear();
        for (uint64_t i = 0; i < count; ++i) {
            PropVal v{}; v.type = (int)s.uint_();
            if (v.type <= 7) (void)s.real_of((uint64_t)v.type);
            else if (v.type == 8) v.u = s.uint_();
            else if (v.type == 9) v.i = s.sint();
            else if (v.type <= 12) v.s = s.str();
            else if (v.type <= 15) {                         // PROPSTRING reference
                v.u = s.uint_();
                auto it = I->propstrings.find(v.u);
                if (it != I->propstrings.end()) v.s = it->second;
                else if (wanted_ps) wanted_ps->insert(v.u);
            }
            else s.fail("invalid property value type");
            m.vals.push_back(std::move(v));
        }
    } else if (wanted_ps) {
        for (const auto& v : m.vals)
            if (v.type >= 13 && v.type <= 15 && I->propstrings.find(v.u) == I->propstrings.end())
                wanted_ps->insert(v.u);
    }
}

int64_t as_int(const PropVal& v) { return v.type == 9 ? v.i : (int64_t)v.u; }

// Raw DEFLATE of any size (zlib counts are 32 bits: fed in pieces).
bool inflate_all(const uint8_t* in, uint64_t clen, uint8_t* out, uint64_t ulen) {
    z_stream zs{};
    if (inflateInit2(&zs, -15) != Z_OK) return false;
    uint64_t ip = 0, op = 0;
    int rc = Z_OK;
    while (rc != Z_STREAM_END) {
        if (zs.avail_in == 0 && ip < clen) { const uint64_t k = std::min<uint64_t>(clen - ip, 1u << 30); zs.next_in = const_cast<uint8_t*>(in + ip); zs.avail_in = (uInt)k; ip += k; }
        if (zs.avail_out == 0 && op < ulen) { const uint64_t k = std::min<uint64_t>(ulen - op, 1u << 30); zs.next_out = out + op; zs.avail_out = (uInt)k; op += k; }
        rc = inflate(&zs, Z_NO_FLUSH);
        if (rc != Z_OK && rc != Z_STREAM_END) break;
        if (rc == Z_OK && zs.avail_in == 0 && ip >= clen && zs.avail_out == 0 && op >= ulen) break;
    }
    const bool ok = rc == Z_STREAM_END && zs.total_out == ulen;
    inflateEnd(&zs);
    return ok;
}

// First byte of the data in the CBLOCK whose header ends at in (clen compressed bytes); -1 on error.
int cblock_first_byte(const uint8_t* in, uint64_t clen) {
    z_stream zs{};
    if (inflateInit2(&zs, -15) != Z_OK) return -1;
    uint8_t one = 0;
    zs.next_in = const_cast<uint8_t*>(in); zs.avail_in = (uInt)std::min<uint64_t>(clen, 1u << 20);
    zs.next_out = &one; zs.avail_out = 1;
    const int rc = inflate(&zs, Z_NO_FLUSH);
    const bool got = zs.avail_out == 0 && (rc == Z_OK || rc == Z_STREAM_END);
    inflateEnd(&zs);
    return got ? (int)one : -1;
}

// The records of the name table at file offset off. rec(s, id) reads one record after its id byte
// and returns false at a record that does not belong to the table. The table is in the file itself
// or in one or more consecutive CBLOCKs (a writer cuts a table of several GiB into CBLOCKs): a
// following CBLOCK is read only if its first record is of the table (mine(id)).
template <class Mine, class Rec>
bool for_table(const uint8_t* data, uint64_t size, uint64_t off, const char* what, Mine mine, Rec rec) {
    if (off >= size) return false;
    if (data[off] != 34) {
        Reader s(data + off, size - off, what);
        while (!s.eof()) { const uint8_t id = s.u8(); if (id == 0) continue; if (!rec(s, id)) break; }
        return true;
    }
    std::vector<uint8_t> buf;
    bool first = true;
    while (off < size && data[off] == 34) {
        Reader h(data + off + 1, size - off - 1, "table CBLOCK");
        const uint64_t comp_type = h.uint_(), ulen = h.uint_(), clen = h.uint_();
        if (comp_type != 0) return !first;
        h.need(clen);
        if (!oasis_codec::cblock_sizes_ok(ulen, clen)) return !first;
        const uint8_t* in = h.p + h.off;
        if (!first) { const int id = cblock_first_byte(in, clen); if (id < 0 || !mine((uint8_t)id)) break; }
        buf.resize((size_t)ulen);
        if (!inflate_all(in, clen, buf.data(), ulen)) return !first;
        Reader s(buf.data(), buf.size(), what);
        bool more = true;
        while (more && !s.eof()) { const uint8_t id = s.u8(); if (id == 0) continue; more = rec(s, id); }
        if (!more) break;
        off += 1 + h.off + clen;
        first = false;
    }
    return true;
}

void parse_propname_table(ldb_oas_info* I, const uint8_t* data, uint64_t size) {
    if (!I->table_off[2]) return;
    uint64_t implicit = 0;
    for_table(data, size, I->table_off[2], "PROPNAME table", [](uint8_t id) { return id == 7 || id == 8; }, [&](Reader& s, uint8_t id) {
        if (id == 7) { std::string nm = s.str(); I->propnames[implicit++] = std::move(nm); }
        else if (id == 8) { std::string nm = s.str(); I->propnames[s.uint_()] = std::move(nm); }
        else return false;
        return true;
    });
}

// Resolve only the PROPSTRING reference IDs actually requested in `wanted` (stopping immediately
// once all wanted IDs are resolved, so a multi-GB PROPSTRING table with file properties in the
// first CBLOCK inflates only one CBLOCK instead of hundreds).
void parse_propstring_table_selective(ldb_oas_info* I, const uint8_t* data, uint64_t size,
                                      std::unordered_set<uint64_t>& wanted) {
    if (!I->table_off[3] || wanted.empty()) return;
    uint64_t implicit = 0;
    for_table(data, size, I->table_off[3], "PROPSTRING table", [](uint8_t id) { return id == 9 || id == 10; }, [&](Reader& s, uint8_t id) {
        if (id == 9) {
            const uint64_t ref = implicit++;
            auto it = wanted.find(ref);
            if (it != wanted.end()) {
                I->propstrings[ref] = s.str();
                wanted.erase(it);
                if (wanted.empty()) return false;
            } else {
                s.skip_str();
            }
        } else if (id == 10) {
            const size_t at = s.off;
            s.skip_str();
            const uint64_t ref = s.uint_();
            auto it = wanted.find(ref);
            if (it != wanted.end()) {
                const size_t end = s.off;
                s.off = at;
                I->propstrings[ref] = s.str();
                s.off = end;
                wanted.erase(it);
                if (wanted.empty()) return false;
            }
        } else return false;
        return true;
    });
}

void parse_cellname_table(ldb_oas_info* I, const uint8_t* data, uint64_t size) {
    if (!I->table_off[0]) return;
    uint64_t implicit = 0;
    PropModal pm;
    auto apply = [&](CellInfo& c) {
        if (pm.name == "S_CELL_OFFSET" && pm.vals.size() >= 1) c.offset = as_int(pm.vals[0]);
        else if (pm.name == "S_BOUNDING_BOX" && pm.vals.size() >= 5) {
            c.bbox_flags = (int)as_int(pm.vals[0]);
            c.x = as_int(pm.vals[1]); c.y = as_int(pm.vals[2]);
            c.w = as_int(pm.vals[3]); c.h = as_int(pm.vals[4]);
        }
    };
    const bool ok = for_table(data, size, I->table_off[0], "CELLNAME table", [](uint8_t id) { return id == 3 || id == 4 || id == 28 || id == 29; }, [&](Reader& s, uint8_t id) {
        if (id == 3) { CellInfo c; c.name = s.str(); c.refnum = implicit++; I->cells.push_back(c); }
        else if (id == 4) { CellInfo c; c.name = s.str(); c.refnum = s.uint_(); I->cells.push_back(c); }
        else if (id == 28) { read_property(s, I, pm); if (!I->cells.empty()) apply(I->cells.back()); }
        else if (id == 29) { if (!I->cells.empty()) apply(I->cells.back()); }
        else return false;
        return true;
    });
    if (!ok) I->error = "cannot read CELLNAME table";
}

void parse_layername_table(ldb_oas_info* I, const uint8_t* data, uint64_t size) {
    if (!I->table_off[4]) return;
    PropModal pm;
    for_table(data, size, I->table_off[4], "LAYERNAME table", [](uint8_t id) { return id == 11 || id == 12 || id == 28 || id == 29; }, [&](Reader& s, uint8_t id) {
        if (id == 11 || id == 12) {
            LayerName l; l.name = s.str(); l.text = (id == 12);
            read_interval(s, l.l_lo, l.l_hi); read_interval(s, l.d_lo, l.d_hi);
            I->layers.push_back(l);
        } else if (id == 28) read_property(s, I, pm);        // properties of a LAYERNAME: ignored
        else if (id == 29) {}
        else return false;
        return true;
    });
}

} // namespace

extern "C" {

ldb_oas_info_t* ldb_oas_info_open(const char* path, char* errbuf, size_t errbuf_sz) { LDB_API_TRY
    auto t0 = std::chrono::steady_clock::now();
    auto fail = [&](const std::string& m) -> ldb_oas_info_t* {
        if (errbuf && errbuf_sz) snprintf(errbuf, errbuf_sz, "%s", m.c_str());
        return nullptr;
    };
    int fd = ::open(path, O_RDONLY);
    if (fd < 0) return fail(std::string("cannot open ") + path);
    struct stat st; fstat(fd, &st);
    const uint64_t size = (uint64_t)st.st_size;
    if (size < 13 + 256) { ::close(fd); return fail("file too small for OASIS"); }
    void* map = ::mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
    ::close(fd);
    if (map == MAP_FAILED) return fail("mmap failed");
    const uint8_t* data = (const uint8_t*)map;
    ldb_oas_info* I = new ldb_oas_info;
    I->path = path; I->file_size = size;
    try {
        const size_t magic = oasis_codec::magic_length(data, size);
        if (!magic) throw ParseError{ "not an OASIS file (bad magic)" };
        Reader s(data + magic, size - magic, "START");
        if (s.u8() != 1) throw ParseError{ "first record is not START" };
        s.skip_str();
        I->unit = s.real();
        I->offset_flag = (int)s.uint_();
        if (I->offset_flag == 0) for (int i = 0; i < 6; ++i) { I->table_flag[i] = s.uint_(); I->table_off[i] = s.uint_(); }
        if (I->offset_flag != 0) {
            Reader e(data + size - 256, 256, "END");
            if (e.u8() != 2) throw ParseError{ "last 256 bytes are not an END record (table offsets in END expected)" };
            for (int i = 0; i < 6; ++i) { I->table_flag[i] = e.uint_(); I->table_off[i] = e.uint_(); }
        }
        // PROPNAME table is tiny; parse it up front so file property names resolve in O(1).
        // PROPSTRING table can be tens of millions of entries in a data lake: scan file properties
        // first and resolve only the PROPSTRING references they actually touch.
        parse_propname_table(I, data, size);
        PropModal pm;
        uint64_t next_pn = 0, next_ps = 0;
        std::vector<PropModal> raw_fprops;
        std::unordered_set<uint64_t> wanted_ps;
        // returns false at the first record that is not a property (or PAD)
        std::function<bool(Reader&)> props = [&](Reader& r) -> bool {
            while (!r.eof()) {
                uint8_t id = r.p[r.off];
                if (id == 0) { r.off++; continue; }
                if (id == 34) {                                  // CBLOCK: inflate, continue inside
                    r.off++;
                    uint64_t comp_type = r.uint_(), ulen = r.uint_(), clen = r.uint_();
                    if (comp_type != 0 || ulen > (256ull << 20)) return false;
                    r.need(clen);
                    if (!oasis_codec::cblock_sizes_ok(ulen, clen)) return false;
                    std::vector<uint8_t> buf((size_t)ulen);
                    z_stream zs{};
                    if (inflateInit2(&zs, -15) != Z_OK) return false;
                    zs.next_in = const_cast<uint8_t*>(r.p + r.off); zs.avail_in = (uInt)clen;
                    zs.next_out = buf.data(); zs.avail_out = (uInt)ulen;
                    int rc = inflate(&zs, Z_FINISH);
                    inflateEnd(&zs);
                    if (rc != Z_STREAM_END) return false;
                    r.off += clen;
                    Reader in(buf.data(), buf.size(), "CBLOCK");
                    if (!props(in)) return false;
                    continue;
                }
                if (id >= 7 && id <= 10) {                       // PROPNAME / PROPSTRING given inline
                    r.off++;
                    std::string nm = r.str();
                    auto& tab = id <= 8 ? I->propnames : I->propstrings;
                    uint64_t& next = id <= 8 ? next_pn : next_ps;
                    uint64_t ref = (id == 8 || id == 10) ? r.uint_() : next++;
                    tab[ref] = std::move(nm);
                    if (id >= 9) wanted_ps.erase(ref);
                    continue;
                }
                if (id != 28 && id != 29) return false;
                r.off++;
                if (id == 28) read_property(r, I, pm, &wanted_ps);
                raw_fprops.push_back(pm);
            }
            return true;
        };
        props(s);
        if (!wanted_ps.empty()) parse_propstring_table_selective(I, data, size, wanted_ps);
        for (auto& fp : raw_fprops) {
            for (auto& v : fp.vals) {
                if (v.type >= 13 && v.type <= 15 && v.s.empty()) {
                    auto it = I->propstrings.find(v.u);
                    if (it != I->propstrings.end()) v.s = it->second;
                }
            }
            if (fp.name == "S_TOP_CELL" && I->top.empty() && !fp.vals.empty() && fp.vals[0].type >= 10 && fp.vals[0].type <= 15)
                I->top = fp.vals[0].s;
            std::vector<std::string> vs;
            vs.reserve(fp.vals.size());
            for (auto& v : fp.vals) {
                if (v.type == 8) vs.push_back(std::to_string(v.u));
                else if (v.type == 9) vs.push_back(std::to_string(v.i));
                else if (v.type >= 10) vs.push_back(std::move(v.s));
                else vs.push_back("");
            }
            I->fileprops.push_back({ std::move(fp.name), std::move(vs) });
        }
        parse_cellname_table(I, data, size);
        parse_layername_table(I, data, size);
        if (I->top.empty() && I->cells.size() == 1) I->top = I->cells[0].name;
    } catch (const ParseError& e) {
        ::munmap(map, size);
        std::string m = e.msg;
        delete I;
        return fail(m);
    }
    // --- verify S_CELL_OFFSET: each must point at a CELL record with the right reference ---
    int ok = 1;
    for (auto& c : I->cells) {
        if (c.offset < 0) continue;
        if ((uint64_t)c.offset >= size) { ok = 0; break; }
        const uint8_t id = data[c.offset];
        Reader r(data + c.offset + 1, size - c.offset - 1, "CELL");
        if (id == 13) { if (r.uint_() != c.refnum) { ok = 0; break; } }
        else if (id == 14) { if (r.str() != c.name) { ok = 0; break; } }
        else { ok = 0; break; }
    }
    I->verified = ok;
    ::munmap(map, size);
    I->open_ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return I;
 LDB_API_CATCH_EB(nullptr, errbuf, errbuf_sz) }

void ldb_oas_info_close(ldb_oas_info_t* I) { LDB_API_TRY delete I;  LDB_API_CATCH_VOID }

int ldb_oas_info_strict(const ldb_oas_info_t* I) { LDB_API_TRY
    if (!I) return 0;
    return (I->table_off[0] != 0 && I->table_flag[0] == 1) ? 1 : 0;
 LDB_API_CATCH(0) }
int ldb_oas_info_offsets_ok(const ldb_oas_info_t* I) { LDB_API_TRY return I ? I->verified : 0;  LDB_API_CATCH(0) }
double ldb_oas_info_unit(const ldb_oas_info_t* I) { LDB_API_TRY return I ? I->unit : 0.0;  LDB_API_CATCH(0.0) }
double ldb_oas_info_open_ms(const ldb_oas_info_t* I) { LDB_API_TRY return I ? I->open_ms : 0.0;  LDB_API_CATCH(0.0) }

static void copy_name(const std::string& s, char* out, int len) {
    if (!out || len <= 0) return;
    size_t k = std::min<size_t>(s.size(), (size_t)len - 1);
    memcpy(out, s.data(), k); out[k] = '\0';
}

int ldb_oas_info_top(const ldb_oas_info_t* I, char* name, int len) { LDB_API_TRY
    if (!I || I->top.empty()) return 0;
    copy_name(I->top, name, len); return 1;
 LDB_API_CATCH(-1) }

int ldb_oas_info_n_layernames(const ldb_oas_info_t* I) { LDB_API_TRY return I ? (int)I->layers.size() : 0;  LDB_API_CATCH(0) }

int ldb_oas_info_layername(const ldb_oas_info_t* I, int i, int64_t* l_lo, int64_t* l_hi,
                           int64_t* d_lo, int64_t* d_hi, int* is_text, char* name, int len) { LDB_API_TRY
    if (!I || i < 0 || i >= (int)I->layers.size()) return 0;
    const LayerName& l = I->layers[(size_t)i];
    *l_lo = (int64_t)l.l_lo; *l_hi = l.l_hi == ~0ull ? -1 : (int64_t)l.l_hi;
    *d_lo = (int64_t)l.d_lo; *d_hi = l.d_hi == ~0ull ? -1 : (int64_t)l.d_hi;
    *is_text = l.text ? 1 : 0;
    copy_name(l.name, name, len); return 1;
 LDB_API_CATCH(-1) }

int ldb_oas_info_layer_name(const ldb_oas_info_t* I, int layer, int datatype, char* name, int len) { LDB_API_TRY
    if (!I) return 0;
    for (const LayerName& l : I->layers) {
        if (l.text) continue;
        if ((uint64_t)layer < l.l_lo || (uint64_t)layer > l.l_hi) continue;
        if ((uint64_t)datatype < l.d_lo || (uint64_t)datatype > l.d_hi) continue;
        copy_name(l.name, name, len); return 1;
    }
    return 0;
 LDB_API_CATCH(-1) }

int ldb_oas_info_n_cells(const ldb_oas_info_t* I) { LDB_API_TRY return I ? (int)I->cells.size() : 0;  LDB_API_CATCH(0) }

int ldb_oas_info_cell(const ldb_oas_info_t* I, int i, char* name, int len, int64_t* offset,
                      int* bbox_flags, int64_t* bbox) { LDB_API_TRY
    if (!I || i < 0 || i >= (int)I->cells.size()) return 0;
    const CellInfo& c = I->cells[(size_t)i];
    copy_name(c.name, name, len);
    *offset = c.offset; *bbox_flags = c.bbox_flags;
    bbox[0] = c.x; bbox[1] = c.y; bbox[2] = c.x + c.w; bbox[3] = c.y + c.h;
    return 1;
 LDB_API_CATCH(-1) }

} // extern "C"

int ldb_oas_info_n_fileprops(const ldb_oas_info_t* I) { LDB_API_TRY return I ? (int)I->fileprops.size() : 0; LDB_API_CATCH(0) }

int ldb_oas_info_fileprop(const ldb_oas_info_t* I, int i, char* name, int len, char* values, int vlen) {
    LDB_API_TRY
    if (!I || i < 0 || i >= (int)I->fileprops.size()) return -1;
    const auto& fp = I->fileprops[(size_t)i];
    if (name && len > 0) snprintf(name, (size_t)len, "%s", fp.first.c_str());
    std::string v;
    for (size_t k = 0; k < fp.second.size(); ++k) { if (k) v += '\t'; v += fp.second[k]; }
    if (values && vlen > 0) snprintf(values, (size_t)vlen, "%s", v.c_str());
    return (int)fp.second.size();
    LDB_API_CATCH(-1)
}
