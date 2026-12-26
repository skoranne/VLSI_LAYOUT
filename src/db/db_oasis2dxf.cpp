// File   : db_oasis2dxf.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: DXF data lake (db_dxf2oasis, DXF_OASIS_SCHEMA.md) -> DXF, byte for byte. The DXF is
//          rebuilt from the properties: DXF_ITEM (file order of sections and loose pairs),
//          DXF_BLOCK (BLOCK / ENDBLK records per cell) and DXF_ENT (every entity, on the element
//          that draws it); the drawing and region geometry are views and are not read.
//
//   db_oasis2dxf in.oas out.dxf [--stats]
// Exit status: 0 ok, 1 missing pieces (an entity or block lost by an OASIS tool), 2 failure.
#include "dxf_oasis_schema.hpp"
#include "layoutdb.h"
#include "layoutdb_internal.hpp"
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace {
uint64_t Uv(const std::string& s) { return (uint64_t)std::strtoull(s.c_str(), nullptr, 10); }
}

int main(int argc, char** argv) {
    std::vector<std::string> pos;
    bool stats = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--stats") stats = true;
        else pos.push_back(a);
    }
    if (pos.size() != 2) { std::fprintf(stderr, "usage: db_oasis2dxf in.oas out.dxf [--stats]\n"); return 2; }
    char eb[512] = {0};
    ldb_open_opts_t o;
    std::memset(&o, 0, sizeof o);
    o.flags = LDB_OPEN_PROPERTY;   // the geometry is a view: properties only
    ldb_file_t* fh = ldb_open_opts(pos[0].c_str(), &o, eb, sizeof eb);
    if (!fh) { std::fprintf(stderr, "ERROR cannot open %s: %s\n", pos[0].c_str(), eb); return 2; }
    LdbFile* f = (LdbFile*)fh;
    for (auto& p : f->file_properties) dos::join_continuations(p.values);
    for (auto& c : f->cells) {
        for (auto& p : c.properties) dos::join_continuations(p.values);
        for (auto& in : c.instances) if (!in.info().propv.empty()) for (auto& pv : in.edit().propv) dos::join_continuations(pv.second);
    }
    int missing = 0;
    auto bad = [&](const std::string& s) { if (missing < 20) std::fprintf(stderr, "ERROR %s\n", s.c_str()); ++missing; };

    // ---- file properties
    bool schema = false;
    uint64_t want_items = 0, want_ents = 0, want_blocks = 0;
    std::map<uint64_t, std::vector<std::string>> items;
    std::string tail;
    for (auto& p : f->file_properties) {
        if (p.name == dxos::P_GLOBAL && !p.values.empty()) {
            schema = true;
            if (Uv(p.values[0]) > (uint64_t)dxos::kSchemaVersion)
                std::fprintf(stderr, "WARNING schema %s is newer than this reader (%d)\n", p.values[0].c_str(), dxos::kSchemaVersion);
            if (p.values.size() >= 9) { want_items = Uv(p.values[6]); want_ents = Uv(p.values[7]); want_blocks = Uv(p.values[8]); }
        } else if (p.name == dxos::P_ITEM && p.values.size() >= 3) {
            items[Uv(p.values[0])] = std::vector<std::string>(p.values.begin() + 1, p.values.end());
        } else if (p.name == dxos::P_TAIL && !p.values.empty()) {
            tail = p.values[0].substr(1);
        }
    }
    if (!schema) { std::fprintf(stderr, "ERROR %s is not a DXF data lake (no %s file property)\n", pos[0].c_str(), dxos::P_GLOBAL); return 2; }
    if (items.size() != want_items) bad("DXF_ITEM: " + std::to_string(items.size()) + " of " + std::to_string(want_items) + " items");

    // ---- blocks and entities from the cells
    std::map<std::pair<uint64_t, uint64_t>, std::pair<std::string, std::string>> blocks;   // (item, block#) -> BLOCK, ENDBLK
    std::map<std::tuple<uint64_t, uint64_t, uint64_t>, std::string> ents;                // (item, block#, entity#) -> bytes
    auto take_ent = [&](const std::vector<std::string>& v, const std::string& cell) {
        if (v.size() < 4) { bad("short DXF_ENT in cell " + cell); return; }
        auto k = std::make_tuple(Uv(v[0]), Uv(v[1]), Uv(v[2]));
        auto r = ents.emplace(k, v[3]);   // an element with a repetition repeats its properties
        if (!r.second && r.first->second != v[3]) bad("conflicting DXF_ENT in cell " + cell);
    };
    for (auto& c : f->cells) {
        for (auto& p : c.properties) {
            if (p.name == dxos::P_BLOCK && p.values.size() >= 4) {
                if (!blocks.emplace(std::make_pair(Uv(p.values[0]), Uv(p.values[1])), std::make_pair(p.values[2], p.values[3])).second)
                    bad("duplicate DXF_BLOCK in cell " + c.name);
            } else if (p.name == dxos::P_ENT) {
                take_ent(p.values, c.name);
            }
        }
        for (auto& in : c.instances)
            for (auto& pv : in.info().propv)
                if (pv.first == dxos::P_ENT) take_ent(pv.second, c.name);
    }
    if (ents.size() != want_ents) bad("DXF_ENT: " + std::to_string(ents.size()) + " of " + std::to_string(want_ents) + " entities");
    if (blocks.size() != want_blocks) bad("DXF_BLOCK: " + std::to_string(blocks.size()) + " of " + std::to_string(want_blocks) + " blocks");

    // ---- DXF
    FILE* out = std::fopen(pos[1].c_str(), "wb");
    if (!out) { std::fprintf(stderr, "ERROR cannot write %s\n", pos[1].c_str()); return 2; }
    auto put = [&](const std::string& s) { std::fwrite(s.data(), 1, s.size(), out); };
    auto ents_of = [&](uint64_t it, uint64_t b, uint64_t n) {
        auto lo = ents.lower_bound(std::make_tuple(it, b, (uint64_t)0));
        uint64_t k = 0;
        for (; lo != ents.end() && std::get<0>(lo->first) == it && std::get<1>(lo->first) == b; ++lo) {
            uint64_t idx = std::get<2>(lo->first);
            if (idx != k) bad("item " + std::to_string(it) + " block " + std::to_string(b) + ": entities " + std::to_string(k) + ".." +
                              std::to_string(idx - 1) + " missing");
            put(lo->second);
            k = idx + 1;
        }
        if (n != (uint64_t)-1 && k != n) bad("item " + std::to_string(it) + " block " + std::to_string(b) + ": " + std::to_string(k) + " of " + std::to_string(n) + " entities");
    };
    uint64_t nb = 0, ne = ents.size();
    for (auto& kv : items) {
        const std::vector<std::string>& v = kv.second;
        const std::string& kind = v[0];
        if (kind == "RAW") put(v[1]);
        else if (kind == "SECTION" && v.size() >= 3) put(v[2]);
        else if ((kind == "BLOCKS" || kind == "ENTITIES") && v.size() >= 5) {
            uint64_t n = Uv(v[4]);
            put(v[2]);
            if (kind == "ENTITIES") ents_of(kv.first, 0, n);
            else
                for (uint64_t b = 0; b < n; ++b) {
                    auto it = blocks.find({kv.first, b});
                    if (it == blocks.end()) { bad("item " + std::to_string(kv.first) + ": block " + std::to_string(b) + " missing"); continue; }
                    put(it->second.first);
                    ents_of(kv.first, b, (uint64_t)-1);
                    put(it->second.second);
                    ++nb;
                }
            put(v[3]);
        } else bad("unknown DXF_ITEM kind " + kind);
    }
    put(tail);
    std::fclose(out);
    if (stats) std::printf("OASIS2DXF %s -> %s items=%zu blocks=%llu entities=%llu missing=%d\n", pos[0].c_str(), pos[1].c_str(),
                           items.size(), (unsigned long long)nb, (unsigned long long)ne, missing);
    ldb_close(fh);
    return missing ? 1 : 0;
}
