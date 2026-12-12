// File   : dxf_model.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Lossless model of an ASCII DXF file for the DXF <-> OASIS data lake
//          (db_dxf2oasis / db_oasis2dxf, schema in dxf_oasis_schema.hpp).
//
// The file is tokenised into (group code, value) pairs that keep their exact byte ranges, then
// structured into top-level items (sections, loose pairs such as 999 comments and EOF), the
// records of the BLOCKS section (BLOCK record, entities, ENDBLK record) and the entities of the
// ENTITIES section. An entity is its record plus the records that belong to it (POLYLINE ->
// VERTEX... SEQEND, INSERT -> ATTRIB... SEQEND). Every structure is a range of pairs and the
// ranges tile the file, so concatenating their bytes gives back the file byte for byte (any
// code-line formatting, CR/LF mix, comments, BOM, trailing bytes).
#pragma once
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace dxfm {

struct Pair {
    int code = 0;
    size_t off = 0;        // byte offset of the code line; the pair ends where the next begins
    std::string val;       // value line without its line terminator ("\n" or "\r\n")
};

struct Entity {
    size_t lo = 0, hi = 0;   // pair range [lo, hi)
    std::string type;        // trimmed value of the leading (0, TYPE) pair
    bool paper = false;      // group 67 = 1 in the entity's own record
};

struct Block {
    size_t hlo = 0, hhi = 0;     // BLOCK record
    size_t elo = 0, ehi = 0;     // ENDBLK record (empty range when missing)
    std::string name;            // group 2 (else 3)
    double bx = 0, by = 0;       // base point (10, 20)
    std::vector<Entity> ents;
};

struct Section {
    size_t lo = 0, hi = 0;       // whole section, pair range
    std::string name;            // group 2 of the SECTION record
    enum Kind { GENERIC, BLOCKS, ENTITIES } kind = GENERIC;
    size_t head_hi = 0;          // SECTION record = [lo, head_hi)
    size_t foot_lo = 0;          // ENDSEC record = [foot_lo, hi) (empty when missing)
    std::vector<Block> blocks;   // kind BLOCKS
    std::vector<Entity> ents;    // kind ENTITIES
};

struct Item {
    enum Kind { RAW, SECTION } kind = RAW;
    size_t lo = 0, hi = 0;       // pair range
    int sec = -1;                // index into File::secs (kind SECTION)
};

struct File {
    std::string bytes;           // the whole file
    std::vector<Pair> p;
    size_t end = 0;              // byte offset after the last complete pair (tail starts here)
    std::vector<Item> items;
    std::vector<Section> secs;
    bool binary = false;

    size_t off(size_t i) const { return i < p.size() ? p[i].off : end; }
    std::string slice(size_t lo, size_t hi) const { return lo >= hi ? std::string() : bytes.substr(off(lo), off(hi) - off(lo)); }
    std::string tail() const { return bytes.substr(end); }
    // (code, value) pairs of [lo, hi), values with surrounding blanks kept
    std::vector<std::pair<int, std::string>> pairs(size_t lo, size_t hi) const;
};

// Read and structure an ASCII DXF. false (err set) for unreadable files, binary DXF, or a
// group-code line that is not an integer.
bool load(const std::string& path, File& F, std::string& err);
bool load_bytes(std::string bytes, File& F, std::string& err);

std::string trim(const std::string& s);

}  // namespace dxfm
