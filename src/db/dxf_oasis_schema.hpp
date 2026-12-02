// File   : dxf_oasis_schema.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Property names and layout of the DXF data lake in OASIS (db_dxf2oasis /
//          db_oasis2dxf). The full description is DXF_OASIS_SCHEMA.md.
#pragma once
#include "def_oasis_schema.hpp"   // dos::split_long / dos::join_continuations (8000-byte strings)
#include <string>

namespace dxos {

constexpr int kSchemaVersion = 1;
constexpr const char* kWriter = "db_dxf2oasis";
constexpr const char* kWriterVersion = "1.0";

// file properties
constexpr const char* P_GLOBAL = "DXF2OASIS";      // [schema, writer, version, unit_um, dbu_um, tol_dbu, #items, #entities, #blocks]
constexpr const char* P_ITEM = "DXF_ITEM";         // [i, "RAW", bytes] | [i, "SECTION", name, bytes]
                                                   // | [i, "BLOCKS"|"ENTITIES", name, head bytes, foot bytes, #blocks|#entities]
constexpr const char* P_TAIL = "DXF_TAIL";         // [bytes after the last complete pair]
constexpr const char* P_LAYERS = "DXF_LAYERMAP";   // [text: "name\tregionL regionD\tdrawingL" per line]
// cell properties
constexpr const char* P_BLOCK = "DXF_BLOCK";       // [item, block#, BLOCK record bytes, ENDBLK record bytes]
constexpr const char* P_SYNTH = "DXF_SYNTHETIC";   // [role]: cell made for ENTITIES (no BLOCK of that name)
// element / placement property: the entity, verbatim
constexpr const char* P_ENT = "DXF_ENT";           // [item, block# (0 in ENTITIES), entity#, bytes]

// drawing-view datatypes on the per-DXF-layer drawing layer (kDrawBase + index)
constexpr int kDrawBase = 10000;
constexpr int DT_OUTLINE = 0, DT_TEXT = 1, DT_POINT = 2, DT_OTHER = 3;

}  // namespace dxos
