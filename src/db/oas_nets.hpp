// File   : oas_nets.hpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: Net list from a DEF2OASIS data lake (db_def2oasis / def2oas, DEF_OASIS_SCHEMA.md).
//          Reads DEF_NETREC top-cell properties: [net#, name, special, nconns, conn..., item...]
//          and classifies USE (SIGNAL/CLOCK/POWER/GROUND/ANALOG/RESET/TIEOFF/SCAN). Also returns
//          optional critical-net marks from a sidecar file (<oas>.critical_nets, one name per line,
//          or CSV net,slack) or from file/cell property STA_CRITICAL_NET / CRITICAL_NET.
#pragma once
#include <cstdint>

extern "C" {
// Load nets from a DEF2OASIS OASIS file. Returns net count (>=0) or -1 on error (oas_nets_error).
int32_t oas_nets_open(const char* path);
// Net i (0-based, in file order): name, use string, flags.
// flags bit 0: special, bit 1: clock, bit 2: power, bit 3: ground, bit 4: critical.
int32_t oas_nets_count(void);
const char* oas_nets_name(int32_t i);
const char* oas_nets_use(int32_t i);
int32_t     oas_nets_flags(int32_t i);
int64_t     oas_nets_id(int32_t i);       // DEF net# (0-based in DEF)
int32_t     oas_nets_nconn(int32_t i);
// Fill out6[0..5] with [signal, clock, power, ground, special_other, critical] net counts.
void        oas_nets_category_counts(int32_t* out6);
// Total bytes held by the open net store (RadixTries + NetRec vector), plus trie bytes & node count.
int64_t     oas_nets_memory_bytes(int64_t* out_trie_bytes, int64_t* out_trie_nodes);
void        oas_nets_close(void);
int32_t     oas_nets_error(char* buf, int32_t n);
// Mark critical nets from a text/CSV file (one net name per line, or net,slack). Returns count marked.
int32_t oas_nets_mark_critical_file(const char* path);
// Mark critical nets by running an external STA command (shell) that prints net names to stdout.
// The command string may contain %s which is replaced by the OASIS path. Returns count marked, -1 on error.
int32_t oas_nets_mark_critical_cmd(const char* cmd, const char* oas_path);
// Collect bounding boxes of top-cell shapes whose DEF_NET property names this net.
// out4 receives x1,y1,x2,y2 per box (file dbu). Returns total match count (may exceed maxn).
int32_t oas_nets_shape_boxes(const char* path, const char* net_name, int64_t* out4, int32_t maxn);
// Like shape_boxes but matches any net whose index is selected in sel_mask[i]!=0 (length nmask,
// same order as oas_nets_open). Opens the file once.
int32_t oas_nets_shape_boxes_mask(const char* path, const int32_t* sel_mask, int32_t nmask, int64_t* out4, int32_t maxn);
// Single-pass GPU-ready highlight builder: streams top-cell wire & via geometry once into 5 color
// buckets (0=signal/special, 1=clock, 2=power, 3=ground, 4=critical), returning total matched boxes.
int32_t oas_nets_build_highlight_mask(const char* path, const int32_t* sel_mask, int32_t nmask);
int32_t oas_nets_highlight_bucket_count(int32_t bucket);
// Copies up to max_boxes quads (8 int32 coords per box: x1,y1, x2,y1, x2,y2, x1,y2) for `bucket`.
int32_t oas_nets_copy_highlight_bucket_quads(int32_t bucket, int32_t* out8, int32_t max_boxes);

// Name of the top design cell owning the loaded DEF_NETREC/DEF_NET netlist ("" if unknown).
const char* oas_nets_top_cell(void);
// Hierarchy- and layer-aware net shape extractor (Hierarchy > Layer > Net filter order):
//   hier_mode: 0 = CELL VIEW (own shapes on (layer,dt); VIA_* placements on (-1,-1) INSTANCES),
//              1 = DEPTH 0   (own shapes on (layer,dt) only; no subcells or INSTANCES),
//              2 = EXPANDED  (own shapes on (layer,dt) + VIA_* placements expanded to child (layer,dt)).
//   layer_pairs[2*k+0] = layer, layer_pairs[2*k+1] = datatype for k = 0..n_layers-1 ((-1,-1) = INSTANCES).
//   non_signal_only: non-zero when every set entry in sel_mask is a non-signal net ((flags & 31) != 0),
//                    using an in-memory non-signal shape cache for < 3 ms repeat filtering & depth changes.
// Returns total matched boxes across the requested layers, or < 0 on error.
int32_t oas_nets_build_layer_boxes(const char* path,
                                   const int32_t* sel_mask, int32_t nmask,
                                   int32_t hier_mode,
                                   const int32_t* layer_pairs, int32_t n_layers,
                                   int32_t non_signal_only);
int32_t oas_nets_layer_box_count(int32_t layer_slot);
// Copies up to max_boxes packed int32 boxes (x1, y1, x2, y2) [4 * count ints] for `layer_slot`.
int32_t oas_nets_copy_layer_boxes_i32(int32_t layer_slot, int32_t* out_xyxy4, int32_t max_boxes);
}
