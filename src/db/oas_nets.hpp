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
}
