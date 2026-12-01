// File   : db_netxcheck.cpp
// Author : Sandeep Koranne (C) 2026. All rights reserved.
// Purpose: property cross-check of a DEF2OASIS data lake (net_xcheck.hpp): the geometric nets of
//          the whole design against its net properties; shorts and opens written as an error
//          OASIS (layer 1000, property NETX_ERROR with the net names) for MAGVIEWER --errors.
//
//   db_netxcheck in.oas [errors.oas] [--csv report.csv] [--max-per-pair N] [--max N] [--lines N]
// Exit status: 0 clean, 1 shorts / opens / pin conflicts found, 2 error.
#include "net_xcheck.hpp"
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    std::vector<std::string> pos;
    nx::Options o;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--csv" && i + 1 < argc) o.csv = argv[++i];
        else if (a == "--max-per-pair" && i + 1 < argc) o.max_per_pair = (size_t)atol(argv[++i]);
        else if (a == "--max" && i + 1 < argc) o.max_markers = (size_t)atol(argv[++i]);
        else if (a == "--lines" && i + 1 < argc) o.report_lines = (size_t)atol(argv[++i]);
        else pos.push_back(a);
    }
    if (pos.empty() || pos.size() > 2) {
        fprintf(stderr, "usage: db_netxcheck in.oas [errors.oas] [--csv report.csv] [--max-per-pair N] [--max N] [--lines N]\n");
        return 2;
    }
    if (pos.size() == 2) o.out_oas = pos[1];
    nx::Info info;
    std::string err;
    if (!nx::file_info(pos[0], info, err)) { fprintf(stderr, "ERROR %s\n", err.c_str()); return 2; }
    if (!info.def2oasis) { fprintf(stderr, "ERROR %s is not a DEF2OASIS data lake (no DEF2OASIS / LEFDEF_SCHEMA file property)\n", pos[0].c_str()); return 2; }
    printf("DEF2OASIS schema %d, written by %s %s, design %s, %" PRId64 " units/um, %" PRId64 " nets, %" PRId64 " components, %" PRId64 " pins\n",
           info.schema, info.writer.c_str(), info.version.c_str(), info.design.c_str(), info.units, info.nets, info.comps, info.pins);
    nx::Stats st;
    std::string rep;
    if (nx::check(pos[0], o, st, rep, err) != 0) { fprintf(stderr, "ERROR %s\n", err.c_str()); return 2; }
    fputs(rep.c_str(), stdout);
    return (st.short_pairs || st.nets_open || st.pin_conflicts) ? 1 : 0;
}
