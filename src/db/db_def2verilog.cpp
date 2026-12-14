// db_def2verilog.cpp - extract gate-level Verilog netlist from DEF.
// Connectivity source of truth: COMPONENTS + NETS (+ PINS for ports).
// Usage: db_def2verilog in.def [in2.lef ...] out.v [--top NAME]
#include "lefdef_model.hpp"
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <vector>

using namespace ldm;

static std::string sanitize(const std::string& s) {
    std::string r; r.reserve(s.size());
    for (char c : s) {
        if (std::isalnum((unsigned char)c) || c=='_' || c=='$' || c=='[' || c==']') r.push_back(c);
        else r.push_back('_');
    }
    if (r.empty()) r = "_";
    if (std::isdigit((unsigned char)r[0])) r = "_" + r;
    return r;
}

static std::string esc_name(const std::string& s) {
    bool simple = !s.empty() && (std::isalpha((unsigned char)s[0]) || s[0]=='_');
    for (char c : s) if (!(std::isalnum((unsigned char)c) || c=='_' || c=='$')) { simple=false; break; }
    if (simple) return s;
    // escaped identifier
    std::string r = "\\"; r += s; r += " "; return r;
}

struct PinInfo { std::string dir = "inout"; };
struct MacroInfo { std::map<std::string, PinInfo> pins; std::vector<std::string> pin_order; };

static void load_lef_dirs(const std::string& path, std::map<std::string, MacroInfo>& macros) {
    Lef lef; std::string err;
    if (!parse_lef(path, lef, err)) { fprintf(stderr, "WARN: cannot read LEF %s: %s\n", path.c_str(), err.c_str()); return; }
    for (auto& kv : lef.macros) {
        MacroInfo mi;
        for (size_t i=0;i<kv.second.pins.size();++i) {
            PinInfo pi; if (i < kv.second.pin_dir.size()) pi.dir = kv.second.pin_dir[i];
            mi.pins[kv.second.pins[i]] = pi; mi.pin_order.push_back(kv.second.pins[i]);
        }
        macros[kv.first] = std::move(mi);
    }
}

int main(int argc, char** argv) {
    if (argc < 3) { fprintf(stderr, "usage: db_def2verilog in.def [lib.lef ...] out.v [--top NAME]\n"); return 2; }
    std::string top;
    std::vector<std::string> lefs;
    std::string indef, outv;
    for (int i=1;i<argc;i++) {
        std::string a=argv[i];
        if (a=="--top" && i+1<argc) { top=argv[++i]; continue; }
        auto dot = a.find_last_of('.');
        std::string ext = (dot==std::string::npos)?"":a.substr(dot+1);
        for (auto& c:ext) c=std::tolower((unsigned char)c);
        if (ext=="def" || ext=="defgz") indef=a;
        else if (ext=="lef") lefs.push_back(a);
        else if (ext=="v" || ext=="vg") outv=a;
        else if (indef.empty()) indef=a; else outv=a;
    }
    if (indef.empty() || outv.empty()) { fprintf(stderr, "need in.def and out.v\n"); return 2; }
    DefFile d; std::string err;
    if (!parse_def(indef, d, err)) { fprintf(stderr, "def read error: %s\n", err.c_str()); return 1; }
    std::map<std::string, MacroInfo> macros;
    for (auto& l : lefs) load_lef_dirs(l, macros);

    if (top.empty()) top = d.design.empty() ? "top" : d.design;

    // collect ports from DEF PINS
    struct Port { std::string name, dir="inout"; };
    std::vector<Port> ports; std::map<std::string,size_t> portIdx;
    for (auto& p : d.pins) {
        Port pt; pt.name = unescape_name(p.name); pt.dir = p.direction.empty()?"inout":p.direction;
        for (auto& c:pt.dir) c=std::tolower((unsigned char)c);
        if (pt.dir!="input" && pt.dir!="output") pt.dir="inout";
        portIdx[pt.name]=ports.size(); ports.push_back(std::move(pt));
    }

    // Build net -> list of (inst,pin) connections; inst "" means port
    struct Conn { std::string inst, pin; };
    std::map<std::string, std::vector<Conn>> netConns;
    std::set<std::string> netNames;
    for (auto& n : d.nets) {
        if (n.special) continue; // skip PG specials for gate-level verilog
        netNames.insert(n.name);
        for (auto& ct : n.conns) {
            auto toks = tokenize(ct);
            // ( comp pin ) or ( PIN name )
            if (toks.size() >= 4 && toks[0]=="(") {
                std::string comp = toks[1], pin = toks[2];
                if (comp == "PIN") netConns[n.name].push_back({"", unescape_name(pin)});
                else netConns[n.name].push_back({comp, pin});
            }
        }
    }

    // Map port name -> net name (a net that connects to PIN <port>)
    std::map<std::string, std::string> portNet;
    for (auto& kv : netConns) {
        for (auto& c : kv.second) if (c.inst.empty()) portNet[c.pin] = kv.first;
    }

    std::ofstream out(outv);
    if (!out) { fprintf(stderr, "cannot write %s\n", outv.c_str()); return 1; }
    out << "// gate-level verilog extracted from DEF by db_def2verilog\n";
    out << "// source: " << indef << "\n";
    out << "module " << esc_name(top) << " (";
    for (size_t i=0;i<ports.size();++i) { out << (i?",\n  ": "\n  ") << esc_name(ports[i].name); }
    out << "\n);\n";
    for (auto& p : ports) out << "  " << p.dir << " " << esc_name(p.name) << ";\n";

    // declare wires for nets (except those that are just port names with same name)
    for (auto& nn : netNames) {
        // if net name is same as a port, no wire needed
        if (portIdx.count(nn)) continue;
        out << "  wire " << esc_name(nn) << ";\n";
    }
    // assign port wires when net name differs
    for (auto& p : ports) {
        auto it = portNet.find(p.name);
        if (it != portNet.end() && it->second != p.name) {
            if (p.dir == "input") out << "  assign " << esc_name(it->second) << " = " << esc_name(p.name) << ";\n";
            else if (p.dir == "output") out << "  assign " << esc_name(p.name) << " = " << esc_name(it->second) << ";\n";
            else out << "  assign " << esc_name(p.name) << " = " << esc_name(it->second) << "; // inout\n";
        } else if (it == portNet.end()) {
            // port with no net
        }
    }

    // instances
    for (auto& c : d.comps) {
        // skip physical-only? keep all components
        out << "  " << esc_name(c.macro) << " " << esc_name(c.name) << " (";
        // collect connections for this instance
        std::vector<std::pair<std::string,std::string>> pins; // pin->net
        for (auto& kv : netConns) {
            for (auto& cn : kv.second) if (cn.inst == c.name) pins.push_back({cn.pin, kv.first});
        }
        // stable order by pin name
        std::sort(pins.begin(), pins.end());
        for (size_t i=0;i<pins.size();++i) {
            out << (i?", " :"") << "." << esc_name(pins[i].first) << "(" << esc_name(pins[i].second) << ")";
        }
        out << ");\n";
    }
    out << "endmodule\n";
    out.close();
    fprintf(stderr, "db_def2verilog: %s -> %s (comps=%zu nets=%zu ports=%zu)\n", indef.c_str(), outv.c_str(), d.comps.size(), netNames.size(), ports.size());
    return 0;
}
