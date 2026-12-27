#!/usr/bin/env bash
# run_800mm2_full_loop.sh - Coordinated End-to-End 800 mm^2 Tight-Pitch BEOL Full Loop:
#   Stage 1: MAGPARSER classical rule-based morphology pre-bias + C2 curvilinear conversion
#   Stage 2: OmniOpt MINSPM QUBO ILT/OPC + SRAF + BridgeGuard (GB10 GPU under /tmp/metafd_gpu.lock)
#   Stage 3: MAGPARSER 800 mm^2 hierarchical MRC + Multibeam eBeam MDP (fog+backscatter PEC,
#            4-bit multi-pass dithering, real-time sensor feedback, CUDA MC, TB-scale MVI sidecar)
#
# Usage:
#   bash run_800mm2_full_loop.sh [OUT_DIR] [VLSI_SRC] [OMNIOPT_DIR] [gpu|cpu]
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
VLSI_SRC="${2:-$(cd "$HERE/../.." && pwd)}"
OMNI_DIR="${3:-$HOME/omniopt_litho}"
OUT_DIR="${1:-/tmp/beol_800mm2_loop}"
MODE="${4:-gpu}"
JULIA_BIN="${JULIA_BIN:-$(command -v julia || echo "$HOME/.juliaup/bin/julia")}"

mkdir -p "$OUT_DIR"
OUT_DIR="$(cd "$OUT_DIR" && pwd)"

MP="$VLSI_SRC/MAGPARSER.exe"
C2="$VLSI_SRC/C2CURVE.exe"
D2O="$VLSI_SRC/db/db_dxf2oas"
MBW="$VLSI_SRC/db/db_multibeam_writer"
MVI="$VLSI_SRC/db/db_mvi"
HB="$VLSI_SRC/db/db_hierbool"
RET_BUILDER="$OUT_DIR/build_reticle_800mm2"

echo "========================================================================"
echo "  800 mm^2 Tight-Pitch BEOL Full-Loop (MAGPARSER + OmniOpt + eBeam MDP)"
echo "  OUT_DIR=$OUT_DIR  MODE=$MODE"
echo "========================================================================"

# Auto-detect nvCOMP / CUDA link flags if liblayoutdb.a was built with NVCOMP=1
EXTRA_LIBS=""
if nm -u "$VLSI_SRC/db/liblayoutdb.a" 2>/dev/null | grep -E "nvcomp|cudaMalloc" >/dev/null 2>&1; then
    NVCOMP_LIB="${NVCOMP_LIB:-$HOME/OSS_DOWNLOADS/nvcomp-linux-sbsa-5.2.0.10_cuda13-archive/lib}"
    CUDA_LIB="${CUDA_LIB:-/usr/local/cuda/lib64}"
    EXTRA_LIBS="-L$NVCOMP_LIB -Wl,-rpath,$NVCOMP_LIB -lnvcomp -L$CUDA_LIB -Wl,-rpath,$CUDA_LIB -lcudart"
fi

# Build the tiny 800 mm^2 reticle assembler against liblayoutdb.a
g++ -O2 -std=c++17 -I"$VLSI_SRC/db" -DLAYOUTDB_USE_ZLIB \
    "$HERE/build_reticle_800mm2.cpp" "$VLSI_SRC/db/liblayoutdb.a" \
    -o "$RET_BUILDER" -lz $EXTRA_LIBS -pthread

echo ""
echo "=== STAGE 1: MAGPARSER Classical Rule-Based Morphology Pre-Bias + C2 Curves ==="
# 1a. Export exact 360x360 nm IMEC P24 BEOL target crop from OmniOpt
"$JULIA_BIN" --project="$OMNI_DIR" "$HERE/stage2_ilt_ab.jl" --export-target "$OUT_DIR" "$OMNI_DIR/imec_src"

# 1b. Convert target DXF (nm) -> OASIS at 0.1 nm dbu (unit=0.001 um per DXF nm, dbu=0.0001 um -> 10 dbu/nm)
"$D2O" "$OUT_DIR/target_crop_360nm.dxf" "$OUT_DIR/target_crop.oas" --unit 0.001 --dbu 0.0001 --tol 0.25 --keyhole --curvi "$OUT_DIR/target_crop.curvi"

# 1c. Run MAGPARSER classical rule-based anisotropic morphological pre-bias (all-angle + M3D/line-end bias + MRC smooth):
#     - 4-directional anisotropic GROW (E=3.5nm, N=0.6nm, W=3.5nm, S=0.6nm):
#       * +/-0.6 nm along tight 24 nm pitch (Y) cures -1.26 nm line-edge print bias while keeping space >= 10.8 nm (0 bridges)
#       * +/-3.5 nm along track axis (X) directly compensates -6.64 nm EUV line-end pullback!
#     - Morphological opening/closing (UNDEROVER 1.5 nm + OVERUNDER 1.0 nm) for MRC-clean smooth pre-bias
cat > "$OUT_DIR/stage1_prebias.ctr" <<EOF
program beol_stage1_prebias
var temp_folder $OUT_DIR/tmp_s1/
var temporary_layers 6
var anyangle 1
decl design d = $OUT_DIR/target_crop.oas
decl memory m = nothing
exec init m:nothing
exec run m:biased = d:1:0 GROW m:nothing 0.0035 0.0006 0.0035 0.0006
exec run m:opened = m:biased UNDEROVER m:nothing 0.0015
exec run m:clean  = m:opened OVERUNDER m:nothing 0.0010
exec oasout m:clean $OUT_DIR/stage1_prebias.oas 1 0
end
EOF
mkdir -p "$OUT_DIR/tmp_s1"
/usr/bin/time -f "STAGE1_MAGPARSER_WALL=%e RSS_KB=%M" "$MP" "$OUT_DIR/stage1_prebias.ctr" 16 > "$OUT_DIR/stage1_magparser.log" 2>&1
grep -E "STAGE1_MAGPARSER_WALL|INFO: wrote|ERROR" "$OUT_DIR/stage1_magparser.log" || true

# 1d. Stitch MAGPARSER output trapezoids into exact merged polygon outlines -> DXF (nm) -> C2 B-splines -> MULTIGON OASIS
cat > "$OUT_DIR/oas2dxf_poly.cpp" <<'CPPEOF'
#include "layoutdb.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <utility>
#include <vector>

using Pt = std::pair<int64_t, int64_t>;
struct Raw {
    // Horizontal intervals per y: (x1, x2, dir) with x1 < x2, dir=+1 (bottom, L->R) or -1 (top, R->L)
    std::map<int64_t, std::vector<std::tuple<int64_t, int64_t, int>>> hsegs;
    // Non-horizontal directed edges
    std::vector<std::pair<Pt, Pt>> vsegs;
};
static void on_p(void* ud, const char*, int, int, int, int n, const int64_t* xs, const int64_t* ys) {
    if (n < 3) return;
    // Compute signed area2 to guarantee CCW winding
    __int128 a2 = 0;
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        a2 += (__int128)xs[i] * ys[j] - (__int128)xs[j] * ys[i];
    }
    if (a2 == 0) return;
    auto* r = (Raw*)ud;
    bool flip = (a2 < 0);
    for (int i = 0; i < n; ++i) {
        int a = flip ? (n - 1 - i) : i;
        int b = flip ? (n - 1 - ((i + 1) % n)) : ((i + 1) % n);
        int64_t x1 = xs[a], y1 = ys[a], x2 = xs[b], y2 = ys[b];
        if (x1 == x2 && y1 == y2) continue;
        if (y1 == y2) {
            if (x1 < x2) r->hsegs[y1].push_back({ x1, x2, +1 });
            else         r->hsegs[y1].push_back({ x2, x1, -1 });
        } else {
            r->vsegs.push_back({ { x1, y1 }, { x2, y2 } });
        }
    }
}
int main(int argc, char** argv) {
    char eb[256] = "";
    ldb_open_opts_t oo{}; oo.flags = LDB_OPEN_SHAPES;
    ldb_file_t* lf = ldb_open_opts(argv[1], &oo, eb, sizeof eb);
    if (!lf) { std::fprintf(stderr, "open fail: %s\n", eb); return 1; }
    double dbu_per_um = ldb_dbu_per_micron(lf);
    double scale = 1000.0 / dbu_per_um; // nm per dbu
    Raw raw;
    ldb_iterate_polygons_flat(lf, on_p, &raw);
    ldb_close(lf);

    // 1. Cancel overlapping opposite horizontal segments on each y-slab line
    std::map<Pt, std::vector<Pt>> adj;
    for (auto& kv : raw.hsegs) {
        int64_t y = kv.first;
        std::vector<std::pair<int64_t, int>> ev;
        for (const auto& t : kv.second) {
            int64_t a = std::get<0>(t), b = std::get<1>(t); int d = std::get<2>(t);
            ev.push_back({ a, +d }); ev.push_back({ b, -d });
        }
        std::sort(ev.begin(), ev.end());
        int cur = 0;
        for (size_t i = 0; i < ev.size(); ) {
            int64_t x = ev[i].first;
            while (i < ev.size() && ev[i].first == x) { cur += ev[i].second; ++i; }
            if (i < ev.size() && cur != 0) {
                int64_t xn = ev[i].first;
                if (xn > x) {
                    if (cur > 0) adj[{ x, y }].push_back({ xn, y });
                    else         adj[{ xn, y }].push_back({ x, y });
                }
            }
        }
    }
    // 2. Cancel exact opposite non-horizontal edges
    std::map<std::pair<Pt, Pt>, int> vcnt;
    for (const auto& e : raw.vsegs) {
        auto rev = std::make_pair(e.second, e.first);
        auto it = vcnt.find(rev);
        if (it != vcnt.end() && it->second > 0) { it->second--; }
        else { vcnt[e]++; }
    }
    for (const auto& kv : vcnt) {
        for (int c = 0; c < kv.second; ++c) adj[kv.first.first].push_back(kv.first.second);
    }
    // 3. Trace closed boundary loops and drop collinear vertices
    std::ofstream f(argv[2]);
    f << "0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n12\n0\nENDSEC\n0\nSECTION\n2\nENTITIES\n";
    int nloops = 0;
    for (auto& kv : adj) {
        while (!kv.second.empty()) {
            Pt start = kv.first;
            Pt cur = start;
            Pt next = kv.second.back(); kv.second.pop_back();
            std::vector<Pt> loop;
            loop.push_back(start);
            Pt prev = start;
            cur = next;
            size_t guard = 0;
            while (cur != start && guard++ < 1000000) {
                loop.push_back(cur);
                auto it = adj.find(cur);
                if (it == adj.end() || it->second.empty()) break;
                // Pick outgoing edge (if multiple at pinch vertex, pick rightmost turn)
                size_t pick = it->second.size() - 1;
                if (it->second.size() > 1) {
                    double dx0 = (double)(cur.first - prev.first), dy0 = (double)(cur.second - prev.second);
                    double a0 = std::atan2(dy0, dx0), best = 1e9;
                    for (size_t k = 0; k < it->second.size(); ++k) {
                        double dx1 = (double)(it->second[k].first - cur.first), dy1 = (double)(it->second[k].second - cur.second);
                        double da = std::atan2(dy1, dx1) - a0;
                        while (da <= -M_PI) da += 2 * M_PI;
                        while (da > M_PI) da -= 2 * M_PI;
                        if (da < best) { best = da; pick = k; }
                    }
                }
                Pt nxt = it->second[pick];
                it->second.erase(it->second.begin() + (ptrdiff_t)pick);
                prev = cur; cur = nxt;
            }
            if (cur != start || loop.size() < 3) continue;
            // Simplify collinear points
            std::vector<Pt> simp;
            size_t m = loop.size();
            for (size_t i = 0; i < m; ++i) {
                Pt p0 = loop[(i + m - 1) % m], p1 = loop[i], p2 = loop[(i + 1) % m];
                __int128 cr = (__int128)(p1.first - p0.first) * (p2.second - p1.second) -
                              (__int128)(p1.second - p0.second) * (p2.first - p1.first);
                if (cr != 0) simp.push_back(p1);
            }
            if (simp.size() < 3) continue;
            f << "0\nLWPOLYLINE\n8\nM1\n90\n" << simp.size() << "\n70\n1\n";
            for (const auto& pt : simp) f << "10\n" << (pt.first * scale) << "\n20\n" << (pt.second * scale) << "\n";
            nloops++;
        }
    }
    f << "0\nENDSEC\n0\nEOF\n";
    std::printf("OAS2DXF stitched %d merged polygon loop(s) -> %s\n", nloops, argv[2]);
    return 0;
}
CPPEOF
g++ -O2 -std=c++17 -I"$VLSI_SRC/db" -DLAYOUTDB_USE_ZLIB "$OUT_DIR/oas2dxf_poly.cpp" "$VLSI_SRC/db/liblayoutdb.a" -o "$OUT_DIR/oas2dxf_poly" -lz $EXTRA_LIBS -pthread
"$OUT_DIR/oas2dxf_poly" "$OUT_DIR/stage1_prebias.oas" "$OUT_DIR/stage1_prebias_raw.dxf"
"$D2O" "$OUT_DIR/stage1_prebias_raw.dxf" "$OUT_DIR/stage1_prebias_in.oas" --unit 0.001 --dbu 0.0001 --curvi "$OUT_DIR/stage1_prebias.curvi"
"$C2" "$OUT_DIR/stage1_prebias.curvi" -tol 0.25 -round 25.0 -flat 0.5 -dbu 0.1 -dxf "$OUT_DIR/stage1_prebias_c2.dxf"
"$D2O" "$OUT_DIR/stage1_prebias_c2.dxf" "$OUT_DIR/stage1_prebias_c2_mg.oas" --unit 0.001 --dbu 0.0001 --multigon --loops "$OUT_DIR/stage1_prebias_c2.loops"
ls -lh "$OUT_DIR/stage1_prebias.oas" "$OUT_DIR/stage1_prebias_c2_mg.oas"

echo ""
echo "=== STAGE 2: OmniOpt MINSPM QUBO ILT/OPC A/B (GB10 GPU under /tmp/metafd_gpu.lock) ==="
if [ "$MODE" = "gpu" ] && [ -x "$OMNI_DIR/gq2.sh" ]; then
    "$OMNI_DIR/gq2.sh" "$HERE/stage2_ilt_ab.jl" --run-ab "$OUT_DIR" "$OUT_DIR/stage1_prebias_c2.loops" "$OMNI_DIR/imec_src" gpu
else
    "$JULIA_BIN" -t 8 --project="$OMNI_DIR" "$HERE/stage2_ilt_ab.jl" --run-ab "$OUT_DIR" "$OUT_DIR/stage1_prebias_c2.loops" "$OMNI_DIR/imec_src" "$MODE"
fi

echo ""
echo "=== STAGE 3: 800 mm^2 Reticle Assembly, Hierarchical MRC, Multibeam eBeam MDP & MVI v2 ==="
# 3a. Convert solved 4x curvilinear ILT mask (1.44 x 1.44 um) to OASIS polygons + C2 MULTIGON OASIS
"$D2O" "$OUT_DIR/solved_ilt_4x.dxf" "$OUT_DIR/solved_ilt_4x_poly.oas" --unit 0.001 --dbu 0.001 --tol 0.5 --keyhole --curvi "$OUT_DIR/solved_ilt_4x.curvi"
"$C2" "$OUT_DIR/solved_ilt_4x.curvi" -tol 0.5 -round 10.0 -flat 0.5 -dbu 1.0 -dxf "$OUT_DIR/solved_ilt_4x_c2.dxf"
"$D2O" "$OUT_DIR/solved_ilt_4x_c2.dxf" "$OUT_DIR/solved_ilt_4x_c2_mg.oas" --unit 0.001 --dbu 0.001 --multigon

# 3b. Assemble full 800 mm^2 (25 mm x 32 mm) hierarchical reticle OASIS (380.88M macro placements!) + 4-frame MBW swath
"$RET_BUILDER" "$OUT_DIR/solved_ilt_4x_poly.oas" "$OUT_DIR/solved_ilt_4x_c2_mg.oas" "$OUT_DIR" 1.44
ls -lh "$OUT_DIR"/reticle_800mm2_*.oas "$OUT_DIR/mbw_swath_4frame.oas"

# 3c. Run exact minimal-promotion hierarchical MRC (db_hierbool) on the FULL 800 mm^2 reticle
#     (380.88M macro instances, ~1.56 trillion flat boxes!) WITHOUT flattening the hierarchy:
#     - POLY_INTERACT vs top-level reticle fiducials & pellicle keepout (2:0)
#     - DIM_WIDTH (min mask width >= 20 nm = 20 dbu at 1 nm dbu)
#     - DIM_SPACE (min mask space >= 20 nm = 20 dbu at 1 nm dbu)
echo "--- 3c. Exact Minimal-Promotion Hierarchical MRC on 800 mm^2 Reticle (1.56T flat boxes) ---"
/usr/bin/time -f "STAGE3_HIER_INTERACT_WALL=%e RSS_KB=%M" \
    "$HB" --report "$OUT_DIR/reticle_800mm2_boxes.oas" "$OUT_DIR/reticle_800mm2_fid_hit.oas" INTERACT 1:0 2:0 10:0
/usr/bin/time -f "STAGE3_HIER_WIDTH_WALL=%e RSS_KB=%M" \
    "$HB" --report "$OUT_DIR/reticle_800mm2_boxes.oas" "$OUT_DIR/reticle_800mm2_mrc_width.oas" WIDTH 1:0 1:0 11:0 20
/usr/bin/time -f "STAGE3_HIER_SPACE_WALL=%e RSS_KB=%M" \
    "$HB" --report "$OUT_DIR/reticle_800mm2_boxes.oas" "$OUT_DIR/reticle_800mm2_mrc_space.oas" SPACE 1:0 1:0 12:0 20
ls -lh "$OUT_DIR"/reticle_800mm2_fid_hit.oas "$OUT_DIR"/reticle_800mm2_mrc_width.oas "$OUT_DIR"/reticle_800mm2_mrc_space.oas

# 3d. Run db_multibeam_writer (tiled edge-targeted PEC + fog + 4-bit Floyd-Steinberg dither + compact independent CBLOCKs)
/usr/bin/time -f "STAGE3_MBW_WALL=%e RSS_KB=%M" \
    "$MBW" "$OUT_DIR/mbw_swath_4frame.oas" "$OUT_DIR/mbw_mdp_4frame.oas" \
    layer=1/0 pixel_nm=20 field_um=20.16 dac_bits=4 dither=1 pec_mode=edge tiled=1 \
    eta=0.49 sigma_short_nm=10 fog_sigma_um=7.0 eta_fog=0.03 fog_sigma_mm=5.0 \
    compact_oas=1 stage_speed_mm_s=20 passes=4 current_nA=10 dwell_ns=500 iters=12 tol=0.05 no_csv=1

# 3e. Build & verify TB-scale MAGVIEWER v2 sidecar (.mvi) on the multibeam MDP OASIS
"$MVI" build "$OUT_DIR/mbw_mdp_4frame.oas" "$OUT_DIR/mbw_mdp_4frame.oas.mvi"
"$MVI" check "$OUT_DIR/mbw_mdp_4frame.oas" "$OUT_DIR/mbw_mdp_4frame.oas.mvi"
ls -lh "$OUT_DIR/mbw_mdp_4frame.oas" "$OUT_DIR/mbw_mdp_4frame.oas.mvi"

# 3f. Run Stage 3 eBeam physics + CUDA MC + real-time sensor feedback + Rosenthal thermal throttling
if [ "$MODE" = "gpu" ] && [ -x "$OMNI_DIR/gq2.sh" ]; then
    "$OMNI_DIR/gq2.sh" "$HERE/stage3_ebeam_mdp.jl" "$OUT_DIR" gpu
else
    "$JULIA_BIN" -t 8 --project="$OMNI_DIR" "$HERE/stage3_ebeam_mdp.jl" "$OUT_DIR" "$MODE"
fi

echo ""
echo "========================================================================"
echo "  FULL 800 mm^2 BEOL LOOP COMPLETE! Outputs in $OUT_DIR"
echo "========================================================================"
