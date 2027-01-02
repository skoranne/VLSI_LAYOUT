#!/usr/bin/env python3
"""
1,000-Operation SKY130 Full-Chip Stress Suite (Boolean, Topological, Edge-Topological,
Predicate/Dimensional, and CMP Pattern Density) across large layouts in ~/.

Usage:
  python3 src/regress/sky130/run_home_stress.py --emit-ctr src/regress/sky130/sky130_stress_1000.ctr
  python3 src/regress/sky130/run_home_stress.py --exe /tmp/magparser_opt_build/MAGPARSER.exe \
      --out /tmp/vlsi_stress_out [--files /Users/skoranne/superres_v2_complete_datalake.oas ...]
"""

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

LAYERS_8 = [
    ("diff", "65:20"),
    ("poly", "66:20"),
    ("li1",  "67:20"),
    ("met1", "68:20"),
    ("met2", "69:20"),
    ("met3", "70:20"),
    ("met4", "71:20"),
    ("met5", "72:20"),
]

CONDUCTORS_7 = [
    ("poly", "66:20"),
    ("li1",  "67:20"),
    ("met1", "68:20"),
    ("met2", "69:20"),
    ("met3", "70:20"),
    ("met4", "71:20"),
    ("met5", "72:20"),
]

CUTS_3 = [
    ("licon1", "66:44"),
    ("mcon",   "67:44"),
    ("via",    "68:44"),
]

BOX_TOPO_24 = [
    "INTERACT", "INSIDE", "OUTSIDE", "TOUCH", "CUT", "MEET",
    "EQUAL", "CONTAINS", "COVERS", "COVEREDBY", "OVERLAPS", "DISJOINT",
    "NOT_INTERACT", "NOT_INSIDE", "NOT_OUTSIDE", "NOT_TOUCH", "NOT_CUT", "NOT_MEET",
    "NOT_EQUAL", "NOT_CONTAINS", "NOT_COVERS", "NOT_COVEREDBY", "NOT_OVERLAPS", "NOT_DISJOINT",
]

BOX_EDGE_8 = [
    "INSIDE_EDGE", "NOT_INSIDE_EDGE",
    "OUTSIDE_EDGE", "NOT_OUTSIDE_EDGE",
    "COINCIDENT_INSIDE_EDGE", "NOT_COINCIDENT_INSIDE_EDGE",
    "COINCIDENT_OUTSIDE_EDGE", "NOT_COINCIDENT_OUTSIDE_EDGE",
]

POLY_TOPO_16 = [
    "POLY_INTERACT", "POLY_NOT_INTERACT",
    "POLY_INSIDE", "POLY_NOT_INSIDE",
    "POLY_OUTSIDE", "POLY_NOT_OUTSIDE",
    "POLY_TOUCH", "POLY_NOT_TOUCH",
    "POLY_CUT", "POLY_NOT_CUT",
    "POLY_CONTAINS", "POLY_NOT_CONTAINS",
    "POLY_OVERLAPS", "POLY_NOT_OVERLAPS",
    "POLY_DISJOINT", "POLY_NOT_DISJOINT",
]

POLY_EDGE_8 = [
    "POLY_INSIDE_EDGE", "POLY_NOT_INSIDE_EDGE",
    "POLY_OUTSIDE_EDGE", "POLY_NOT_OUTSIDE_EDGE",
    "POLY_COINCIDENT_INSIDE_EDGE", "POLY_NOT_COINCIDENT_INSIDE_EDGE",
    "POLY_COINCIDENT_OUTSIDE_EDGE", "POLY_NOT_COINCIDENT_OUTSIDE_EDGE",
]


def build_1000_op_ctr() -> tuple[str, dict]:
    lines = [
        "# SKY130 1,000-Operation Full-Chip Stress Deck",
        "# Covers: Boolean (80), Topological (584), Edge-Topological (192),",
        "#         Predicate & Dimensional (112), and CMP Density (32) = 1,000 operations.",
        "# Run: DESIGN_FILE=/path/to/layout.oas MAGPARSER.exe sky130_stress_1000.ctr 64",
        "program sky130_stress_1000",
        "var temp_folder /tmp/",
        "var abort_on_assert_zero 1",
        "decl design d1 = $DESIGN_FILE",
        "decl memory t = nothing",
        "",
    ]
    counts = {"boolean": 0, "topological": 0, "edge_topological": 0, "predicate_dim": 0, "density": 0}

    # 1. Boolean & Morphological (80 ops: 48 binary Booleans + 32 unary GROW/SHRINK/SIZE/EXTENT)
    lines.append("# === 1. BOOLEAN & MORPHOLOGICAL OPERATIONS (80 ops) ===")
    bool_pairs = [
        ("diff", "65:20", "poly", "66:20"),
        ("poly", "66:20", "li1",  "67:20"),
        ("li1",  "67:20", "met1", "68:20"),
        ("met1", "68:20", "met2", "69:20"),
        ("met2", "69:20", "met3", "70:20"),
        ("met3", "70:20", "met4", "71:20"),
        ("met4", "71:20", "met5", "72:20"),
        ("met5", "72:20", "poly", "66:20"),
    ]
    sym_ops = [("and", "*"), ("or", "+"), ("xor", "^"), ("not", "@"), ("bnot", "!"), ("fnot", "~")]
    for an, al, bn, bl in bool_pairs:
        for onm, sym in sym_ops:
            lines.append(f"exec run t:b_{an}_{onm}_{bn} = d1:{al} {sym} d1:{bl}")
            counts["boolean"] += 1

    for ln, ll in LAYERS_8:
        lines.append(f"exec run t:b_{ln}_grow = d1:{ll} GROW nothing 0.02")
        lines.append(f"exec run t:b_{ln}_shrink = d1:{ll} SHRINK nothing 0.02")
        lines.append(f"exec run t:b_{ln}_size = d1:{ll} SIZE nothing 0.015")
        lines.append(f"exec run t:b_{ln}_extent = d1:{ll} EXTENT nothing")
        counts["boolean"] += 4

    # 2 & 3. Box-level Topological (21 * 24 = 504) + Box-level Edge-Topological (21 * 8 = 168)
    # Grouped by (cut, conductor) pair so multi-selector lookahead shares one Grid(B) pass per pair.
    lines.append("")
    lines.append("# === 2A & 3A. BOX TOPOLOGICAL (504 ops) & BOX EDGE-TOPOLOGICAL (168 ops) ===")
    for cn, cl in CUTS_3:
        for mn, ml in CONDUCTORS_7:
            for op in BOX_TOPO_24:
                lines.append(f"exec run t:bt_{cn}_{op.lower()}_{mn} = d1:{cl} {op} d1:{ml}")
                counts["topological"] += 1
            for op in BOX_EDGE_8:
                lines.append(f"exec run t:be_{cn}_{op.lower()}_{mn} = d1:{cl} {op} d1:{ml}")
                counts["edge_topological"] += 1

    # 2B. Exact Polygon-level Topological (5 pairs * 16 ops = 80 ops)
    lines.append("")
    lines.append("# === 2B. EXACT POLYGON TOPOLOGICAL SELECTORS (80 ops) ===")
    poly_pairs = [
        ("licon1", "66:44", "poly", "66:20"),
        ("licon1", "66:44", "li1",  "67:20"),
        ("mcon",   "67:44", "li1",  "67:20"),
        ("mcon",   "67:44", "met1", "68:20"),
        ("via",    "68:44", "met1", "68:20"),
    ]
    for an, al, bn, bl in poly_pairs:
        for op in POLY_TOPO_16:
            lines.append(f"exec run t:pt_{an}_{op.lower()}_{bn} = d1:{al} {op} d1:{bl}")
            counts["topological"] += 1

    # 3B. Exact Polygon Edge-Topological (3 pairs * 8 ops = 24 ops)
    lines.append("")
    lines.append("# === 3B. EXACT POLYGON EDGE-TOPOLOGICAL SELECTORS (24 ops) ===")
    pedge_pairs = [
        ("li1",  "67:20", "met1", "68:20"),
        ("met1", "68:20", "met2", "69:20"),
        ("met2", "69:20", "met3", "70:20"),
    ]
    for an, al, bn, bl in pedge_pairs:
        for op in POLY_EDGE_8:
            lines.append(f"exec run t:pe_{an}_{op.lower()}_{bn} = d1:{al} {op} d1:{bl}")
            counts["edge_topological"] += 1

    # 4. Predicates (8 * 8 = 64) & Dimensional Checks (16 width/space + 32 enclosure = 48) -> 112 ops
    lines.append("")
    lines.append("# === 4. PREDICATE & DIMENSIONAL OPERATIONS (112 ops) ===")
    for ln, ll in LAYERS_8:
        lines.append(f"exec run t:pr_{ln}_area = d1:{ll} POLY_AREA nothing 0 0.05")
        lines.append(f"exec run t:pr_{ln}_narea = d1:{ll} POLY_NOT_AREA nothing 0 0.05")
        lines.append(f"exec run t:pr_{ln}_perim = d1:{ll} POLY_PERIMETER nothing 0.10 2.00")
        lines.append(f"exec run t:pr_{ln}_bmin = d1:{ll} POLY_BBOX_MIN nothing 0 0.20")
        lines.append(f"exec run t:pr_{ln}_bmax = d1:{ll} POLY_BBOX_MAX nothing 0.20 5.00")
        lines.append(f"exec run t:pr_{ln}_rect = d1:{ll} POLY_RECT nothing")
        lines.append(f"exec run t:pr_{ln}_nrect = d1:{ll} POLY_NOT_RECT nothing")
        lines.append(f"exec run t:pr_{ln}_elen = d1:{ll} POLY_EDGE_LENGTH nothing 0 0.15")
        counts["predicate_dim"] += 8

    for ln, ll in LAYERS_8:
        w_thr = "1.60" if ln == "met5" else ("0.30" if ln in ("met3", "met4") else "0.14")
        lines.append(f"exec run t:dm_{ln}_width = d1:{ll} DIM_WIDTH nothing {w_thr}")
        lines.append(f"exec run t:dm_{ln}_space = d1:{ll} DIM_SPACE nothing {w_thr}")
        counts["predicate_dim"] += 2

    encl_pairs_16 = [
        ("diff", "65:20", "licon1", "66:44"),
        ("poly", "66:20", "licon1", "66:44"),
        ("li1",  "67:20", "licon1", "66:44"),
        ("li1",  "67:20", "mcon",   "67:44"),
        ("met1", "68:20", "mcon",   "67:44"),
        ("met1", "68:20", "via",    "68:44"),
        ("met2", "69:20", "via",    "68:44"),
        ("met2", "69:20", "via2",   "69:44"),
        ("met3", "70:20", "via2",   "69:44"),
        ("met3", "70:20", "via3",   "70:44"),
        ("met4", "71:20", "via3",   "70:44"),
        ("met4", "71:20", "via4",   "71:44"),
        ("met5", "72:20", "via4",   "71:44"),
        ("poly", "66:20", "mcon",   "67:44"),
        ("met1", "68:20", "licon1", "66:44"),
        ("met2", "69:20", "mcon",   "67:44"),
    ]
    for mn, ml, vn, vl in encl_pairs_16:
        lines.append(f"exec run t:dm_{mn}_encl5_{vn} = d1:{ml} DIM_ENCLOSURE d1:{vl} 0.005")
        lines.append(f"exec run t:dm_{mn}_encl30_{vn} = d1:{ml} DIM_ENCLOSURE d1:{vl} 0.030")
        counts["predicate_dim"] += 2

    # 5. CMP Pattern Density (8 layers * 4 window/step scales = 32 ops)
    lines.append("")
    lines.append("# === 5. CMP PATTERN DENSITY CHECKS (32 ops) ===")
    dens_scales = [
        ("700",  "70"),
        ("350",  "35"),
        ("140",  "70"),
        ("1400", "140"),
    ]
    for ln, ll in LAYERS_8:
        gmax = "0.76" if ln == "met5" else "0.60"
        for win_u, stp_u in dens_scales:
            lines.append(f"exec density d1:{ll} {win_u} 0.0 {gmax} step={stp_u}")
            counts["density"] += 1

    lines.append("")
    lines.append("flush")
    lines.append("end")
    lines.append("")

    total = sum(counts.values())
    assert total == 1000, f"Expected 1000 operations, got {total}: {counts}"
    return "\n".join(lines), counts


DEFAULT_HOME_FILES = [
    "/Users/skoranne/qwen_llm_tile_top.oas",
    "/Users/skoranne/protoweave_datalake1.oas",
    "/Users/skoranne/UPW.oas",
    "/Users/skoranne/NV_NVDLA_rubik.oas",
    "/Users/skoranne/superres_v2_complete_datalake.oas",
    "/Users/skoranne/qwen_llm_32lane_top.gds",
]


def parse_macos_time_l(stderr_text: str) -> dict:
    info = {}
    m_rss = re.search(r"(\d+)\s+maximum resident set size", stderr_text)
    if m_rss:
        info["max_rss_bytes"] = int(m_rss.group(1))
        info["max_rss_mb"] = round(int(m_rss.group(1)) / (1024.0 * 1024.0), 2)
    m_fp = re.search(r"(\d+)\s+peak memory footprint", stderr_text)
    if m_fp:
        info["peak_footprint_bytes"] = int(m_fp.group(1))
        info["peak_footprint_mb"] = round(int(m_fp.group(1)) / (1024.0 * 1024.0), 2)
    return info


def run_one(exe: Path, ctr: Path, design_path: Path, out_dir: Path, threads: int, digest: bool = False) -> dict:
    tag = design_path.name.replace(".", "_")
    log_path = out_dir / f"{tag}_1000ops.log"
    time_path = out_dir / f"{tag}_1000ops.time"

    env = os.environ.copy()
    env.pop("DYLD_LIBRARY_PATH", None)
    env["DESIGN_FILE"] = str(design_path)
    env["OMP_STACKSIZE"] = "1G"
    if threads > 0:
        env["OMP_NUM_THREADS"] = str(threads)
        env["HIERBOOL_THREADS"] = str(threads)
    if digest:
        env["MAGPARSER_LAYER_DIGEST"] = "1"

    cmd = f"ulimit -s 65532 && /usr/bin/time -l {exe} {ctr} 64"
    t0 = time.monotonic()
    with open(log_path, "w") as flog, open(time_path, "w") as ftime:
        proc = subprocess.run(
            ["/bin/zsh", "-c", cmd],
            cwd=str(exe.parent if (exe.parent / "ctr_macros.m4").exists() else Path(__file__).resolve().parents[2]),
            env=env,
            stdout=flog,
            stderr=ftime,
        )
    wall_s = time.monotonic() - t0
    stderr_txt = time_path.read_text(errors="replace")
    mem = parse_macos_time_l(stderr_txt)

    # Scan log for ERROR lines and batch/hier/density stats
    n_err = 0
    n_hier = 0
    n_batch = 0
    n_dens = 0
    for ln in stderr_txt.splitlines():
        if ln.startswith("ERROR:") or " ERROR:" in ln:
            n_err += 1
    with open(log_path, "r", errors="replace") as f:
        for ln in f:
            if ln.startswith("ERROR:") or " ERROR:" in ln:
                n_err += 1
            if "hierarchical boolean applied:" in ln:
                n_hier += 1
            if "fused box_select_batch ops=" in ln:
                n_batch += 1
            if ln.startswith("CMP_DENSITY line="):
                n_dens += 1

    res = {
        "design": str(design_path),
        "size_mb": round(design_path.stat().st_size / (1024.0 * 1024.0), 2),
        "exit_code": proc.returncode,
        "wall_seconds": round(wall_s, 2),
        "ops_per_sec": round(1000.0 / max(wall_s, 1e-6), 2),
        "ctr_errors": n_err,
        "hier_ops_applied": n_hier,
        "fused_batches": n_batch,
        "density_checks": n_dens,
        "log": str(log_path),
        **mem,
    }
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--emit-ctr", type=Path, default=Path(__file__).resolve().parent / "sky130_stress_1000.ctr")
    ap.add_argument("--emit-only", action="store_true")
    ap.add_argument("--exe", type=Path, default=Path("/tmp/magparser_opt_build/MAGPARSER.exe"))
    ap.add_argument("--out", type=Path, default=Path("/tmp/vlsi_stress_out"))
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--digest", action="store_true")
    ap.add_argument("--files", nargs="*", default=None)
    args = ap.parse_args()

    ctr_text, counts = build_1000_op_ctr()
    args.emit_ctr.parent.mkdir(parents=True, exist_ok=True)
    args.emit_ctr.write_text(ctr_text)
    print(f"Wrote 1,000-op CTR deck to {args.emit_ctr}: {counts}")
    if args.emit_only:
        return 0

    if not args.exe.exists():
        print(f"ERROR: executable not found: {args.exe}", file=sys.stderr)
        return 1

    args.out.mkdir(parents=True, exist_ok=True)
    files = [Path(p) for p in (args.files if args.files else DEFAULT_HOME_FILES)]
    summary = []
    for fp in files:
        if not fp.exists():
            print(f"SKIP (not found): {fp}")
            continue
        print(f"\n>>> Running 1,000-op stress test on {fp} ({fp.stat().st_size / 1048576.0:.1f} MB) ...")
        sys.stdout.flush()
        r = run_one(args.exe, args.emit_ctr, fp, args.out, args.threads, args.digest)
        summary.append(r)
        print(
            f"    exit={r['exit_code']}  wall={r['wall_seconds']:.2f}s ({r['ops_per_sec']:.1f} ops/s)  "
            f"maxRSS={r.get('max_rss_mb', 'N/A')} MB  footprint={r.get('peak_footprint_mb', 'N/A')} MB  "
            f"hier={r['hier_ops_applied']}  batches={r['fused_batches']}  density={r['density_checks']}  errors={r['ctr_errors']}"
        )
        sys.stdout.flush()

    out_json = args.out / "stress_1000_results.json"
    out_json.write_text(json.dumps({"op_counts": counts, "runs": summary}, indent=2))
    print(f"\nSaved full summary to {out_json}")
    bad = any(r["exit_code"] != 0 or r["ctr_errors"] != 0 for r in summary)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
