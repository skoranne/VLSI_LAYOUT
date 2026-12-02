#!/usr/bin/env python3
"""Figures for docs/anyangle/ch04b_morph_validation.tex (any-angle morphology vs KLayout).

Inputs (all in this directory, produced by the experiments; see README.md):
  cases.json      clipped polygons of the documented corner cases (dump_cases.py, KLayout 0.30.11)
  threshold.csv   KLayout tip reach of thin spikes (kl_threshold_data.py)
  tip_final.txt   MAGPARSER tip reach of the tips.oas triangles (src/regress/curvi/tip/run_tip.sh)
  summary.json    verdict counts and per-design results of the design sweep (summarize.py)
Writes fig_morph_*.pdf next to this script.
"""
import json, math, os, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly, PathPatch
from matplotlib.path import Path

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "figure.dpi": 150, "savefig.bbox": "tight"})

C_IN, C_OURS, C_OLD, C_KL = "#bbbbbb", "#1f5fbf", "#d0451b", "#2a9d3a"


def poly_path(p):
    verts, codes = [], []
    for ring in [p["hull"]] + p["holes"]:
        if len(ring) < 3:
            continue
        verts += [tuple(v) for v in ring] + [tuple(ring[0])]
        codes += [Path.MOVETO] + [Path.LINETO] * (len(ring) - 1) + [Path.CLOSEPOLY]
    return Path(verts, codes) if verts else None


def draw(ax, polys, fc="none", ec="k", lw=1.0, ls="-", alpha=1.0, label=None, z=1):
    first = True
    for p in polys:
        path = poly_path(p)
        if path is None:
            continue
        ax.add_patch(PathPatch(path, fc=fc, ec=ec, lw=lw, ls=ls, alpha=alpha, zorder=z,
                               label=label if first else None))
        first = False


def frame(ax, w, title):
    ax.set_xlim(-w, w); ax.set_ylim(-w, w); ax.set_aspect("equal")
    ax.set_title(title); ax.tick_params(labelsize=6)
    ax.set_xlabel("dbu", fontsize=6)


def case_panel(ax, case, title, inlabel="input A"):
    L = case["layers"]; w = case["win"]
    draw(ax, L["A"], fc=C_IN, ec="#888888", lw=0.5, label=inlabel, z=1)
    draw(ax, L["kl"], ec=C_KL, lw=2.4, alpha=0.55, label="KLayout reference", z=2)
    draw(ax, L["before"], ec=C_OLD, lw=1.0, ls="--", label="before", z=3)
    draw(ax, L["after"], ec=C_OURS, lw=1.0, label="after (this branch)", z=4)
    frame(ax, w, title)


def fig_cases(cases):
    specs = [("kink", "(a) 1-dbu kinks: closing notch\nPersian f6 L1, OU d=0.25 um", "input A"),
             ("farmiter", "(b) far miter of near-parallel edges\nPersian f6 L6, GROW d=1 um (zoom)", "input A"),
             ("ear", "(c) 1-dbu spike (ear)\nPersian f8 L2, UO step d=4 um", "our SHRINK(A)"),
             ("notch", "(d) near-reversal tip (zoom on the tip)\nhatch_mixed_edges, GROW d=4 um", "input A"),
             ("slit", "(e) 1-dbu slit cut through\nSDT16S 7 deg L2, OU step d=0.3 um", "our GROW(A)")]
    fig, axs = plt.subplots(2, 3, figsize=(10.5, 7.2))
    axs = axs.ravel()
    for ax, (k, t, inl) in zip(axs, specs):
        case_panel(ax, cases[k], t, inl)
    axs[0].legend(loc="lower left", fontsize=6, framealpha=0.9)
    # (f) the ear itself: trapezoids around it, both mirror sides
    ax = axs[5]
    for key, dx, lab in (("earzoom", 0, "x = +229544:\nKLayout's merge drops the ear"),
                         ("earzoomR", 12, "x = -229544 (mirrored):\nKLayout's merge keeps it")):
        c = cases[key]
        for p in c["layers"]["traps"]:
            h = [[v[0] + dx if key == "earzoom" else -v[0] + dx, v[1]] for v in p["hull"]]
            ax.add_patch(MPoly(h, closed=True, fc="#9ecae1", ec="#08519c", lw=0.8, alpha=0.6))
        ax.text(dx, -4.9, lab, ha="center", va="top", fontsize=5.5)
    ax.set_xlim(-6, 18); ax.set_ylim(-7.5, 5); ax.set_aspect("equal")
    ax.set_title("(f) the ear: three trapezoids of SHRINK(A)\n(right panel mirrored)")
    ax.tick_params(labelsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig_morph_cases.pdf"))


def fig_needle(cases):
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.6))
    specs = ((axs[0], "needle", "traps", "(a) exact trapezoids of our GROW output"),
             (axs[1], "needlezoom", "traps", "(b) zoom on the base of the gap"),
             (axs[2], "needlezoom", "klmerge", "(c) the same after KLayout's merge"))
    for ax, case, key, t in specs:
        c = cases[case]
        if key == "traps":
            for p in c["layers"][key]:
                ax.add_patch(MPoly(p["hull"], closed=True, fc="#9ecae1", ec="#08519c", lw=0.8, alpha=0.7))
        else:
            draw(ax, c["layers"][key], fc="#c7e9c0", ec=C_KL, lw=0.8)
        frame(ax, c["win"], t)
    axs[0].annotate("99 dbu$^2$ needle gap", xy=(-110, 50), xytext=(-250, 190),
                    fontsize=6, arrowprops=dict(arrowstyle="->", lw=0.6))
    axs[1].annotate("bases 1 dbu apart", xy=(0.5, -3), xytext=(1.5, -5.2), fontsize=6,
                    arrowprops=dict(arrowstyle="->", lw=0.6))
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig_morph_needle.pdf"))


def fig_overview(cases):
    c = cases["overview"]; L = c["layers"]; w = c["win"]
    fig, ax = plt.subplots(figsize=(5.2, 5.2))
    draw(ax, L["g"], fc="#deebf7", ec=C_OURS, lw=0.6, label="GROW 4 um")
    draw(ax, L["A"], fc=C_IN, ec="#555555", lw=0.4, label="A (ROSETTE)")
    draw(ax, L["s"], fc="#fdd0a2", ec=C_OLD, lw=0.5, label="SHRINK 4 um")
    draw(ax, L["uo"], ec="k", lw=0.5, ls=":", label="UNDEROVER 4 um")
    frame(ax, w, "Persian f6, layer 1, d = 4 um (engine output)")
    ax.legend(loc="upper right", fontsize=6)
    fig.savefig(os.path.join(HERE, "fig_morph_overview.pdf"))


def fig_reach():
    rows = list(csv.DictReader(open(os.path.join(HERE, "threshold.csv"))))
    tips = []
    for line in open(os.path.join(HERE, "tip_final.txt")):
        f = dict(t.split("=") for t in line.split()[1:])
        tips.append((int(f["a"]), int(f["our_reach"])))
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.4))
    ax = axs[0]
    a = [t[0] for t in tips if t[0] <= 91]
    d = 1000.0
    hh = [math.radians(x / 2) for x in range(2, 92)]
    ax.plot([math.degrees(h) * 2 for h in hh], [d * (math.sin(h) + math.cos(h)) for h in hh], color=C_KL, lw=2.4,
            alpha=0.55, label="KLayout mode 2: d(sin h + cos h)")
    ax.axhline(math.sqrt(2) * d, color=C_OLD, ls="--", lw=1, label="before: constant sqrt(2) d")
    ax.plot(a, [t[1] for t in tips if t[0] <= 91], "o", color=C_OURS, ms=4, label="engine (this branch)")
    ax.set_xlabel("tip angle 2h (deg)"); ax.set_ylabel("GROW tip reach (dbu), d = 1000")
    ax.set_title("(a) sharp-corner tip reach"); ax.legend(fontsize=6); ax.grid(alpha=0.3)
    ax = axs[1]
    for L, mk in (("500", "s"), ("2300", "o"), ("10000", "^")):
        r = [x for x in rows if x["L"] == L]
        ax.semilogx([float(x["sin_turn"]) for x in r], [int(x["reach_grow"]) for x in r], mk, ms=3,
                    label="KLayout, spike length %s" % L)
    ax.axvline(0.01, color="k", lw=0.8, ls=":")
    ax.text(0.0105, 150, "|sin turn| = 0.01", fontsize=6)
    ax.set_xlabel("|sin(turn)| at the spike tip"); ax.set_ylabel("tip reach (dbu), d = 300")
    ax.set_title("(b) near-reversal rule: no extension below 0.01"); ax.legend(fontsize=6); ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig_morph_reach.pdf"))


def fig_results(summary):
    checks = ["bn", "bn_and_A", "bn_or_A_xor_B", "g", "s", "ou_step", "uo_step", "g_raw", "s_raw", "ou", "uo"]
    verdicts = [("OK", "#2a9d3a"), ("THIN", "#9ad0a0"), ("ENV", "#f2c14e"), ("BAD", "#d0451b")]
    cnt = summary["counts"]
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw={"width_ratios": [3, 2]})
    ax = axs[0]
    bottom = [0] * len(checks)
    for v, col in verdicts:
        vals = [cnt.get(c, {}).get(v, 0) for c in checks]
        ax.bar(range(len(checks)), vals, bottom=bottom, color=col, label=v)
        bottom = [b + x for b, x in zip(bottom, vals)]
    ax.set_xticks(range(len(checks))); ax.set_xticklabels(checks, rotation=35, ha="right")
    ax.set_ylabel("checks"); ax.set_title("(a) final sweep, %d designs: verdicts per check" % len(summary["designs"]))
    ax.legend(fontsize=6, ncol=4)
    ax.axvline(6.5, color="k", lw=0.6, ls=":"); ax.text(6.7, max(bottom) * 0.92, "informational", fontsize=6)
    ax = axs[1]
    st = summary["stages"]
    ax.bar(range(len(st)), [s["bad"] for s in st], color=["#d0451b" if s["bad"] else "#2a9d3a" for s in st])
    for i, s in enumerate(st):
        ax.text(i, s["bad"] + 1, str(s["bad"]), ha="center", fontsize=7)
    ax.set_xticks(range(len(st))); ax.set_xticklabels([s["label"] for s in st], rotation=30, ha="right", fontsize=6)
    ax.set_ylabel("BAD single-step checks (g, s, ou_step, uo_step)")
    ax.set_title("(b) progression")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig_morph_results.pdf"))


if __name__ == "__main__":
    cases = json.load(open(os.path.join(HERE, "cases.json")))
    summary = json.load(open(os.path.join(HERE, "summary.json")))
    fig_cases(cases); fig_needle(cases); fig_overview(cases); fig_reach(); fig_results(summary)
    print("wrote", sorted(f for f in os.listdir(HERE) if f.startswith("fig_morph_")))
