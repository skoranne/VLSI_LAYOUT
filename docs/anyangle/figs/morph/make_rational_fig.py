#!/usr/bin/env python3
"""Figure for the fused OVERUNDER/UNDEROVER section of ch04b_morph_validation.tex.

  make_rational_fig.py extract WORK KSWEEP   # WORK = run_rational.sh work dir, KSWEEP = k-sweep table
  make_rational_fig.py                       # rational_fused.json -> fig_morph_rational.pdf

rational_fused.json keeps exactly what the figure needs: the input, the exact (CGAL) OU/UO, MAGPARSER's plain
chain and its fused result (default k), per-case tube violations, the k sweep of the fused OU, and the vertices
of the rosette tip before the snap-kink rule (k = 256, measured, see the text).
"""
import json, os, sys, re
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "rational_fused.json")

if len(sys.argv) > 1 and sys.argv[1] == "extract":
    W, KS = sys.argv[2], sys.argv[3]
    out = {"cases": {}, "tube": {}, "ksweep": {}}
    for c in ("gap_open_d100", "slot_open_d100", "rosette_d500"):
        C = json.load(open(os.path.join(W, c + "_c.json"))); G = json.load(open(os.path.join(W, "gold_" + c + ".json")))
        out["cases"][c] = {"A": C["A"], "gold_ou": G["ou"], "gold_uo": G["uo"],
                           "chain_ou": C["cands"]["ours"]["ou"], "chain_uo": C["cands"]["ours"]["uo"],
                           "fused_ou": C["cands"]["fused"]["ou"], "fused_uo": C["cands"]["fused"]["uo"]}
        k16 = os.path.join(W, c + "_K16", "c.json")
        if os.path.exists(k16):
            out["cases"][c]["fused16_ou"] = json.load(open(k16))["cands"]["fused"]["ou"]
    for f in sorted(os.listdir(W)):
        m = re.match(r"(.*)_c\.json$", f)
        if not m: continue
        c = m.group(1); out["tube"][c] = {}
        for line in open(os.path.join(W, c, "gold.log")):
            t = re.match(r"\s+(ours|kl|klst|fused)\s+(g|s|ou|uo)\s.*tube\(H=\S+\): (PASS|FAIL) \[out=([0-9.]+) in=([0-9.]+)\]", line)
            if t:
                out["tube"][c]["%s_%s" % (t.group(1), t.group(2))] = float(t.group(4)) + float(t.group(5))
    for line in open(KS):
        t = re.match(r"(\S+) K=(\d+) dA=\S+ \S+ out=([0-9.]+) in=([0-9.]+)", line)
        if t:
            out["ksweep"].setdefault(t.group(1), []).append([int(t.group(2)), float(t.group(3)) + float(t.group(4))])
    # rosette left tip of the fused UNDEROVER before the snap-kink rule (k = 256), from the loop export
    out["rosette_tip_before"] = [[-13709, -687], [-14575, -177], [-14561, 224], [-14129, 440], [-13308, 923]]
    json.dump(out, open(DATA, "w"))
    print("wrote", DATA); sys.exit(0)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MPoly
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "savefig.bbox": "tight"})
D = json.load(open(DATA))
C_IN, C_GOLD, C_CHAIN, C_FUSED, C_K16 = "#bbbbbb", "#2a9d3a", "#d0451b", "#1f5fbf", "#9467bd"


def rings(ax, R, **kw):
    lab = kw.pop("label", None)
    for i, r in enumerate(R):
        ax.add_patch(MPoly(r, closed=True, label=lab if i == 0 else None, **kw))


def panel(ax, c, op, win, title, k16=False, before=None):
    X = D["cases"][c]
    rings(ax, X["A"], fc="#e4e4e4", ec="#888888", lw=0.5, label="input A")
    rings(ax, X["gold_" + op], fc="none", ec=C_GOLD, lw=3.0, alpha=0.5, label="exact (CGAL)")
    rings(ax, X["chain_" + op], fc=C_CHAIN, ec=C_CHAIN, lw=1.0, ls="--", alpha=0.25,
          label="chain, rounded intermediate (filled)")
    if k16 and "fused16_" + op in X:
        rings(ax, X["fused16_" + op], fc="none", ec=C_K16, lw=1.0, ls=":", label="fused, k = 16")
    if before:
        ax.plot([p[0] for p in before], [p[1] for p in before], color=C_K16, lw=1.0, ls=":",
                label="fused k = 256, before kink rule")
    rings(ax, X["fused_" + op], fc="none", ec=C_FUSED, lw=1.0, label="fused, k = 1024")
    ax.set_xlim(win[0], win[1]); ax.set_ylim(win[2], win[3]); ax.set_aspect("equal")
    ax.set_title(title); ax.tick_params(labelsize=6); ax.set_xlabel("dbu", fontsize=6)
    ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))


fig, axs = plt.subplots(2, 2, figsize=(10, 8.6))
panel(axs[0, 0], "gap_open_d100", "ou", (-600, 2100, -200, 2300),
      "(a) gap_open, OVERUNDER d = 100\nexact gap 200.2 dbu: the closing keeps it")
axs[0, 0].legend(loc="upper left", fontsize=6)
panel(axs[0, 1], "slot_open_d100", "ou", (0, 420, 560, 980),
      "(b) slot_open, OVERUNDER d = 100: slot end (zoom)", k16=True)
axs[0, 1].legend(loc="lower right", fontsize=6)
panel(axs[1, 0], "rosette_d500", "uo", (-14800, -13800, -620, 620),
      "(c) rosette, UNDEROVER d = 500: lens tip (zoom)", before=D["rosette_tip_before"])
axs[1, 0].legend(loc="lower right", fontsize=6)
ax = axs[1, 1]
for c, mk, lab in (("slot_open_d100", "o-", "slot_open (slot 200.2, d = 100)"),
                   ("gap_open_d100", "s-", "gap_open (gap 200.2, d = 100)")):
    v = D["ksweep"][c]
    ax.plot([k for k, _ in v], [max(a, 0.5) for _, a in v], mk, ms=4, label=lab)
ax.set_xscale("log", base=2); ax.set_yscale("log")
ax.axhline(0.5, color="k", lw=0.6, ls=":"); ax.text(1.1, 0.6, "inside the tube (plotted at 0.5)", fontsize=6)
ax.set_xlabel("grid refinement k of the fused intermediate"); ax.set_ylabel("tube violation, dbu$^2$ (out + in)")
ax.set_title("(d) fused OVERUNDER vs the exact result, by k"); ax.grid(alpha=0.3); ax.legend(fontsize=6)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "fig_morph_rational.pdf"))
print("wrote fig_morph_rational.pdf")
