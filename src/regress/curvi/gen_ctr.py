#!/usr/bin/env python3
# gen_ctr.py AUG.oas OUTDIR "L1 L2 ..." "d1 d2 ..." > run.ctr   (layers L/0, distances in um)
import sys
aug, out, layers, dists = sys.argv[1], sys.argv[2], sys.argv[3].split(), sys.argv[4].split()
p = print
p("program MORPH"); p(f"var temp_folder {out}/tmp/"); p("var temporary_layers 2"); p("var anyangle 1")
p(f"decl design d = {aug}"); p("decl memory m = nothing"); p("exec init m:nothing")
for L in layers:
    A, B, F = f"d:{L}:0", f"d:{int(L)+100}:0", f"d:{int(L)+200}:0"
    # BBOX NOT curve (exact: curve becomes a hole cycle of the box)
    p(f"exec run m:bn_{L} = {B} @ {A}")
    p(f"exec run m:id_bnand_{L} = m:bn_{L} * {A}")                   # must be empty
    p(f"exec run m:t_bnor_{L} = m:bn_{L} + {A}")
    p(f"exec run m:id_bnor_{L} = m:t_bnor_{L} ^ {B}")                # must be empty
    # EXTENT of the curvilinear layer == its drawn bbox (exact)
    p(f"exec run m:ext_{L} = {A} EXTENT m:nothing")
    p(f"exec run m:id_ext_{L} = m:ext_{L} ^ {B}")
    p(f"exec run m:z = m:id_ext_{L} ASSERT_ZERO m:nothing")
    p(f"exec run m:bnx_{L} = m:ext_{L} @ {A}")                       # BBOX(EXTENT) NOT curve
    p(f"exec run m:id_bnx_{L} = m:bnx_{L} ^ m:bn_{L}")
    p(f"exec run m:z = m:id_bnx_{L} ASSERT_ZERO m:nothing")
    p(f"exec oasout m:bn_{L} {out}/L{L}_bn.oas 1 0")
    # our exact union of A (bbox AND A), so GROW/SHRINK can be checked against KLayout sizing of the
    # same exact input (KLayout's own merge of overlapping rotated raw shapes snaps differently)
    p(f"exec run m:au_{L} = {B} * {A}")
    p(f"exec oasout m:au_{L} {out}/L{L}_A.oas 1 0")
    p(f"exec oasout m:id_bnand_{L} {out}/L{L}_id_bnand.oas 1 0")
    p(f"exec oasout m:id_bnor_{L} {out}/L{L}_id_bnor.oas 1 0")
    for k, d in enumerate(dists):
        s = f"{L}_{k}"
        p(f"exec run m:g_{s} = {A} GROW m:nothing {d}")
        p(f"exec run m:s_{s} = {A} SHRINK m:nothing {d}")
        p(f"exec run m:ou_{s} = m:g_{s} SHRINK m:nothing {d}")          # OVERUNDER (closing)
        p(f"exec run m:uo_{s} = m:s_{s} GROW m:nothing {d}")            # UNDEROVER (opening)
        p(f"exec run m:id_gsub_{s} = {A} @ m:g_{s}")                    # A <= GROW(A): empty
        p(f"exec run m:id_ssub_{s} = m:s_{s} @ {A}")                    # SHRINK(A) <= A: empty
        p(f"exec run m:id_ousub_{s} = {A} @ m:ou_{s}")                  # A <= closing (up to snap)
        p(f"exec run m:id_uosub_{s} = m:uo_{s} @ {A}")                  # opening <= A (up to snap)
        p(f"exec run m:id_ouidem_{s} = m:uo_{s} @ m:ou_{s}")           # opening <= closing
        # duality: SHRINK(A) == F NOT GROW(F NOT A)
        p(f"exec run m:c_{s} = {F} @ {A}")
        p(f"exec run m:gc_{s} = m:c_{s} GROW m:nothing {d}")
        p(f"exec run m:sd_{s} = {F} @ m:gc_{s}")
        p(f"exec run m:id_dual_{s} = m:sd_{s} ^ m:s_{s}")
        for idn in ("gsub", "ssub", "ousub", "uosub", "ouidem", "dual"):
            p(f"exec run m:z = m:id_{idn}_{s} ASSERT_THIN m:nothing 1")
            p(f"exec oasout m:id_{idn}_{s} {out}/L{L}_id_{idn}_{k}.oas 1 0")
        for nm in ("g", "s", "ou", "uo"):
            p(f"exec oasout m:{nm}_{s} {out}/L{L}_{nm}_{k}.oas 1 0")
p("end")
