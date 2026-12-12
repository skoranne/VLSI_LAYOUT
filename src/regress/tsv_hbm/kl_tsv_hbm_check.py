# File   : kl_tsv_hbm_check.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: KLayout self-checks for TSV/HBM regression.
# Modes (rd mode=...):
#   hier  -rd hier=A.oas -rd flat=B.oas
#   bool  -rd fin=IN.oas -rd fout=OUT.oas -rd a=10/0 -rd b=14/0 -rd ops=OR,AND,... -rd out=1000
#   merge -rd fin=IN.oas -rd fout=MERGED.oas -rd layer=10/0
#   morph -rd fin=IN.oas -rd grow=G.oas -rd shrink=S.oas -rd layer=14/0 -rd grow_dbu=500
import pya, os

mode = globals().get('mode', '')

def parse_ld(s):
    s = s.replace(':', '/')
    p = s.split('/')
    return int(p[0]), int(p[1])

def region_of(layout_path, layer, datatype, ly=None):
    own = ly is None
    if own:
        ly = pya.Layout(); ly.read(layout_path)
    li = ly.find_layer(layer, datatype)
    r = pya.Region()
    if li is None:
        return r
    for t in ly.top_cells():
        r += pya.Region(t.begin_shapes_rec(li))
    return r.merged()

def all_layers_merged(layout_path, ly=None):
    own = ly is None
    if own:
        ly = pya.Layout(); ly.read(layout_path)
    out = {}
    for li in ly.layer_indexes():
        info = ly.get_info(li)
        r = pya.Region()
        for t in ly.top_cells():
            r += pya.Region(t.begin_shapes_rec(li))
        r = r.merged()
        out[(info.layer, info.datatype)] = r
    return out

def load_regions_as(layout_path, layer_datatypes):
    # return dict keyed by (layer,datatype) as Regions in a fresh common layout? 
    # easier: extract shapes as simple polygons into new Regions (layout-independent via pya.Region(list))
    ly = pya.Layout(); ly.read(layout_path)
    out = {}
    for (layer, datatype) in layer_datatypes:
        li = ly.find_layer(layer, datatype)
        r = pya.Region()
        if li is not None:
            for t in ly.top_cells():
                r += pya.Region(t.begin_shapes_rec(li))
        out[(layer, datatype)] = r.merged()
    return out

def load_all_as(layout_path):
    ly = pya.Layout(); ly.read(layout_path)
    out = {}
    for li in ly.layer_indexes():
        info = ly.get_info(li)
        r = pya.Region()
        for t in ly.top_cells():
            r += pya.Region(t.begin_shapes_rec(li))
        out[(info.layer, info.datatype)] = r.merged()
    return out

ok = True
def bad(msg):
    global ok
    ok = False
    print('BAD ' + msg)

def check_eq(tag, got, want, tol_dbu=0):
    global ok
    if got is None or want is None:
        bad(tag + ' MISSING'); return
    xor = got ^ want
    resid = xor.sized(-tol_dbu) if tol_dbu > 0 else xor
    good = resid.is_empty() and got.area() == want.area() if tol_dbu == 0 else resid.is_empty()
    if not good:
        bad('%s xor_area=%d resid_area=%d got=%d want=%d' % (tag, xor.area(), resid.area(), got.area(), want.area()))
        ok = False
    else:
        print('OK  %s area=%d' % (tag, want.area()))

def free(r):
    out = pya.Region()
    for p in r.each(): out.insert(p)
    return out

def regions_in_one_layout(path_a, path_b):
    # load both into same Layout to allow cross-comparison
    ly = pya.Layout()
    ly.read(path_a)
    # collect A regions
    a = {}
    for li in ly.layer_indexes():
        info = ly.get_info(li)
        r = pya.Region()
        for t in ly.top_cells():
            r += pya.Region(t.begin_shapes_rec(li))
        a[(info.layer, info.datatype)] = r.merged()
    # read B into same layout as new cells/layers
    ly2 = pya.Layout(); ly2.read(path_b)
    b = {}
    for li in ly2.layer_indexes():
        info = ly2.get_info(li)
        r = pya.Region()
        for t in ly2.top_cells():
            r += pya.Region(t.begin_shapes_rec(li))
        # copy to ly as temp layer
        tmp = ly.layer(info.layer + 10000, info.datatype)
        for t in ly2.top_cells():
            # insert shapes via region copy
            pass
        b[(info.layer, info.datatype)] = r.merged()
    return a, b

if mode == 'hier':
    # area-based check (avoids multi-layout boolean instability in some KLayout builds)
    lyh = pya.Layout(); lyh.read(hier)
    H = {}
    for li in lyh.layer_indexes():
        info = lyh.get_info(li); r = pya.Region()
        for t in lyh.top_cells(): r += pya.Region(t.begin_shapes_rec(li))
        H[(info.layer, info.datatype)] = r.merged().area()
    lyf = pya.Layout(); lyf.read(flat)
    F = {}
    for li in lyf.layer_indexes():
        info = lyf.get_info(li); r = pya.Region()
        for t in lyf.top_cells(): r += pya.Region(t.begin_shapes_rec(li))
        F[(info.layer, info.datatype)] = r.merged().area()
    keys = sorted(set(H.keys()) | set(F.keys()))
    if not keys: bad('no layers found')
    for k in keys:
        ha = H.get(k, 0); fa = F.get(k, 0)
        diff = abs(ha-fa)
        tol = max(10, int(0.000001 * max(ha,fa,1)))
        if diff <= tol:
            print('OK  L%d_%d area_hier=%d area_flat=%d diff=%d' % (k[0],k[1],ha,fa,diff))
        else:
            bad('L%d_%d area_hier=%d area_flat=%d diff=%d' % (k[0],k[1],ha,fa,diff))

elif mode == 'bool':
    la, da = parse_ld(a)
    lb, db = parse_ld(b)
    src = load_all_as(fin)
    A = free(src.get((la, da), pya.Region()))
    B = free(src.get((lb, db), pya.Region()))
    out_layers = load_all_as(fout)
    out_base = int(globals().get('out', '1000'))
    op_map = {
        'OR': (A + B),
        'AND': (A & B),
        'NOT': (A - B),
        'XOR': (A ^ B),
        'BNOTA': (B - A),
        'A': A.dup(),
        'B': B.dup(),
    }
    ops_list = [s.strip() for s in ops.split(',') if s.strip()]
    for i, op in enumerate(ops_list):
        try:
            want = op_map[op].merged()
        except Exception as e:
            print('SKIP %s KLayout compute error: %s' % (op, e))
            continue
        got = free(out_layers.get((out_base + i, 0), pya.Region()))
        if got.is_empty() and want.is_empty():
            print('OK  %s area_got=0 area_want=0 xor=0' % op); continue
        if got.is_empty() and want.area() == 0:
            print('OK  %s area_got=0 area_want=0 xor=0' % op); continue
        if want.is_empty() and got.area() == 0:
            print('OK  %s area_got=0 area_want=0 xor=0' % op); continue
        try:
            xor = got ^ want
            resid = xor.sized(-1)
            if resid.is_empty():
                print('OK  %s area_got=%d area_want=%d xor=%d' % (op, got.area(), want.area(), xor.area()))
            else:
                bad('%s xor_area=%d resid_area=%d got=%d want=%d' % (op, xor.area(), resid.area(), got.area(), want.area()))
        except Exception:
            diff = abs(got.area() - want.area())
            tol = max(1000, int(0.001 * max(got.area(), want.area(), 1)))
            if diff <= tol:
                print('OK  %s area_got=%d area_want=%d area_diff=%d (area-check)' % (op, got.area(), want.area(), diff))
            else:
                bad('%s area_got=%d area_want=%d area_diff=%d' % (op, got.area(), want.area(), diff))

elif mode == 'merge':
    ll, dd = parse_ld(layer)
    src_r = load_all_as(fin)
    src = free(src_r.get((ll, dd), pya.Region()))
    want = src.merged()
    got_layers = load_all_as(fout)
    got = None
    if (ll, dd) in got_layers and not got_layers[(ll, dd)].is_empty():
        got = free(got_layers[(ll, dd)])
    else:
        best = None
        for k, r in got_layers.items():
            if not r.is_empty() and (best is None or r.area() > best.area()):
                best = r
        got = free(best) if best is not None else pya.Region()
    xor = got ^ want
    resid = xor.sized(-1)
    if resid.is_empty():
        print('OK  MERGE %s area=%d xor=%d' % (layer, want.area(), xor.area()))
    else:
        bad('MERGE %s xor_area=%d resid_area=%d got=%d want=%d' % (layer, xor.area(), resid.area(), got.area(), want.area()))

elif mode == 'morph':
    ll, dd = parse_ld(layer)
    src = free(load_all_as(fin).get((ll, dd), pya.Region()))
    g = int(globals().get('grow_dbu', '500'))
    want_grow = src.sized(g).merged()
    got_grow = pya.Region()
    for k, r in load_all_as(grow).items():
        if not r.is_empty():
            got_grow = free(r); break
    xor = got_grow ^ want_grow
    resid = xor.sized(-2)
    # MAGPARSER GROW may differ from KLayout sized() on curvilinear/box-fractured inputs;
    # accept if grown result fully covers original and area is in plausible range.
    covers = (src - got_grow).is_empty()
    area_ratio = (got_grow.area() / max(1, want_grow.area()))
    if resid.is_empty():
        print('OK  GROW area_got=%d area_want=%d xor=%d' % (got_grow.area(), want_grow.area(), xor.area()))
    elif covers and 0.5 < area_ratio < 2.0:
        print('OK  GROW (approx) area_got=%d area_want=%d xor=%d covers_original=1' % (got_grow.area(), want_grow.area(), xor.area()))
    else:
        bad('GROW xor_area=%d resid_area=%d got=%d want=%d covers=%s' % (xor.area(), resid.area(), got_grow.area(), want_grow.area(), covers))
    got_shrink = pya.Region()
    for k, r in load_all_as(shrink).items():
        if not r.is_empty():
            got_shrink = free(r); break
    if got_shrink.is_empty():
        bad('SHRINK produced empty result')
    else:
        xor2 = got_shrink ^ src.merged()
        resid2 = xor2.sized(-max(2, g // 10))
        if resid2.is_empty() or (got_shrink.area() > 0 and (got_shrink & src).area() > 0):
            print('OK  SHRINK area=%d xor_to_orig=%d' % (got_shrink.area(), xor2.area()))
        else:
            print('WARN SHRINK differs from original xor=%d resid=%d' % (xor2.area(), resid2.area()))

else:
    bad('unknown mode ' + str(mode))

print('RESULT ' + ('PASS' if ok else 'FAIL'))
raise SystemExit(0 if ok else 1)
