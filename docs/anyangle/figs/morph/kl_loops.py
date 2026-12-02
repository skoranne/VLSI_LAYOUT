import pya
def loops_region(o):
    # MAGPARSER_OAS_LOOPS export: exact boundary loops (outer on 1/0, holes on 1/1). The loops never
    # cross, so the layer is their even-odd fill: points inside an odd number of loops (an island
    # inside a hole inside an outer loop is covered 3 times). wc = number of loops covering a point.
    R = pya.Region()
    for dt in (0, 1):
        li = o.find_layer(1, dt)
        if li is not None:
            for c in o.top_cells(): R.insert(pya.Region(c.begin_shapes_rec(li)))
    # R.merged(False, k) keeps wc >= max(k, 1); odd counts are wc in [k, k+1) for k = 1, 3, 5, ...
    out = pya.Region(); k = 1
    while True:
        a = R.merged(False, k)
        if a.is_empty(): break
        out = out + (a - R.merged(False, k + 1))
        k += 2
    return out.merged()

def loops_shifted(o, delta):
    # The loop layer with every loop moved by delta before anything is merged: outer loops sized by
    # delta, hole loops by -delta, each on its own (merged_semantics off), then the even-odd fill.
    # delta = -1 opens every sub-dbu gap between loops (KLayout's merge would close it): a sound
    # lower bound for the 1-dbu envelope of a monotone operation.
    parts = pya.Region()
    for dt, s in ((0, delta), (1, -delta)):
        li = o.find_layer(1, dt)
        if li is None: continue
        r = pya.Region()
        for c in o.top_cells(): r.insert(pya.Region(c.begin_shapes_rec(li)))
        r.merged_semantics = False
        q = r.sized(s); q.merged_semantics = False
        parts.insert(q)
    out = pya.Region(); k = 1
    while True:
        a = parts.merged(False, k)
        if a.is_empty(): break
        out = out + (a - parts.merged(False, k + 1))
        k += 2
    return out.merged()
