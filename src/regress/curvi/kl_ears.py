import pya
def _ears(pts):
    # drop micro ears (both edges <= 2 dbu, |cross| <= 1, turn > 90 deg), the same rule as trap_morph drop_micro_ears
    ch = True
    while ch and len(pts) > 3:
        ch = False; out = []
        n = len(pts)
        for i in range(n):
            a = out[-1] if out else pts[-1]; b = pts[i]; c = pts[(i + 1) % n]
            e1 = (b[0] - a[0], b[1] - a[1]); e2 = (c[0] - b[0], c[1] - b[1])
            if len(pts) - (i - len(out)) > 3 and e1[0]**2 + e1[1]**2 <= 4 and e2[0]**2 + e2[1]**2 <= 4 and abs(e1[0]*e2[1] - e1[1]*e2[0]) <= 1 and e1[0]*e2[0] + e1[1]*e2[1] < 0:
                ch = True
            else:
                out.append(b)
        pts = out
    return pts
def deear(R):
    o = pya.Region()
    for p in R.merged().each():
        q = pya.Polygon([pya.Point(*v) for v in _ears([(v.x, v.y) for v in p.each_point_hull()])], True)
        for h in range(p.holes()):
            hp = _ears([(v.x, v.y) for v in p.each_point_hole(h)])
            q.insert_hole([pya.Point(*v) for v in hp], True)
        o.insert(q)
    return o
