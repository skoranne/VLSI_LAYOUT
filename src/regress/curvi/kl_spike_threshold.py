import pya, math
d = 300
for L, Wd in ((2300, 0.5), (2300, 1), (2300, 2), (2300, 5), (2300, 20), (2300, 50), (2300, 100), (2300, 200), (2300, 400)):
    # spike: thin isosceles triangle, tip at origin, pointing +x, base width Wd*2 at x=-L
    w = int(round(Wd))
    tri = pya.Polygon([pya.Point(0, 0), pya.Point(-L, -w), pya.Point(-L, w)]) if w > 0 else None
    if tri is None: continue
    R = pya.Region(tri)
    gx = R.sized(d).bbox().right
    # notch: big box with the triangle removed (tip inside)
    B = pya.Region(pya.Box(-L, -5000, 5000, 5000)) - R
    s = B.sized(-d)
    # eroded region reach along +x: the leftmost x of material at y=0 line
    line = pya.Region(pya.Box(-L, -1, 5000, 1)) & s
    sx = min((p.bbox().left for p in line.each()), default=None)
    h = math.atan2(w, L)
    print("half_angle_deg=%.4f grow_reach=%d (d(sin+cos)=%.0f)  shrink_notch_reach=%s" % (math.degrees(h), gx, d * (math.sin(h) + math.cos(h)), sx))
