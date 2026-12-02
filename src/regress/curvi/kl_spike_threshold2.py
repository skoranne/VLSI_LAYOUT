import pya, math
d = 300
for L in (500, 2300, 10000, 50000):
    row = []
    for w in range(1, 60):
        R = pya.Region(pya.Polygon([pya.Point(0, 0), pya.Point(-L, -w), pya.Point(-L, w)]))
        gx = R.sized(d).bbox().right
        if gx > d // 2:
            h = math.atan2(w, L); row.append("first_full w=%d half_angle=%.4fdeg sin(2h)=%.6f reach=%d" % (w, math.degrees(h), math.sin(2*h), gx)); break
        row.append("w=%d:%d" % (w, gx))
    print("L=%d" % L, row[-3:])
for d in (50, 300, 3000):
    L = 2300
    for w in range(1, 400):
        R = pya.Region(pya.Polygon([pya.Point(0, 0), pya.Point(-L, -w), pya.Point(-L, w)]))
        if R.sized(d).bbox().right > d // 2: print("d=%d L=%d first_full w=%d" % (d, L, w)); break
