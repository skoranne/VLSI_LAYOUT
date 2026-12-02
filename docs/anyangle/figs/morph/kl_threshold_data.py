# klayout -b -r kl_threshold_data.py -rd out=threshold.csv : KLayout Region.sized tip reach of thin
# isosceles spikes (tip at the origin, length L, half base w) for d = 300 dbu.
import pya, math
d = 300
with open(out, "w") as f:
    f.write("L,w,half_angle_deg,sin_turn,reach_grow,mode2_formula\n")
    for L in (500, 2300, 10000):
        for w in sorted(set(list(range(1, 80)) + [100, 150, 200, 300, 400, 600, 800])):
            if w >= L: continue
            R = pya.Region(pya.Polygon([pya.Point(0, 0), pya.Point(-L, -w), pya.Point(-L, w)]))
            h = math.atan2(w, L)
            f.write("%d,%d,%.6f,%.6f,%d,%.1f\n" % (L, w, math.degrees(h), math.sin(2 * h), R.sized(d).bbox().right, d * (math.sin(h) + math.cos(h))))
