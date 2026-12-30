# KLayout (Python): a flat stepped array for the orbit regression.  One die of random boxes on 1/0
# and 2/0 (overlapping, abutting, long wires that every tile grid cuts), stepped NX x NY times with a
# gap between the copies.  All shapes are in the top cell, in shuffled order: nothing in the file
# says that the layer is an array.   klayout -b -r gen_orbit_input.py -rd OUT=f.oas -rd SEED=1
# [-rd NX=4 -rd NY=3 -rd N=5000 -rd ODD=1]   ODD=1: one copy gets an extra box (no orbit any more)
import pya, random
g = globals()
rnd = random.Random(int(g.get("SEED", 1)))
nx, ny, n = int(g.get("NX", 4)), int(g.get("NY", 3)), int(g.get("N", 5000))
odd = int(g.get("ODD", 0))
S = 400000                                   # die size, dbu
gap = 30000
die = {1: [], 2: []}
for l in (1, 2):
    for i in range(n):
        k = rnd.randrange(10)
        x, y = rnd.randrange(0, S - 200, 10), rnd.randrange(0, S - 200, 10)
        if k < 6:   w, h = rnd.choice((140, 200, 500, 2000)), rnd.choice((140, 200, 500, 2000))
        elif k < 8: w, h = rnd.randrange(20000, 150000, 10), 140            # a long wire
        else:       w, h = 140, rnd.randrange(20000, 150000, 10)
        die[l].append((x, y, min(S, x + w), min(S, y + h)))
ly = pya.Layout(); ly.dbu = 0.001
top = ly.create_cell("TOP")
shapes = []
for j in range(ny):
    for i in range(nx):
        dx, dy = 7000 + i * (S + gap), -13000 + j * (S + gap + 5000)
        for l in (1, 2):
            for (a, b, c, d) in die[l]:
                shapes.append((l, a + dx, b + dy, c + dx, d + dy))
if odd:
    shapes.append((1, 7000 + 10, -13000 + 10, 7000 + 150, -13000 + 150))
rnd.shuffle(shapes)
li = {1: ly.layer(1, 0), 2: ly.layer(2, 0)}
for (l, a, b, c, d) in shapes:
    top.shapes(li[l]).insert(pya.Box(a, b, c, d))
ly.write(OUT)
print("boxes per layer %d, copies %d x %d" % (n * nx * ny, nx, ny))
