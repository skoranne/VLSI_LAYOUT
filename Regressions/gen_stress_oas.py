import pya, random, math, os
random.seed(42)
outdir = "/tmp/opencode/oas_stress"
os.makedirs(outdir, exist_ok=True)
ly = pya.Layout()
ly.dbu = 0.001  # 1nm

# Create many layers
layers = []
for li in range(1, 41):
    for dt in [0, 20, 44]:
        layers.append(ly.layer(li, dt))

top = ly.create_cell("TOP")

# Helper to add box
def box(cell, layer, x1,y1,x2,y2):
    cell.shapes(layer).insert(pya.Box(int(x1),int(y1),int(x2),int(y2)))

# Helper random box
def rbox(cell, layer, scale=100000):
    x = random.randint(-scale, scale)
    y = random.randint(-scale, scale)
    w = random.randint(100, 5000)
    h = random.randint(100, 5000)
    box(cell, layer, x,y,x+w,y+h)

# Create subcells with hierarchy
subcells = []
for i in range(30):
    c = ly.create_cell(f"SUB_{i}")
    subcells.append(c)
    for j in range(200):
        li = layers[random.randrange(len(layers))]
        rbox(c, li, scale=50000)
    # add some polygons
    for j in range(50):
        li = layers[random.randrange(len(layers))]
        pts = []
        cx, cy = random.randint(0,20000), random.randint(0,20000)
        for k in range(6):
            ang = 2*math.pi*k/6
            r = random.randint(200,2000)
            pts.append(pya.Point(int(cx+r*math.cos(ang)), int(cy+r*math.sin(ang))))
        c.shapes(li).insert(pya.SimplePolygon(pts))
    # paths
    for j in range(20):
        li = layers[random.randrange(len(layers))]
        pts = [pya.Point(random.randint(0,20000), random.randint(0,20000)) for _ in range(4)]
        c.shapes(li).insert(pya.Path(pts, random.randint(100,500) & ~1))

# Place subcells as instances/arrays
for idx, c in enumerate(subcells):
    # single instance
    t = pya.Trans(pya.Point(random.randint(0,500000), random.randint(0,500000)))
    top.insert(pya.CellInstArray(c.cell_index(), t))
    # small array
    if idx % 3 == 0:
        a = pya.Trans(pya.Point(random.randint(-200000,200000), random.randint(-200000,200000)))
        top.insert(pya.CellInstArray(c.cell_index(), a, pya.Vector(30000,0), pya.Vector(0,30000), 3, 2))

# Add many shapes directly in top
for j in range(20000):
    li = layers[random.randrange(len(layers))]
    rbox(top, li, scale=300000)

# Add overlapping dense shapes on same layer
dense_li = ly.layer(10, 0)
for i in range(5000):
    x = random.randint(0,100000)
    y = random.randint(0,100000)
    box(top, dense_li, x, y, x+random.randint(50,2000), y+random.randint(50,2000))

# Add slanted polygons
sl_li = ly.layer(99, 0)
for i in range(1000):
    cx, cy = random.randint(0,100000), random.randint(0,100000)
    pts = [pya.Point(cx,cy), pya.Point(cx+3000,cy+1000), pya.Point(cx+2500,cy+3000), pya.Point(cx-500,cy+2500)]
    top.shapes(sl_li).insert(pya.SimplePolygon(pts))

# Add wide paths
p_li = ly.layer(50, 0)
for i in range(500):
    pts = [pya.Point(random.randint(0,100000), random.randint(0,100000)) for _ in range(5)]
    top.shapes(p_li).insert(pya.Path(pts, random.randint(200,2000) & ~1))

# Add text
t_li = ly.layer(200, 0)
for i in range(200):
    top.shapes(t_li).insert(pya.Text(f"TXT_{i}", pya.Trans(pya.Point(random.randint(0,100000), random.randint(0,100000)))))

oas = os.path.join(outdir, "stress.oas")
gds = os.path.join(outdir, "stress.gds")
ly.write(oas)
ly.write(gds)
print("WROTE", oas, os.path.getsize(oas))
print("WROTE", gds, os.path.getsize(gds))
print("CELLS", ly.cells())
print("TOP", top.name)
