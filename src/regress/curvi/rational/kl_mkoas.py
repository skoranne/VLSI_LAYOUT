# klayout -b -r kl_mkoas.py -rd shapes=W/shapes.json -rd out=W : one OASIS per shape, layer 1/0, dbu 1 nm
import json, os
S = json.load(open(shapes))
for name, rings in S.items():
    ly = pya.Layout(); ly.dbu = 0.001
    top = ly.create_cell(name.upper()); li = ly.layer(1, 0)
    for r in rings:
        top.shapes(li).insert(pya.Polygon([pya.Point(x, y) for x, y in r]))
    ly.write(os.path.join(out, name + ".oas"))
    print("OAS", name, len(rings))
