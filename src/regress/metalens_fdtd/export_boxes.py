# Export OASIS/GDS layer boxes to TSV for FDTD mask profile.
# klayout -b -r export_boxes.py -rd in=design.oas -rd layer=66/20 -rd out=boxes.tsv
import pya
layout = pya.Layout()
layout.read(globals()['in'])
layer_spec = globals()['layer']
parts = layer_spec.replace(':','/').split('/')
ll, dd = int(parts[0]), int(parts[1])
li = layout.find_layer(ll, dd)
out = globals()['out']
with open(out,'w') as f:
    f.write('# xlo_nm ylo_nm xhi_nm yhi_nm\n')
    if li is not None:
        dbu = layout.dbu
        for top in layout.top_cells():
            it = layout.begin_shapes(top, li)
            while not it.at_end():
                s = it.shape()
                if s.is_box() or s.is_polygon() or s.is_path():
                    b = s.bbox()
                    f.write('%g %g %g %g\n' % (b.left*dbu*1000, b.bottom*dbu*1000, b.right*dbu*1000, b.top*dbu*1000))
                it.next()
print('exported', out)
