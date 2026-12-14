# Multibeam regression input: 20 um pad, 100 nm lines, isolated contact, any-angle triangle,
# a 3x3 array (hierarchy), and a second layer that must be ignored with layer=10/0.
import pya
ly=pya.Layout(); ly.dbu=0.001; top=ly.create_cell("TOP"); l=ly.layer(10,0); l2=ly.layer(11,0)
top.shapes(l).insert(pya.Box(0,0,20000,20000))
for i in range(5): top.shapes(l).insert(pya.Box(30000+i*400,0,30000+i*400+100,20000))
top.shapes(l).insert(pya.Box(45000,10000,45100,10100))
top.shapes(l).insert(pya.Polygon([pya.Point(50000,0),pya.Point(55000,0),pya.Point(50000,5000)]))
top.shapes(l2).insert(pya.Box(0,0,10,10))
sub=ly.create_cell("SUB"); sub.shapes(l).insert(pya.Box(0,0,1000,1000))
top.insert(pya.CellInstArray(sub.cell_index(), pya.Trans(60000,0), pya.Vector(2000,0), pya.Vector(0,2000), 3,3))
ly.write(out)
