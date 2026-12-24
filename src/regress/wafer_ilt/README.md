# A wafer level curvilinear mask

`run_wafer_ilt.sh` makes one layer of a 10 mm x 10 mm chip as its mask looks after curvilinear inverse
lithography, drawn as a Persian carpet, and checks it with CTR.

| step | what |
|---|---|
| `gen_wafer_ilt.py` | 16 tiles of 5 um (girih, khatam, shamseh, islimi, SRAM, routing, contacts, fill, ...). Each target goes through an Abbe model (193 nm, NA 1.35, in and out of focus) and gradient ILT with assist features; the mask is repaired with discs of 14 nm. The contours are uniform cubic B-splines, C2 everywhere, written as DXF `SPLINE`; the chip is `INSERT` arrays of the tiles and nine closed frames of up to 39 mm |
| `db_dxf2oas --hier --unit 4 --tol 0.5` | OASIS has no curve that KLayout reads, so the splines become polylines within half a database unit, at mask scale (4x), dbu 1 nm. Holes are keyholed; cells and arrays stay |
| `mrc.ctr` | MRC: width (opening of 88 nm) and shape area. OPC: targets without a mask shape, main and assist shapes. MDP: polygons, vertices and trapezoids to write |
| `clear.ctr` | MRC: space (closing of 88 nm) and hole area |
| `kl_wafer_ilt.py` | KLayout: polygons and area of the whole chip, opening and closing in eight windows, the violations |
| `test_iso.py` | `decl isodesign` equals `decl design` on random crowded placements |

The chip has 3.76 million placements and 566 million mask polygons. Flat it would have about 10^11 vertices. The tiles are further
apart than the checks reach, so `decl isodesign` keeps one placement of every kind and `exec isoout` puts the results back
at all of them: files of about a megabyte.

Tiles named `MRC_TEST` have one narrow neck, narrow space, small dot, small hole and target without a mask shape each. The run
must find these, once per tile, and nothing in the other tiles.

Opening and closing of a curve whose radius is near the distance depend on edges a few dbu long: the mode-2 corner of a tip
is square or cut, a difference of up to d (sqrt(2) - 1) = 18 dbu. KLayout's openings leave the mask at such places as
often and as far as MAGPARSER's, and which place it is changes with the grid. The check therefore compares with KLayout on a grid 256 times finer, allows 2 dbu, and at
0.5 % of the vertices 20 dbu.

`--chip-mm 1` (quick tier) has the same tiles in a chip of 1 mm. Needs scipy, contourpy and KLayout. The layouts are not committed.
