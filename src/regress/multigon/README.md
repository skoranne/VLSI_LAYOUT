# Curvilinear OASIS (MULTIGON)

SEMI P49 adds record 35, MULTIGON, to OASIS: polygons whose sides are lines, cubic Beziers and cubic B-splines
(`db/multigon.hpp` has the format). KLayout (0.30.14 at the time) does not read it, so the reference here is made of parts
that know nothing of our code:

| what | against |
|---|---|
| the bytes | `mg_ref.py`: a reader and writer in Python for these tests. 336 random shapes with every section type, holes, repetitions, modal variables, relative positions and CBLOCKs go both ways; 21 kinds of forbidden records must be refused; 300 damaged files must not crash |
| the curves | scipy's `BSpline` and `BPoly` evaluate the control points. KLayout, which reads the output of `db_multigon --flatten`, compares: 1.2 dbu at most (0.5 of tolerance, and rounding) |
| the format itself | opc-studio, the only other open implementation known (`OPC_STUDIO`, optional): it reads our files and we read its files. Left out: point lists of type 5 and relative positions, which it treats differently from P39 |
| CTR | the Persian rose of `../wafer_ilt` as MULTIGONs: MRC and OPC checks, against KLayout on scipy's outlines and against the same rose as polylines |
| MAGVIEWER | its picture against one drawn from scipy's outlines, when there is a display |

The rose is a C2 curve in the file: its contours are periodic uniform B-splines, whose curvature stays continuous when the
control points are rounded. It takes 48 kB as MULTIGONs and 71 kB as polylines within 0.5 dbu, with as many points: the
contours of the pixel based ILT have detail at every control point, so a fit with fewer of them did not make it smaller than
polylines of the same tolerance.

Not checked by anything but opc-studio, since the standard is not public: the record layout, and the tangents of implicit
Beziers (type 2). Holes must lie inside the exterior and apart from each other.
