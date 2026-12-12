#!/usr/bin/env python3
# File   : gen_dxf_coverage.py
# Author : Sandeep Koranne (C) 2026. All rights reserved.
# Purpose: DXF files that use every part of the format the DXF data lake must carry
#          (db_dxf2oasis / db_oasis2dxf): HEADER, CLASSES, all TABLES, BLOCKS (model/paper space,
#          named blocks with spaces and UTF-8 names, anonymous dimension blocks, ATTDEF, nested and
#          self-referencing blocks), every common entity (incl. xdata, reactors, extension
#          dictionaries, paper space, unknown types, long ACIS data, a 50k-vertex HATCH), OBJECTS,
#          THUMBNAILIMAGE, 999 comments, and file-level variants: CRLF, unpadded group codes,
#          trailing blanks, UTF-8 BOM, no final newline, bytes after EOF, R12-style file.
#   gen_dxf_coverage.py OUTDIR
import math
import os
import sys


def P(code, val):
    return (code, str(val))


def f(x):
    return repr(float(x))


def section(name, body):
    return [P(0, "SECTION"), P(2, name)] + body + [P(0, "ENDSEC")]


def header():
    b = []
    for var, vals in [("$ACADVER", [(1, "AC1032")]), ("$DWGCODEPAGE", [(3, "ANSI_1252")]),
                      ("$INSBASE", [(10, 0.0), (20, 0.0), (30, 0.0)]), ("$EXTMIN", [(10, -500.0), (20, -400.0), (30, 0.0)]),
                      ("$EXTMAX", [(10, 1500.0), (20, 900.0), (30, 0.0)]), ("$INSUNITS", [(70, 13)]),
                      ("$MEASUREMENT", [(70, 1)]), ("$HANDSEED", [(5, "2FF")]), ("$CUSTOM_VAR", [(1, "kept verbatim  ")])]:
        b.append(P(9, var))
        b += [P(c, f(v) if isinstance(v, float) else v) for c, v in vals]
    return section("HEADER", b)


def classes():
    b = []
    for name, cpp in [("ACDBDICTIONARYWDFLT", "AcDbDictionaryWithDefault"), ("XRECORD", "AcDbXrecord"), ("ACME_WIDGET", "AcmeWidget")]:
        b += [P(0, "CLASS"), P(1, name), P(2, cpp), P(3, "ObjectDBX Classes"), P(90, 0), P(91, 1), P(280, 0), P(281, 0)]
    return section("CLASSES", b)


def tables():
    b = []

    def table(name, h, recs):
        nonlocal b
        b += [P(0, "TABLE"), P(2, name), P(5, h), P(330, 0), P(100, "AcDbSymbolTable"), P(70, len(recs))]
        for r in recs:
            b += r
        b += [P(0, "ENDTAB")]
    table("VPORT", "8", [[P(0, "VPORT"), P(5, "29"), P(330, 8), P(100, "AcDbSymbolTableRecord"), P(100, "AcDbViewportTableRecord"),
                          P(2, "*Active"), P(70, 0), P(10, f(0)), P(20, f(0)), P(11, f(1)), P(21, f(1)), P(12, f(500)), P(22, f(250)),
                          P(40, f(1000)), P(41, f(1.9))]])
    table("LTYPE", "5", [[P(0, "LTYPE"), P(5, "14"), P(330, 5), P(100, "AcDbSymbolTableRecord"), P(100, "AcDbLinetypeTableRecord"),
                          P(2, "DASHED"), P(70, 0), P(3, "__ __ __"), P(72, 65), P(73, 2), P(40, f(0.75)), P(49, f(0.5)), P(74, 0),
                          P(49, f(-0.25)), P(74, 0)]])
    layers = [("0", 7), ("METAL 1", 1), ("VIA", 3), ("TEXT", 5), ("Ø-LAYER", 6), ("L5_D0", 2), ("Defpoints", 7)]
    table("LAYER", "2", [[P(0, "LAYER"), P(5, "%X" % (0x10 + i)), P(330, 2), P(100, "AcDbSymbolTableRecord"), P(100, "AcDbLayerTableRecord"),
                          P(2, n), P(70, 0), P(62, c), P(6, "CONTINUOUS"), P(370, -3), P(390, "F")] for i, (n, c) in enumerate(layers)])
    table("STYLE", "3", [[P(0, "STYLE"), P(5, "11"), P(330, 3), P(100, "AcDbSymbolTableRecord"), P(100, "AcDbTextStyleTableRecord"),
                          P(2, "Standard"), P(70, 0), P(40, f(0)), P(41, f(1)), P(50, f(0)), P(71, 0), P(42, f(2.5)), P(3, "arial.ttf"),
                          P(4, ""), P(1001, "ACAD"), P(1000, "Arial"), P(1071, 34)]])
    table("VIEW", "6", [])
    table("UCS", "7", [])
    table("APPID", "9", [[P(0, "APPID"), P(5, "12"), P(330, 9), P(100, "AcDbSymbolTableRecord"), P(100, "AcDbRegAppTableRecord"),
                          P(2, "ACAD"), P(70, 0)], [P(0, "APPID"), P(5, "2A"), P(330, 9), P(100, "AcDbSymbolTableRecord"),
                                                    P(100, "AcDbRegAppTableRecord"), P(2, "ACME"), P(70, 0)]])
    table("DIMSTYLE", "A", [[P(0, "DIMSTYLE"), P(105, "27"), P(330, "A"), P(100, "AcDbSymbolTableRecord"),
                             P(100, "AcDbDimStyleTableRecord"), P(2, "Standard"), P(70, 0), P(41, f(2.5)), P(42, f(0.625))]])
    table("BLOCK_RECORD", "1", [[P(0, "BLOCK_RECORD"), P(5, "%X" % (0x1F + i)), P(330, 1), P(100, "AcDbSymbolTableRecord"),
                                 P(100, "AcDbBlockTableRecord"), P(2, n), P(340, 0), P(70, 0), P(280, 1), P(281, 0)]
                                for i, n in enumerate(["*Model_Space", "*Paper_Space", "Bolt Ø6", "CELL", "*D1", "TITLE", "LOOP"])])
    return section("TABLES", b)


def ent(t, layer, h, extra, paper=False):
    r = [P(0, t), P(5, h), P(330, "1F"), P(100, "AcDbEntity")]
    if paper:
        r.append(P(67, 1))
    return r + [P(8, layer)] + extra


def lw(pts, closed=1, bulges=None, width=None):
    r = [P(100, "AcDbPolyline"), P(90, len(pts)), P(70, closed)]
    if width is not None:
        r.append(P(43, f(width)))
    for i, (x, y) in enumerate(pts):
        r += [P(10, f(x)), P(20, f(y))]
        if bulges and bulges[i]:
            r.append(P(42, f(bulges[i])))
    return r


def blocks():
    b = []

    def block(name, h, base, ents, flags=0):
        nonlocal b
        b += [P(0, "BLOCK"), P(5, h), P(330, "1F"), P(100, "AcDbEntity"), P(8, "0"), P(100, "AcDbBlockBegin"), P(2, name),
              P(70, flags), P(10, f(base[0])), P(20, f(base[1])), P(30, f(0)), P(3, name), P(1, "")]
        for e in ents:
            b += e
        b += [P(0, "ENDBLK"), P(5, "%X" % (int(h, 16) + 1)), P(330, "1F"), P(100, "AcDbEntity"), P(8, "0"), P(100, "AcDbBlockEnd")]
    block("*Model_Space", "20", (0, 0), [])
    block("*Paper_Space", "30", (0, 0), [])
    block("Bolt Ø6", "40", (10, 10), [
        ent("CIRCLE", "0", "42", [P(100, "AcDbCircle"), P(10, f(10)), P(20, f(10)), P(30, f(0)), P(40, f(6))]),
        ent("LWPOLYLINE", "METAL 1", "43", lw([(4, 4), (16, 4), (16, 16), (4, 16)])),
        ent("ATTDEF", "TEXT", "44", [P(100, "AcDbText"), P(10, f(10)), P(20, f(18)), P(40, f(2)), P(1, "M6"), P(100, "AcDbAttributeDefinition"),
                                     P(3, "Size?"), P(2, "SIZE"), P(70, 0)])])
    block("CELL", "50", (0, 0), [
        ent("LWPOLYLINE", "L5_D0", "52", lw([(0, 0), (40, 0), (40, 20), (0, 20)])),
        ent("INSERT", "VIA", "53", [P(100, "AcDbBlockReference"), P(2, "Bolt Ø6"), P(10, f(20)), P(20, f(10)), P(41, f(0.5)), P(42, f(0.5)), P(50, f(15))])])
    block("*D1", "60", (0, 0), [
        ent("LINE", "Defpoints", "62", [P(100, "AcDbLine"), P(10, f(0)), P(20, f(-50)), P(11, f(400)), P(21, f(-50))]),
        ent("MTEXT", "TEXT", "63", [P(100, "AcDbMText"), P(10, f(200)), P(20, f(-45)), P(40, f(5)), P(1, "400")])], flags=1)
    block("TITLE", "70", (0, 0), [ent("TEXT", "TEXT", "72", [P(100, "AcDbText"), P(10, f(0)), P(20, f(0)), P(40, f(8)), P(1, "Paper title")])])
    block("LOOP", "80", (0, 0), [ent("CIRCLE", "0", "82", [P(100, "AcDbCircle"), P(10, f(0)), P(20, f(0)), P(40, f(3))]),
                                 ent("INSERT", "0", "83", [P(100, "AcDbBlockReference"), P(2, "LOOP"), P(10, f(10)), P(20, f(0))])])
    return section("BLOCKS", b)


def entities(big):
    e = []
    h = [0x100]

    def H():
        h[0] += 1
        return "%X" % h[0]
    e += ent("LINE", "METAL 1", H(), [P(100, "AcDbLine"), P(10, f(0)), P(20, f(0)), P(30, f(0)), P(11, f(100)), P(21, f(50)), P(31, f(0)),
                                      P(1001, "ACME"), P(1000, "net=VDD"), P(1002, "{"), P(1070, 7), P(1040, f(3.25)), P(1002, "}")])
    e += [P(999, "a comment between entities")]
    e += ent("CIRCLE", "METAL 1", H(), [P(102, "{ACAD_REACTORS"), P(330, "2B"), P(102, "}"), P(100, "AcDbCircle"),
                                        P(10, f(200)), P(20, f(100)), P(30, f(0)), P(40, f(25)), P(210, f(0)), P(220, f(0)), P(230, f(-1))])
    e += ent("ARC", "METAL 1", H(), [P(100, "AcDbCircle"), P(10, f(300)), P(20, f(100)), P(40, f(30)), P(100, "AcDbArc"), P(50, f(10)), P(51, f(250))])
    e += ent("ELLIPSE", "VIA", H(), [P(100, "AcDbEllipse"), P(10, f(400)), P(20, f(100)), P(11, f(40)), P(21, f(10)), P(40, f(0.4)),
                                     P(41, f(0)), P(42, f(2 * math.pi))])
    e += ent("LWPOLYLINE", "Ø-LAYER", H(), lw([(0, 200), (80, 200), (80, 260), (0, 260)], 1, [0, 0.5, 0, -0.3]))
    e += ent("LWPOLYLINE", "METAL 1", H(), lw([(100, 200), (180, 220), (260, 200)], 0, None, 6.0))
    e += ent("POLYLINE", "VIA", H(), [P(100, "AcDb2dPolyline"), P(66, 1), P(10, f(0)), P(20, f(0)), P(30, f(0)), P(70, 1)])
    for x, y, bl in [(300, 200), (360, 200), (360, 260)], :
        pass
    for x, y, bl in [(300, 200, 0), (360, 200, 0.4), (360, 260, 0), (300, 260, 0)]:
        e += [P(0, "VERTEX"), P(5, H()), P(330, "1F"), P(100, "AcDbEntity"), P(8, "VIA"), P(100, "AcDbVertex"), P(100, "AcDb2dVertex"),
              P(10, f(x)), P(20, f(y)), P(30, f(0))] + ([P(42, f(bl))] if bl else [])
    e += [P(0, "SEQEND"), P(5, H()), P(330, "1F"), P(100, "AcDbEntity"), P(8, "VIA")]
    cp = [(400, 200), (430, 260), (470, 180), (500, 240), (530, 200)]
    kn = [0, 0, 0, 0, 1, 2, 2, 2, 2]
    e += ent("SPLINE", "METAL 1", H(), [P(100, "AcDbSpline"), P(70, 8), P(71, 3), P(72, len(kn)), P(73, len(cp)), P(74, 0)] +
             [P(40, f(k)) for k in kn] + sum([[P(10, f(x)), P(20, f(y)), P(30, f(0))] for x, y in cp], []))
    # HATCH with an outer polyline path and a circular hole (edge path)
    n = 50000 if big else 64
    outer = [(600 + 100 * math.cos(2 * math.pi * k / n), 220 + 60 * math.sin(2 * math.pi * k / n)) for k in range(n)]
    hb = [P(100, "AcDbHatch"), P(10, f(0)), P(20, f(0)), P(30, f(0)), P(210, f(0)), P(220, f(0)), P(230, f(1)), P(2, "SOLID"),
          P(70, 1), P(71, 0), P(91, 2), P(92, 3), P(72, 0), P(73, 1), P(93, n)]
    for x, y in outer:
        hb += [P(10, f(x)), P(20, f(y))]
    hb += [P(97, 0), P(92, 16), P(93, 1), P(72, 2), P(10, f(600)), P(20, f(220)), P(40, f(20)), P(50, f(0)), P(51, f(360)), P(73, 1),
           P(97, 0), P(75, 0), P(76, 1), P(98, 0)]
    e += ent("HATCH", "METAL 1", H(), hb)
    e += ent("SOLID", "VIA", H(), [P(100, "AcDbTrace"), P(10, f(0)), P(20, f(300)), P(11, f(40)), P(21, f(300)), P(12, f(0)), P(22, f(340)),
                                   P(13, f(40)), P(23, f(340))])
    e += ent("TRACE", "VIA", H(), [P(100, "AcDbTrace"), P(10, f(60)), P(20, f(300)), P(11, f(100)), P(21, f(300)), P(12, f(60)), P(22, f(330)),
                                   P(13, f(100)), P(23, f(330))])
    e += ent("3DFACE", "VIA", H(), [P(100, "AcDbFace"), P(10, f(120)), P(20, f(300)), P(30, f(0)), P(11, f(160)), P(21, f(300)), P(31, f(0)),
                                    P(12, f(160)), P(22, f(340)), P(32, f(5)), P(13, f(120)), P(23, f(340)), P(33, f(5)), P(70, 0)])
    e += ent("POINT", "VIA", H(), [P(100, "AcDbPoint"), P(10, f(180)), P(20, f(320)), P(30, f(0))])
    e += ent("TEXT", "TEXT", H(), [P(100, "AcDbText"), P(10, f(200)), P(20, f(300)), P(40, f(10)), P(1, "Hello, DXF lake  "), P(50, f(30)),
                                   P(72, 1), P(11, f(220)), P(21, f(305)), P(100, "AcDbText")])
    long = "".join("\\P{\\fArial|b1;line %d} %s" % (k, "x" * 40) for k in range(40))
    mt = [P(100, "AcDbMText"), P(10, f(300)), P(20, f(320)), P(40, f(5)), P(71, 1)]
    while len(long) > 250:
        mt.append(P(3, long[:250]))
        long = long[250:]
    mt.append(P(1, long))
    e += ent("MTEXT", "TEXT", H(), mt)
    e += ent("INSERT", "METAL 1", H(), [P(100, "AcDbBlockReference"), P(66, 1), P(2, "Bolt Ø6"), P(10, f(500)), P(20, f(400)), P(41, f(2)),
                                        P(42, f(2)), P(50, f(30))])
    e += [P(0, "ATTRIB"), P(5, H()), P(330, "1F"), P(100, "AcDbEntity"), P(8, "TEXT"), P(100, "AcDbText"), P(10, f(500)), P(20, f(420)),
          P(40, f(4)), P(1, "M6x20"), P(100, "AcDbAttribute"), P(2, "SIZE"), P(70, 0)]
    e += [P(0, "SEQEND"), P(5, H()), P(330, "1F"), P(100, "AcDbEntity"), P(8, "TEXT")]
    e += ent("INSERT", "L5_D0", H(), [P(100, "AcDbMInsertBlock"), P(2, "CELL"), P(10, f(0)), P(20, f(500)), P(41, f(-1.5)), P(42, f(1.5)),
                                      P(50, f(30)), P(70, 3), P(71, 2), P(44, f(60)), P(45, f(40))])
    e += ent("INSERT", "L5_D0", H(), [P(100, "AcDbBlockReference"), P(2, "CELL"), P(10, f(400)), P(20, f(600)), P(41, f(2)), P(42, f(1))])
    e += ent("INSERT", "L5_D0", H(), [P(100, "AcDbBlockReference"), P(2, "CELL"), P(10, f(700)), P(20, f(600)), P(230, f(-1))])
    e += ent("INSERT", "0", H(), [P(100, "AcDbBlockReference"), P(2, "LOOP"), P(10, f(900)), P(20, f(600))])
    e += ent("DIMENSION", "0", H(), [P(100, "AcDbDimension"), P(2, "*D1"), P(10, f(400)), P(20, f(-50)), P(11, f(200)), P(21, f(-45)),
                                     P(70, 32), P(1, ""), P(3, "Standard"), P(100, "AcDbAlignedDimension"), P(13, f(0)), P(23, f(0)),
                                     P(14, f(400)), P(24, f(0))])
    e += ent("LEADER", "0", H(), [P(100, "AcDbLeader"), P(3, "Standard"), P(71, 1), P(72, 0), P(76, 2), P(10, f(0)), P(20, f(0)),
                                  P(11, f(-50)), P(21, f(30))])
    e += ent("XLINE", "0", H(), [P(100, "AcDbXline"), P(10, f(0)), P(20, f(0)), P(11, f(0.6)), P(21, f(0.8))])
    e += ent("RAY", "0", H(), [P(100, "AcDbRay"), P(10, f(5)), P(20, f(5)), P(11, f(1)), P(21, f(0))])
    e += ent("IMAGE", "0", H(), [P(100, "AcDbRasterImage"), P(10, f(0)), P(20, f(700)), P(11, f(1)), P(21, f(0)), P(12, f(0)), P(22, f(1)),
                                 P(13, f(640)), P(23, f(480)), P(340, "2C")])
    acis = [P(1, "%04d " % k + "".join(chr(33 + (k * 7 + j) % 90) for j in range(200))) for k in range(300)]
    e += ent("3DSOLID", "0", H(), [P(100, "AcDbModelerGeometry"), P(70, 1)] + acis + [P(100, "AcDb3dSolid"), P(350, 0)])
    e += ent("ACME_WIDGET", "VIA", H(), [P(100, "AcmeWidget"), P(10, f(50)), P(20, f(50)), P(1, "custom entity")])
    e += ent("VIEWPORT", "0", H(), [P(100, "AcDbViewport"), P(10, f(150)), P(20, f(100)), P(40, f(300)), P(41, f(200)), P(68, 1), P(69, 1)], True)
    e += ent("INSERT", "TEXT", H(), [P(100, "AcDbBlockReference"), P(2, "TITLE"), P(10, f(20)), P(20, f(20))], True)
    e += ent("LINE", "Defpoints", H(), [P(100, "AcDbLine"), P(10, f(0)), P(20, f(0)), P(11, f(5)), P(21, f(0))])   # zero-ish
    e += ent("LINE", "0", H(), [P(100, "AcDbLine"), P(10, f(7)), P(20, f(7)), P(11, f(7)), P(21, f(7))])            # degenerate
    return section("ENTITIES", e)


def objects():
    b = [P(0, "DICTIONARY"), P(5, "C"), P(330, 0), P(100, "AcDbDictionary"), P(281, 1), P(3, "ACAD_GROUP"), P(350, "D"),
         P(3, "ACME_DATA"), P(350, "2D"),
         P(0, "DICTIONARY"), P(5, "D"), P(102, "{ACAD_REACTORS"), P(330, "C"), P(102, "}"), P(330, "C"), P(100, "AcDbDictionary"), P(281, 1),
         P(0, "XRECORD"), P(5, "2D"), P(330, "C"), P(100, "AcDbXrecord"), P(280, 1), P(1, "free-form"), P(40, f(1.5)), P(90, 42)]
    return section("OBJECTS", b)


def thumbnail():
    return section("THUMBNAILIMAGE", [P(90, 300)] + [P(310, "".join("%02X" % ((k * 31 + j) % 256) for j in range(127))) for k in range(3)])


def r12():
    e = section("HEADER", [P(9, "$ACADVER"), P(1, "AC1009")]) + section("TABLES", [
        P(0, "TABLE"), P(2, "LAYER"), P(70, 1), P(0, "LAYER"), P(2, "A"), P(70, 0), P(62, 1), P(6, "CONTINUOUS"), P(0, "ENDTAB")])
    e += section("BLOCKS", [P(0, "BLOCK"), P(8, "0"), P(2, "$MODEL_SPACE"), P(70, 0), P(10, f(0)), P(20, f(0)), P(0, "ENDBLK"), P(8, "0"),
                            P(0, "BLOCK"), P(8, "0"), P(2, "SQ"), P(70, 0), P(10, f(5)), P(20, f(5)),
                            P(0, "POLYLINE"), P(8, "A"), P(66, 1), P(70, 1), P(0, "VERTEX"), P(8, "A"), P(10, f(0)), P(20, f(0)),
                            P(0, "VERTEX"), P(8, "A"), P(10, f(10)), P(20, f(0)), P(0, "VERTEX"), P(8, "A"), P(10, f(10)), P(20, f(10)),
                            P(0, "SEQEND"), P(8, "A"), P(0, "ENDBLK"), P(8, "0")])
    e += section("ENTITIES", [P(0, "INSERT"), P(8, "A"), P(2, "SQ"), P(10, f(100)), P(20, f(100)), P(50, f(45)),
                              P(0, "LINE"), P(8, "A"), P(10, f(0)), P(20, f(0)), P(11, f(50)), P(21, f(0))])
    return e + [P(0, "EOF")]


def full(big=False):
    return (header() + classes() + tables() + blocks() + entities(big) + [P(999, "comment before OBJECTS")] + objects() +
            thumbnail() + [P(0, "EOF")])


def emit(path, pairs, nl="\n", padded=True, bom=False, final_nl=True, tail=b"", trailing_blank=False):
    out = []
    for c, v in pairs:
        cs = ("%3d" % c) if padded else str(c)
        if trailing_blank and c in (8, 1):
            v = v + "  "
        out.append(cs + nl + v + nl)
    s = "".join(out)
    if not final_nl:
        s = s[: -len(nl)]
    data = (b"\xef\xbb\xbf" if bom else b"") + s.encode("utf-8") + tail
    with open(path, "wb") as fh:
        fh.write(data)


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    emit(os.path.join(out, "cov_full.dxf"), full())
    emit(os.path.join(out, "cov_crlf.dxf"), full(), nl="\r\n")
    emit(os.path.join(out, "cov_unpadded.dxf"), full(), padded=False, trailing_blank=True)
    emit(os.path.join(out, "cov_bom_tail.dxf"), full(), bom=True, final_nl=False)
    emit(os.path.join(out, "cov_after_eof.dxf"), full(), tail=b"\x1a garbage after EOF\nline2")
    emit(os.path.join(out, "cov_big_hatch.dxf"), full(big=True))
    emit(os.path.join(out, "cov_r12.dxf"), r12())
    # mixed line endings: CRLF file with some LF-only lines
    emit(os.path.join(out, "cov_mixed_eol.dxf"), full(), nl="\r\n")
    p = os.path.join(out, "cov_mixed_eol.dxf")
    d = open(p, "rb").read().replace(b"AcDbCircle\r\n", b"AcDbCircle\n")
    open(p, "wb").write(d)


main()
