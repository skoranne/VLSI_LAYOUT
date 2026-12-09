#!/usr/bin/env python3
"""sky130 antenna / plasma-induced-damage test layout (gdstk).

  gen_antenna_layout.py OUT.gds [--repair REPAIR.csv OUT_REPAIRED.gds] [--json CASES.json]

One nfet per case (W = 0.42, L = 0.15 -> gate area 0.063 um^2) whose gate net carries a
deliberate antenna. Real sky130 GDS layers, so magic can extract and antenna-check the same file:
  diff 65/20, poly 66/20, licon 66/44, li1 67/20, mcon 67/44, met1 68/20, via 68/44,
  met2 69/20, via2 69/44, met3 70/20, nsdm 93/44
Shapes on one layer of one net abut (never overlap), so union perimeters are sums of rectangle
perimeters minus twice the shared edges: the regression recomputes them with gdstk booleans.

Cases (row k at y = 14 k um):
  A  met1 line 50 um                         met1 ratio > 400, no diode         violation
  B  A + diode (0.69 x 0.63 = 0.4347 um^2, = sky130_fd_sc_hd__diode_2 ANTENNADIFFAREA)   ok
  C  met2 line 200 um                        met2 ratio >> 400 (diode not enough)  violation
  D  met1 line 5 um                                                              ok
  E  poly line 30 um (no contact)            poly ratio > 50 (no diode credit)   violation
  F  li1 line 40 um                          li1 ratio > 75                      violation
  G  met1 line 50 um between two gates       ratio halved                        ok
  H  8 mcon on one net                       mcon surface ratio > 3              violation
  I  A + drain diffusion of a second nfet (inverter output protects the gate)    ok
  J  A on a thick-oxide (hvi, 75/20) device: same ratio, much less tunnelling      violation
With --repair, the add/del records MAGPARSER wrote (exec antenna ... repair=) are applied and the
repaired layout is written too (for the magic re-check).
"""
import json, sys
import gdstk

L = dict(diff=(65, 20), poly=(66, 20), licon=(66, 44), li1=(67, 20), mcon=(67, 44), met1=(68, 20),
         via=(68, 44), met2=(69, 20), via2=(69, 44), met3=(70, 20), via3=(70, 44), met4=(71, 20),
         via4=(71, 44), met5=(72, 20), nsdm=(93, 44), hvi=(75, 20))
cell = gdstk.Cell('antenna_test')
cases = {}


def rect(layer, x1, y1, x2, y2, net=None):
    cell.add(gdstk.rectangle((x1, y1), (x2, y2), layer=L[layer][0], datatype=L[layer][1]))
    if net is not None:
        net.setdefault(layer, []).append([round(x1, 4), round(y1, 4), round(x2, 4), round(y2, 4)])


def nfet(x0, y0, net, pad=True, contact=True):
    """nfet with the gate going up to a poly pad at y0 + 0.9 .. 1.24; returns pad centre y"""
    rect('diff', x0, y0, x0 + 0.425, y0 + 0.42)               # source
    rect('diff', x0 + 0.425, y0, x0 + 0.575, y0 + 0.42)       # channel (under the gate)
    rect('diff', x0 + 0.575, y0, x0 + 1.0, y0 + 0.42)         # drain
    rect('nsdm', x0 - 0.13, y0 - 0.13, x0 + 1.13, y0 + 0.55)
    rect('poly', x0 + 0.425, y0 - 0.13, x0 + 0.575, y0 + 0.9, net)
    if pad:
        rect('poly', x0 + 0.33, y0 + 0.9, x0 + 0.67, y0 + 1.24, net)
    if contact:
        rect('licon', x0 + 0.415, y0 + 0.985, x0 + 0.585, y0 + 1.155, net)
    net.setdefault('gates', []).append([x0 + 0.425, y0, x0 + 0.575, y0 + 0.42])
    return y0 + 1.07


def li_m1_pad(x0, yc, net, li=True, m1=True):
    if li:
        rect('li1', x0 + 0.33, yc - 0.17, x0 + 0.67, yc + 0.17, net)
    if m1:
        rect('mcon', x0 + 0.415, yc - 0.085, x0 + 0.585, yc + 0.085, net)
        rect('met1', x0 + 0.3, yc - 0.19, x0 + 0.7, yc + 0.19, net)


def case(name, k, desc):
    net = dict(desc=desc, row=k)
    cases[name] = net
    return net, 0.0, 14.0 * k


net, x0, y0 = case('A', 0, 'met1 line 50 um, no diode')
yc = nfet(x0, y0, net); li_m1_pad(x0, yc, net)
rect('met1', x0 + 0.7, yc - 0.07, x0 + 50.7, yc + 0.07, net)

net, x0, y0 = case('B', 1, 'met1 line 50 um + diode 0.4347 um^2')
yc = nfet(x0, y0, net)
rect('li1', x0 - 1.425, yc - 0.17, x0 + 0.67, yc + 0.17, net)      # strap gate contact -> diode
li_m1_pad(x0, yc, net, li=False)
rect('met1', x0 + 0.7, yc - 0.07, x0 + 50.7, yc + 0.07, net)
rect('diff', x0 - 1.6, yc - 0.315, x0 - 0.91, yc + 0.315, net)     # the diode (n+ / p-sub)
rect('nsdm', x0 - 1.73, yc - 0.445, x0 - 0.78, yc + 0.445)
rect('licon', x0 - 1.34, yc - 0.085, x0 - 1.17, yc + 0.085, net)
net['diode_area'] = 0.69 * 0.63

net, x0, y0 = case('C', 2, 'met2 line 200 um')
yc = nfet(x0, y0, net); li_m1_pad(x0, yc, net)
rect('via', x0 + 0.425, yc - 0.075, x0 + 0.575, yc + 0.075, net)
rect('met2', x0 + 0.3, yc - 0.19, x0 + 0.7, yc + 0.19, net)
rect('met2', x0 + 0.7, yc - 0.07, x0 + 200.7, yc + 0.07, net)

net, x0, y0 = case('D', 3, 'met1 line 5 um')
yc = nfet(x0, y0, net); li_m1_pad(x0, yc, net)
rect('met1', x0 + 0.7, yc - 0.07, x0 + 5.7, yc + 0.07, net)

net, x0, y0 = case('E', 4, 'poly line 30 um, no contact')
yc = nfet(x0, y0, net, contact=False)
rect('poly', x0 + 0.67, yc - 0.075, x0 + 30.67, yc + 0.075, net)

net, x0, y0 = case('F', 5, 'li1 line 40 um')
yc = nfet(x0, y0, net); li_m1_pad(x0, yc, net, m1=False)
rect('li1', x0 + 0.67, yc - 0.085, x0 + 40.67, yc + 0.085, net)

net, x0, y0 = case('G', 6, 'met1 line 50 um between two gates')
yc = nfet(x0, y0, net); li_m1_pad(x0, yc, net)
rect('met1', x0 + 0.7, yc - 0.07, x0 + 50.7, yc + 0.07, net)
nfet(x0 + 50.4, y0, net); li_m1_pad(x0 + 50.4, yc, net)

net, x0, y0 = case('H', 7, '8 mcon on one net')
yc = nfet(x0, y0, net)
rect('li1', x0 + 0.33, yc - 0.17, x0 + 3.33, yc + 0.17, net)
for i in range(8):
    rect('mcon', x0 + 0.415 + 0.36 * i, yc - 0.085, x0 + 0.585 + 0.36 * i, yc + 0.085, net)
rect('met1', x0 + 0.3, yc - 0.19, x0 + 3.3, yc + 0.19, net)

net, x0, y0 = case('I', 8, 'met1 line 50 um + drain of a second nfet (inverter output)')
yc = nfet(x0, y0, net); li_m1_pad(x0, yc, net, li=False)
rect('met1', x0 + 0.7, yc - 0.07, x0 + 50.7, yc + 0.07, net)
# driver: a second nfet at the left whose drain (x -1.425 .. -1.0) is contacted and strapped in li1
xd = x0 - 2.0
rect('diff', xd, y0, xd + 0.425, y0 + 0.42)
rect('diff', xd + 0.425, y0, xd + 0.575, y0 + 0.42)
rect('diff', xd + 0.575, y0, xd + 1.0, y0 + 0.42, net)             # drain = gate net's diode
rect('nsdm', xd - 0.13, y0 - 0.13, xd + 1.13, y0 + 0.55)
rect('poly', xd + 0.425, y0 - 0.13, xd + 0.575, y0 + 0.55)
rect('licon', xd + 0.705, y0 + 0.125, xd + 0.875, y0 + 0.295, net)
rect('li1', xd + 0.62, y0 + 0.04, xd + 0.96, y0 + 0.9, net)          # up from the drain contact
rect('li1', xd + 0.62, y0 + 0.9, x0 + 0.67, y0 + 1.24, net)          # across to the gate contact
net['diode_area'] = 0.425 * 0.42

net, x0, y0 = case('J', 9, 'met1 line 50 um, thick-oxide device (hvi)')
yc = nfet(x0, y0, net); li_m1_pad(x0, yc, net)
rect('met1', x0 + 0.7, yc - 0.07, x0 + 50.7, yc + 0.07, net)
rect('hvi', x0 - 0.5, y0 - 0.5, x0 + 1.5, y0 + 1.5)
net['thick'] = True


def main():
    a = sys.argv[1:]
    out = a[0]
    js = a[a.index('--json') + 1] if '--json' in a else None
    lib = gdstk.Library(unit=1e-6, precision=1e-9)
    lib.add(cell)
    lib.write_gds(out)
    if js:
        json.dump(cases, open(js, 'w'), indent=1)
    if '--repair' in a:
        csv, out2 = a[a.index('--repair') + 1], a[a.index('--repair') + 2]
        lay = {v: k for k, v in L.items()}
        dels = []
        for line in open(csv):
            p = line.split(',')
            if len(p) != 6 or p[0] not in ('add', 'del'):
                continue
            ly = p[1].strip()
            box = tuple(float(v) for v in p[2:6])
            if p[0] == 'add':
                rect(ly, *box)
            else:
                dels.append((L[ly], box))
        keep = []
        for poly in cell.polygons:
            bb = poly.bounding_box()
            b = (bb[0][0], bb[0][1], bb[1][0], bb[1][1])
            hit = any((poly.layer, poly.datatype) == ld and all(abs(u - v) < 1e-4 for u, v in zip(b, box))
                      for ld, box in dels)
            if not hit:
                keep.append(poly)
        nd = len(cell.polygons) - len(keep)
        if nd != len(dels):
            sys.exit('repair: %d del records, %d shapes matched' % (len(dels), nd))
        c2 = gdstk.Cell('antenna_test')
        c2.add(*keep)
        lib2 = gdstk.Library(unit=1e-6, precision=1e-9)
        lib2.add(c2)
        lib2.write_gds(out2)


if __name__ == '__main__':
    main()
